"""AllerCheck - allergenicity screening for novel food proteins.

Run with:  streamlit run app/streamlit_app.py
"""
from __future__ import annotations

import html
import sys
from pathlib import Path

import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config, screen                       # noqa: E402
from allercheck.data import download, loader                # noqa: E402
from allercheck.data.models import ScreenResult             # noqa: E402
from allercheck.matchers import epitope                     # noqa: E402
from allercheck.matchers.index import get_index             # noqa: E402
from allercheck.scoring import fusion                       # noqa: E402

BAND_COLOR = {"LOW": "#1a7f37", "MEDIUM": "#bf8700", "HIGH": "#cf222e"}
BAND_BLURB = {
    "LOW": "No meaningful resemblance to the reference allergen set.",
    "MEDIUM": "Some resemblance. Worth a closer look before you rely on it.",
    "HIGH": "Strong resemblance to a known allergen. Treat as a flag for testing.",
}

st.set_page_config(page_title="AllerCheck", page_icon="*", layout="wide")


# ----------------------------------------------------------- data loading
@st.cache_resource(show_spinner="Loading allergen database...")
def load_index():
    return get_index()


@st.cache_resource(show_spinner="Embedding the allergen database (one-time)...")
def load_embedding_index():
    from allercheck.embed.esm_index import EmbeddingIndex, EsmEmbedder

    embedder = EsmEmbedder()
    records = loader.load_allergen_db()
    return EmbeddingIndex.build(records, embedder, verbose=False), embedder


# -------------------------------------------------------------- rendering
def highlight_sequence(result: ScreenResult) -> str:
    """Render the query with risky regions marked.

    Window hits shade the background; exact shared stretches are underlined on
    top of that, so a region flagged by both signals is visibly doubly marked.
    """
    seq = result.query.sequence
    window_mask = [False] * len(seq)
    epitope_mask = [False] * len(seq)

    for hit in result.window_hits:
        for i in range(hit.query_start, min(hit.query_end, len(seq))):
            window_mask[i] = True
    for hit in epitope.collapse_runs(
        [h for h in result.epitope_hits if h.k >= config.EPITOPE_K_STRICT]
    ):
        for i in range(hit.query_start, min(hit.query_start + len(hit.kmer), len(seq))):
            epitope_mask[i] = True

    out = ['<div style="font-family:ui-monospace,SFMono-Regular,Menlo,monospace;'
           'font-size:13px;line-height:2.0;letter-spacing:0.5px;'
           'word-break:break-all;background:#fafafa;padding:12px;border-radius:6px">']
    for i, aa in enumerate(seq):
        if i and i % 60 == 0:
            out.append(f'<br><span style="color:#999">{i + 1:>5} </span>')
        elif i == 0:
            out.append('<span style="color:#999">    1 </span>')
        style = ""
        if window_mask[i]:
            style += "background:#ffe8e8;"
        if epitope_mask[i]:
            style += "border-bottom:2px solid #cf222e;font-weight:600;"
        out.append(f'<span style="{style}">{html.escape(aa)}</span>' if style
                   else html.escape(aa))
    out.append("</div>")
    return "".join(out)


def render_alignment(hit) -> str:
    rows = []
    for i in range(0, len(hit.query_segment), 60):
        q = hit.query_segment[i : i + 60]
        m = hit.alignment_markup[i : i + 60]
        s = hit.subject_segment[i : i + 60]
        rows.append(
            f"query    {hit.query_start + i + 1:>5}  {html.escape(q)}\n"
            f"                {html.escape(m)}\n"
            f"{hit.allergen.accession[:8]:<8} {hit.subject_start + i + 1:>5}  {html.escape(s)}"
        )
    return "\n\n".join(rows)


def render_result(result: ScreenResult, breakdown: fusion.ScoreBreakdown) -> None:
    color = BAND_COLOR[breakdown.band]
    left, right = st.columns([1, 2])

    with left:
        st.markdown(
            f"""<div style="border:2px solid {color};border-radius:10px;padding:18px;
            text-align:center"><div style="font-size:52px;font-weight:700;color:{color};
            line-height:1">{breakdown.score:g}</div>
            <div style="color:#666;font-size:12px">out of 100</div>
            <div style="font-size:22px;font-weight:700;color:{color};margin-top:8px">
            {breakdown.band}</div></div>""",
            unsafe_allow_html=True,
        )
        st.caption(BAND_BLURB[breakdown.band])

    with right:
        st.markdown("**How the score was reached**")
        for c in breakdown.components:
            if c.available:
                st.markdown(
                    f"- **{c.name}** ({c.subscore:.0f}/100, weight {c.weight:.0%}) "
                    f"- {c.explanation}"
                )
            else:
                st.markdown(f"- **{c.name}** - *not used.* {c.explanation}")

    st.divider()

    st.subheader("Where the risk sits in the sequence")
    st.markdown(
        '<span style="background:#ffe8e8;padding:2px 6px">shaded</span> = inside an '
        '80-mer window over the identity threshold &nbsp;&nbsp; '
        '<span style="border-bottom:2px solid #cf222e;font-weight:600">underlined</span> '
        '= exact shared stretch of 8+ residues',
        unsafe_allow_html=True,
    )
    st.markdown(highlight_sequence(result), unsafe_allow_html=True)

    st.divider()

    st.subheader(f"Evidence: {config.WINDOW_SIZE}-mer identity screen")
    if not result.window_hits:
        st.info(f"No {config.WINDOW_SIZE}-residue window reached "
                f">{config.IDENTITY_THRESHOLD:.0%} identity to any entry in the reference set.")
    for hit in result.window_hits:
        a = hit.allergen
        with st.expander(
            f"{hit.identity_pct}%  -  {a.label}  -  query {hit.query_start + 1}-{hit.query_end}",
            expanded=(hit is result.window_hits[0]),
        ):
            c1, c2, c3 = st.columns(3)
            c1.metric("Identity over 80 aa", f"{hit.identity_pct}%")
            c2.metric("Query region", f"{hit.query_start + 1}-{hit.query_end}")
            c3.metric("Allergen region", f"{hit.subject_start + 1}-{hit.subject_end}")
            st.caption(f"Source: {a.source} · [{a.accession}]({a.url}) · {a.protein_name}")
            st.code(render_alignment(hit), language=None)

    st.subheader("Evidence: exact shared stretches")
    for k, label in ((config.EPITOPE_K_STRICT, "8-mer or longer"),
                     (config.EPITOPE_K_LOOSE, "6-mer or longer")):
        runs = epitope.collapse_runs([h for h in result.epitope_hits if h.k >= k])
        if not runs:
            st.caption(f"{label}: none.")
            continue
        st.markdown(f"**{label}: {len(runs)} stretch(es)**")
        st.dataframe(
            [
                {
                    "Length": len(h.kmer),
                    "Sequence": h.kmer if len(h.kmer) <= 50 else h.kmer[:47] + "...",
                    "Query position": f"{h.query_start + 1}-{h.query_start + len(h.kmer)}",
                    "Allergen": h.allergen.label,
                    "Accession": h.allergen.accession,
                }
                for h in runs[:25]
            ],
            width="stretch",
            hide_index=True,
        )

    if result.neighbor_hits:
        st.subheader("Evidence: protein language model neighbours")
        st.dataframe(
            [
                {
                    "Allergen": h.allergen.label,
                    "Accession": h.allergen.accession,
                    "Cosine similarity": h.cosine,
                    "SD above own shuffles": h.z_score,
                }
                for h in result.neighbor_hits
            ],
            width="stretch",
            hide_index=True,
        )
        st.caption(result.neighbor_hits[0].explanation)

    st.divider()
    st.subheader("What this score does not mean")
    for caveat in breakdown.caveats:
        st.markdown(f"- {caveat}")


# ------------------------------------------------------------------- app
st.title("AllerCheck")
st.caption(
    "Allergenicity screening for novel proteins from cultured meat, precision "
    "fermentation and engineered enzymes."
)
st.warning(
    "**This is a screening flag, not a clinical diagnosis and not a regulatory "
    "determination.** A high score means a protein resembles a known allergen enough "
    "to deserve testing. A low score is not a safety claim: a genuinely novel protein "
    "with no relative in the reference set scores low by construction.",
    icon=":material/warning:",
)

with st.sidebar:
    st.header("Reference set")
    try:
        index = load_index()
        summary = loader.db_summary()
        st.metric("Allergen sequences", f"{summary['n_sequences']:,}")
        st.metric("Source organisms", f"{summary['n_organisms']:,}")
        st.caption(f"{summary['n_with_iuis_name']:,} carry a WHO/IUIS allergen name.")
        meta = download.db_metadata().get("UniProtKB", {})
        if meta:
            st.caption(f"UniProt query `{meta.get('query', '')}`  \n"
                       f"Downloaded {meta.get('downloaded_utc', 'unknown')}")
        db_ready = True
    except FileNotFoundError:
        db_ready = False
        st.error("No allergen database cached yet.")
        st.code("python scripts/fetch_data.py", language="bash")

    st.header("Signals")
    st.caption(
        f"Rule-based: {config.WINDOW_SIZE}-mer windows over "
        f"{config.IDENTITY_THRESHOLD:.0%} identity, plus exact "
        f"{config.EPITOPE_K_STRICT}-mer and {config.EPITOPE_K_LOOSE}-mer matches."
    )
    use_embeddings = st.toggle(
        "Use ESM-2 embeddings",
        value=False,
        help="Adds remote-homology detection with a protein language model. The first "
             "run embeds the whole reference set, which takes a few minutes on CPU and "
             "is then cached.",
        disabled=not db_ready,
    )

if not db_ready:
    st.stop()

tab_paste, tab_upload, tab_examples = st.tabs(["Paste sequence", "Upload FASTA", "Examples"])
text = ""

with tab_paste:
    text = st.text_area(
        "Protein sequence (raw amino acids or FASTA)",
        height=160,
        placeholder="MAKLTILVALALFLLAAHASA...",
    )

with tab_upload:
    uploaded = st.file_uploader("FASTA file", type=["fasta", "fa", "faa", "txt"])
    if uploaded is not None:
        text = uploaded.read().decode("utf-8", errors="replace")
        st.success(f"Loaded {uploaded.name}")

with tab_examples:
    example_dir = Path(__file__).resolve().parent.parent / "examples"
    files = sorted(example_dir.glob("*.fasta")) if example_dir.exists() else []
    if not files:
        st.info("No examples cached yet.")
        st.code("python scripts/fetch_examples.py", language="bash")
    else:
        choice = st.selectbox("Demo case", files, format_func=lambda p: p.stem)
        if st.button("Load this example"):
            text = choice.read_text(encoding="utf-8")
            st.session_state["loaded_text"] = text

if not text and "loaded_text" in st.session_state:
    text = st.session_state["loaded_text"]

if st.button("Screen sequence", type="primary", disabled=not text.strip()):
    queries = loader.parse_fasta(text)
    if not queries:
        st.error("No sequence found in that input.")
        st.stop()

    emb_index, embedder = (None, None)
    if use_embeddings:
        try:
            emb_index, embedder = load_embedding_index()
        except RuntimeError as exc:
            st.error(str(exc))

    for qs in queries:
        st.divider()
        st.header(f"{qs.name}")
        st.caption(f"{len(qs.sequence):,} amino acids")
        with st.spinner("Screening..."):
            result = screen.screen_sequence(
                qs, index=index, embedding_index=emb_index, embedder=embedder, score=False
            )
            breakdown = fusion.fuse(result)
            result.score, result.band = breakdown.score, breakdown.band
        render_result(result, breakdown)

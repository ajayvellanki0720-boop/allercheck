"""Build Figures 1 and 2 of the AllerCheck paper.

Every plotted quantity comes from the real-data run of 2026-12-16 against the
922-sequence UniProt allergen reference set. The shuffle-null panels are drawn
from the reported null mean and standard deviation of the 16 composition-
preserving shuffles of each query; no value is simulated or invented.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9,
    "axes.linewidth": 0.8,
    "savefig.dpi": 300,
})

INK = "#1a1a1a"
HOM = "#1b5e9c"      # homolog / signal
NON = "#9c4a1b"      # non-homolog
GREY = "#8a8a8a"
BAND = "#c9d6e3"

OUT = "/mnt/project-files/paper/figures"
import os
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- Figure 1
fig, ax = plt.subplots(figsize=(7.0, 3.5))
ax.set_xlim(0, 100); ax.set_ylim(0, 54); ax.axis("off")


def box(x, y, w, h, text, fc="white", ec=INK, lw=0.9, fs=8.2, weight="normal"):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
        linewidth=lw, edgecolor=ec, facecolor=fc, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color=INK, zorder=3, weight=weight, linespacing=1.35)


def arrow(x1, y1, x2, y2, style="-|>", color=INK, lw=0.9, ls="-"):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle=style, mutation_scale=9,
        linewidth=lw, color=color, zorder=1, linestyle=ls,
        shrinkA=0, shrinkB=0))


# query
box(1, 24, 20, 9, "Query\nsequence", fc="#f2f2f2", weight="bold")

# reference set
box(1, 5, 20, 11.5,
    "Reference set\nUniProtKB KW-0020\n922 seqs, 225,314 aa", fc="#f2f2f2", fs=7.6)

# three signals
sig_x = 31
box(sig_x, 36, 29, 11,
    "80-residue identity window\nungapped diagonal scan, >35% identity", fs=8.0)
box(sig_x, 22, 29, 11,
    "Exact shared stretches\n8-mers and 6-mers, vs. chance", fs=8.0)
box(sig_x, 8, 29, 11,
    "Calibrated ESM-2 similarity\n16-shuffle per-query null", fs=8.0)

for ys in (41.5, 27.5, 13.5):
    arrow(21.6, 28.5, sig_x - 0.6, ys)
    arrow(21.6, 10.7, sig_x - 0.6, ys - 2.0, color=GREY, ls=(0, (2.5, 2)))

# weights
for ys, w in ((41.5, "0.50"), (27.5, "0.20"), (13.5, "0.30")):
    ax.text(62.6, ys + 1.6, w, ha="center", va="center", fontsize=7.4,
            color=GREY, style="italic")
    arrow(60.6, ys, 68.4, 27.5, color=GREY, lw=0.8)

# fusion
box(68, 20, 14, 15,
    "Fusion\n\nstrongest\nsignal,\nraised by\nagreement", fs=7.6)

arrow(82.6, 27.5, 86.4, 27.5)

# output
box(86, 17, 13, 21,
    "Score\n0\u2013100\n\nLOW\nMEDIUM\nHIGH\n\n+ evidence", fc="#f2f2f2", fs=7.8,
    weight="bold")

ax.text(50, 1.5,
        "every reported score carries the matched allergen, the aligned region, "
        "the percent identity and the source accession",
        ha="center", va="center", fontsize=7.2, color=GREY, style="italic")

fig.tight_layout(pad=0.2)
fig.savefig(f"{OUT}/fig1_pipeline.pdf", bbox_inches="tight")
fig.savefig(f"{OUT}/fig1_pipeline.png", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 2
# Real-run values (paper_data/shuffle_null.json, 2026-12-16).
CASES = [
    dict(name="Ara h 2", sub="homolog",
         nn="nearest: Ara h 2 (Q6PSU2)", real=1.0000, mu=0.9428, sd=0.0098,
         z=+5.82, color=HOM),
    dict(name="Human GAPDH", sub="non-homolog",
         nn="nearest: Sal s 3.0101 (salmon)", real=0.9763, mu=0.9774,
         sd=0.0097, z=-0.11, color=NON),
]

fig = plt.figure(figsize=(7.2, 3.2))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.05], wspace=0.30)

YLO, YHI = 0.9095, 1.009
axes = []
for i, c in enumerate(CASES):
    ax = fig.add_subplot(gs[0, i])
    axes.append(ax)
    mu, sd = c["mu"], c["sd"]

    for k, alpha in ((3, 0.25), (2, 0.40), (1, 0.60)):
        ax.axhspan(mu - k * sd, mu + k * sd, color=BAND, alpha=alpha,
                   lw=0, zorder=0)
    ax.axhline(mu, color=GREY, lw=0.9, zorder=1)

    if abs(c["z"]) > 1:
        ax.annotate("", xy=(0.5, c["real"]), xytext=(0.5, mu),
                    arrowprops=dict(arrowstyle="<->", color=c["color"],
                                    lw=1.0, shrinkA=1, shrinkB=3), zorder=4)
    ax.plot([0.5], [c["real"]], marker="D", ms=6.5, color=c["color"],
            zorder=5, clip_on=False)
    ax.plot([0.5], [c["real"]], marker="D", ms=6.5, mfc="none",
            mec="white", mew=0.6, zorder=6, clip_on=False)

    if c["z"] > 1:
        ax.text(0.5, c["real"] + 0.0035, "$z = %+.2f$" % c["z"],
                ha="center", va="bottom", fontsize=9.2, weight="bold",
                color=c["color"], zorder=7)
    else:
        ax.text(0.62, c["real"] - 0.0015, "$z = %+.2f$" % c["z"],
                ha="left", va="top", fontsize=9.2, weight="bold",
                color=c["color"], zorder=7)
    ax.text(0.5 if c["z"] > 1 else 0.38,
            c["real"] - (0.004 if c["z"] > 1 else 0.0015),
            "%.4f" % c["real"],
            ha="center" if c["z"] > 1 else "right",
            va="top", fontsize=6.9, color=GREY, zorder=7)

    ax.set_ylim(YLO, YHI)
    ax.set_xlim(0, 1)
    ax.set_xticks([])
    ax.set_title("%s\n%s" % (c["name"], c["sub"]), fontsize=8.5, pad=7,
                 linespacing=1.35)
    ax.text(0.5, -0.075, c["nn"], ha="center", va="top", fontsize=6.9,
            color=GREY, transform=ax.transAxes)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if i == 0:
        ax.set_ylabel("cosine similarity to nearest allergen", fontsize=8)
        ax.tick_params(axis="y", labelsize=7.4, width=0.8)
        ax.text(0.97, mu, "16-shuffle null\nmean $\\pm$ 1, 2, 3 s.d.",
                ha="right", va="center", fontsize=6.7, color=GREY,
                transform=ax.get_yaxis_transform(), linespacing=1.3,
                zorder=7)
    else:
        ax.tick_params(axis="y", labelleft=False, left=False)
        ax.spines["left"].set_visible(False)

# panel C: the separation argument
ax = fig.add_subplot(gs[0, 2])
raw = [CASES[0]["real"], CASES[1]["real"]]
zed = [CASES[0]["z"], CASES[1]["z"]]

ax.plot([0, 0], raw, color=GREY, lw=1.0, zorder=1)
ax.scatter([0, 0], raw, c=[HOM, NON], s=36, zorder=3, marker="D")
ax.set_xlim(-0.6, 2.4)
ax.set_ylim(YLO, YHI)
ax.set_yticks([0.92, 0.94, 0.96, 0.98, 1.00])
ax.tick_params(axis="y", labelsize=7.4, colors=GREY, width=0.8)
ax.set_xticks([0, 1.5])
ax.set_xticklabels(["raw\ncosine", "calibrated\n$z$"], fontsize=8)
ax.annotate("", xy=(-0.26, raw[0]), xytext=(-0.26, raw[1]),
            arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.8))
ax.text(-0.33, (raw[0] + raw[1]) / 2, "$\\Delta\\,0.024$", ha="right",
        va="center", fontsize=7.6, color=GREY, rotation=90)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.spines["left"].set_color(GREY)

axz = ax.twinx()
axz.plot([1.5, 1.5], zed, color=INK, lw=1.0, zorder=1)
axz.scatter([1.5, 1.5], zed, c=[HOM, NON], s=36, zorder=3, marker="D")
axz.axhline(3.0, color=INK, lw=0.8, ls=(0, (3, 2)), zorder=2)
axz.text(-0.5, 3.12, "$Z_{\\mathrm{floor}} = 3$", ha="left", va="bottom",
         fontsize=6.9, color=INK)
axz.set_ylim(-1.9, 7.3)
axz.set_yticks([0, 2, 4, 6])
axz.tick_params(axis="y", labelsize=7.4, width=0.8)
axz.annotate("", xy=(1.88, zed[0]), xytext=(1.88, zed[1]),
             arrowprops=dict(arrowstyle="<->", color=INK, lw=0.8))
axz.text(1.95, (zed[0] + zed[1]) / 2, "$\\Delta\\,5.93$", ha="left",
         va="center", fontsize=7.6, color=INK, weight="bold", rotation=90)
for sp in ("top", "left"):
    axz.spines[sp].set_visible(False)
ax.set_title("separation\nhomolog vs. non-homolog", fontsize=8.5, pad=7,
             linespacing=1.35)

fig.savefig(f"{OUT}/fig2_shuffle_null.pdf", bbox_inches="tight")
fig.savefig(f"{OUT}/fig2_shuffle_null.png", bbox_inches="tight")
plt.close(fig)
print("figures written to", OUT)

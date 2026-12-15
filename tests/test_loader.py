"""Step 1 tests: parsing, cleaning, dedupe, allergen-name extraction.

These run with no network and no downloaded database.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck.data import loader                        # noqa: E402
from allercheck.data.models import AllergenRecord         # noqa: E402

TSV = (
    "Entry\tEntry Name\tProtein names\tOrganism\tProtein families\t"
    "Allergenic Properties\tLength\tSequence\n"
    "Q6PSU2\tCONG7_ARAHY\tConglutin-7 (Allergen Ara h 2) (2S albumin)\t"
    "Arachis hypogaea\t2S seed storage albumins family\t"
    "ALLERGEN: Causes an allergic reaction in human.\t172\t"
    "MAKLTILVALALFLLAAHASARQQWELQGDRRCQSQLER\n"
    "P15494\tBETV1_BETPN\tMajor pollen allergen Bet v 1-A\tBetula pendula\t"
    "BetVI family\tALLERGEN: Causes an allergic reaction.\t160\t"
    "MGVFNYETETTSVIPAARLFKAFILDGDNLFPKVAPQAI\n"
    "DUPE01\tDUPE_TEST\tDuplicate of Ara h 2\tArachis hypogaea\t\t\t172\t"
    "MAKLTILVALALFLLAAHASARQQWELQGDRRCQSQLER\n"
    "SHORT1\tSHORT_TEST\tToo short to be useful\tTestus organismus\t\t\t10\t"
    "MAKLTILVAL\n"
)


def _write(tmp: Path) -> Path:
    p = tmp / "allergens.tsv"
    p.write_text(TSV, encoding="utf-8")
    return p


def test_parse_and_filter(tmp_path):
    records = loader.parse_uniprot_tsv(_write(tmp_path))
    accs = {r.accession for r in records}
    assert "SHORT1" not in accs, "sequences under MIN_DB_SEQ_LEN must be dropped"
    assert len(records) == 2, "the duplicate sequence must collapse into one entry"


def test_duplicate_keeps_named_entry(tmp_path):
    records = loader.parse_uniprot_tsv(_write(tmp_path))
    peanut = [r for r in records if r.organism == "Arachis hypogaea"]
    assert len(peanut) == 1
    assert peanut[0].accession == "DUPE01" or peanut[0].allergen_name == "Ara h 2"
    # The representative we keep must be the one we can name.
    assert peanut[0].allergen_name == "Ara h 2"


def test_allergen_name_extraction():
    assert loader.extract_allergen_name("Conglutin-7 (Allergen Ara h 2)") == "Ara h 2"
    assert loader.extract_allergen_name("Major pollen allergen Bet v 1-A") == "Bet v 1"
    assert loader.extract_allergen_name("Ovalbumin (Allergen Gal d 1.0101)") == "Gal d 1.0101"
    assert loader.extract_allergen_name("Glyceraldehyde-3-phosphate dehydrogenase") == ""


def test_clean_sequence_masks_nonstandard():
    assert loader.clean_sequence(" ma kl\nti l ") == "MAKLTIL"
    assert loader.clean_sequence("MAKL*TIL") == "MAKLXTIL"
    assert loader.clean_sequence("MAKBZU") == "MAKXXX"


def test_parse_fasta_multi():
    seqs = loader.parse_fasta(">one desc here\nMAKL\nTIL\n>two\nQQWE")
    assert [s.name for s in seqs] == ["one desc here", "two"]
    assert seqs[0].sequence == "MAKLTIL"


def test_parse_fasta_bare_sequence():
    seqs = loader.parse_fasta("makltil\nqqwe")
    assert len(seqs) == 1
    assert seqs[0].sequence == "MAKLTILQQWE"
    assert seqs[0].name == "query"


def test_record_label_and_url():
    r = AllergenRecord("Q6PSU2", "CONG7_ARAHY", "Conglutin-7", "Ara h 2",
                       "Arachis hypogaea", "MAKL", "UniProt")
    assert r.label == "Ara h 2 (Arachis hypogaea)"
    assert r.url.endswith("Q6PSU2")

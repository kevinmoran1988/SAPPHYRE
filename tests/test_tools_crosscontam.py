"""Auto-generated unit tests for sapphyre/tools/crosscontam.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.tools.crosscontam import _extract_taxa
from sapphyre.tools.crosscontam import apply_gene


def test__extract_taxa():
    assert (_extract_taxa('g|t|TAX99|node')) == ('TAX99')
    assert (_extract_taxa('short')) == ('')


def test_apply_gene_skips_aa_without_nt(tmp_path):
    for name in ("nt", "aa", "nt_align", "aa_align", "nt_out", "aa_out"):
        (tmp_path / name).mkdir()
    (tmp_path / "nt" / "g1.nt.fa").write_text(">g1|R|A|1|2\nATGAAA\n")
    (tmp_path / "aa" / "g1.aa.fa").write_text(">g1|R|ref|.\nMK\n>g1|R|A|1|2\nMK\n")
    dirs = [str(tmp_path / name) for name in ("nt", "aa", "aa_align", "nt_align", "nt_out", "aa_out")]
    apply_gene("g1.nt.fa", {"g1|R|A|1|2"}, *dirs, False)
    assert (sorted(p.name for p in (tmp_path / "nt_out").iterdir()), sorted(p.name for p in (tmp_path / "aa_out").iterdir())) == (([], []))
    apply_gene("g1.nt.fa", set(), *dirs, False)
    assert (sorted(p.name for p in (tmp_path / "nt_out").iterdir()), sorted(p.name for p in (tmp_path / "aa_out").iterdir())) == ((['g1.nt.fa'], ['g1.aa.fa']))

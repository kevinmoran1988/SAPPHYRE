"""Auto-generated unit tests for sapphyre/utils/diamond_utils.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.diamond_utils import NodeWindow


def test_NodeWindow___contains__():
    assert (103 in NodeWindow([10, 100, 200], 5)) == (True)
    assert (106 in NodeWindow([10, 100, 200], 5)) == (False)
    assert (10 in NodeWindow([10, 100, 200], 5)) == (True)
    assert (10 in NodeWindow([], 5)) == (False)


def _hits_frame(rows):
    """Minimal hits frame: (header, target) pairs as diamond's parse_csv yields."""
    import polars as pl

    return pl.DataFrame(
        {"header": [h for h, _ in rows], "target": [t for _, t in rows]},
        schema={"header": pl.UInt32, "target": pl.Categorical},
    )


def _index(df, target_to_taxon):
    from sapphyre.utils.diamond_utils import gene_index, ref_taxa_index

    taxon_index, _hit, _present, _missing = ref_taxa_index(df, target_to_taxon)
    return taxon_index, gene_index(df, target_to_taxon)


def test_count_genes_per_taxon_caps_one_per_gene():
    """A reference hitting one gene across many chunks counts once."""
    from sapphyre.utils.diamond_utils import count_genes_per_taxon

    rows = [(chunk, "geneA|ant_seq") for chunk in range(50)]
    rows += [(0, "geneA|moth_seq"), (1, "geneB|moth_seq")]
    df = _hits_frame(rows)
    target_to_taxon = {
        "geneA|ant_seq": ("geneA", "ant", None),
        "geneA|moth_seq": ("geneA", "moth", None),
        "geneB|moth_seq": ("geneB", "moth", None),
    }
    taxon_index, category_to_gene = _index(df, target_to_taxon)

    assert count_genes_per_taxon(df, taxon_index, category_to_gene) == [("moth", 2), ("ant", 1)]


def test_count_genes_per_taxon_merges_variants_and_honours_rows():
    """Variants of one taxon share its per-gene slot; the row mask still applies."""
    from numpy import array

    from sapphyre.utils.diamond_utils import count_genes_per_taxon

    rows = [
        (0, "geneA|moth_seq"), (1, "geneA|moth_alt"),  # same taxon, same gene
        (2, "geneB|ant_seq"), (3, "geneC|ant_seq"),
    ]
    df = _hits_frame(rows)
    target_to_taxon = {
        "geneA|moth_seq": ("geneA", "moth", None),
        "geneA|moth_alt": ("geneA", "moth", None),
        "geneB|ant_seq": ("geneB", "ant", None),
        "geneC|ant_seq": ("geneC", "ant", None),
    }
    taxon_index, category_to_gene = _index(df, target_to_taxon)

    assert count_genes_per_taxon(df, taxon_index, category_to_gene) == [("ant", 2), ("moth", 1)]

    keep = array([True, True, True, False])
    assert count_genes_per_taxon(df, taxon_index, category_to_gene, keep) == [
        ("ant", 1), ("moth", 1),
    ]


def test__run_diamond_passes_translation_table(monkeypatch, tmp_path):
    from decimal import Decimal
    import sapphyre.utils.diamond_utils as du

    calls = []
    monkeypatch.setattr(du, "run_tool", lambda cmd, *a, **k: calls.append(cmd))
    out = str(tmp_path / "hits.tsv")
    du._run_diamond("db.dmnd", "reads.fa", out, "fast", Decimal("1e-6"), 10, 2, "normal", 0, 5, 15)
    du._run_diamond("db.dmnd", "reads.fa", out, "fast", Decimal("1e-6"), 10, 2, "normal", 0)
    assert ([cmd[cmd.index("--query-gencode") + 1] for cmd in calls]) == (['5', '1'])
    assert ([cmd[cmd.index("--min-orf") + 1] for cmd in calls]) == (['15', '30'])

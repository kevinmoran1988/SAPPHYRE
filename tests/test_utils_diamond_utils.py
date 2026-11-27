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


def test_NodeWindow_keeps_to_the_hit_scaffold():
    scaffold = lambda n: "A" if n < 200 else "B"  # node ids numbered scaffold by scaffold
    window = NodeWindow([150], 200, scaffold)
    assert 120 in window
    assert 250 not in window  # within 200 ids, but on the next scaffold
    assert 250 in NodeWindow([150], 200)
    assert window.span(150, 0, 1000) == range(0, 200)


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


def _top_refs(monkeypatch, tmp_path, n):
    import sapphyre.utils.diamond_utils as du

    monkeypatch.setattr(du, "famsa_align", lambda recs: recs)
    refs = [f"r{i}" for i in range(n)]
    (tmp_path / "g.fa").write_text("".join(f">{r}\nMKV\n" for r in refs))
    top = tmp_path / "top"
    top.mkdir()
    return refs, {r: r for r in refs}, top  # one sequence per taxon, as in ORGRv3


def _headers(path):
    return [line[1:].strip() for line in path.read_text().splitlines() if line.startswith(">")]


def test_an_over_cap_gene_is_cut_into_reference_groups_from_its_order(monkeypatch, tmp_path):
    from sapphyre.utils.diamond_utils import top_reference_realign

    refs, target_to_taxon, top = _top_refs(monkeypatch, tmp_path, 5)
    order = ["r3", "r0", "r4", "r1", "r2"]
    gene, picked, groups = top_reference_realign(
        set(), False, str(tmp_path), ".fa", {}, target_to_taxon, refs,
        str(top), "g", -1, 2, 500, "famsa", order, True,
    )
    assert groups == {
        "iteration1_g_group0": ["r3", "r0"],
        "iteration1_g_group1": ["r4", "r1"],
        "iteration1_g_group2": ["r2"],
    }
    assert sorted(picked) == refs  # every hit reference stays a top reference
    assert _headers(top / "iteration1_g_group1.aln.fa") == ["r4", "r1"]
    # the base file takes the cap round-robin across groups
    assert _headers(top / "g.aln.fa") == ["r3", "r4"]


def test_an_iterate_group_gene_is_cut_without_a_second_prefix(monkeypatch, tmp_path):
    from sapphyre.utils.diamond_utils import top_reference_realign
    from sapphyre.utils.reporter_utils import normalize_gene_name

    refs, target_to_taxon, top = _top_refs(monkeypatch, tmp_path, 3)
    (tmp_path / "iteration2_g_group0.fa").write_text((tmp_path / "g.fa").read_text())
    _, _, groups = top_reference_realign(
        set(), False, str(tmp_path), ".fa", {}, target_to_taxon, refs,
        str(top), "iteration2_g_group0", -1, 2, 500, "famsa", refs, True,
    )
    assert list(groups) == ["iteration2_g_group0_group0", "iteration2_g_group0_group1"]
    assert {normalize_gene_name(g) for g in groups} == {"g"}


def test_a_gene_under_the_cap_or_not_grouped_keeps_one_top_file(monkeypatch, tmp_path):
    from sapphyre.utils.diamond_utils import top_reference_realign

    refs, target_to_taxon, top = _top_refs(monkeypatch, tmp_path, 5)

    def run(cap, grouped):
        return top_reference_realign(
            set(), False, str(tmp_path), ".fa", {}, target_to_taxon, refs,
            str(top), "g", -1, cap, 500, "famsa", None, grouped,
        )

    assert run(5, True) == ("g", refs, None)
    assert run(2, False) == ("g", refs[:2], None)
    assert sorted(p.name for p in top.iterdir()) == ["g.aln.fa"]


def test_the_min_fallback_still_leaves_out_exclusive_refs(monkeypatch, tmp_path):
    from sapphyre.utils.diamond_utils import top_reference_realign

    refs, target_to_taxon, top = _top_refs(monkeypatch, tmp_path, 3)
    # Only r0 has a hit, under the minimum of 2: the fallback takes every
    # reference of the gene except the exclusive one.
    _, picked, _ = top_reference_realign(
        {"r2"}, False, str(tmp_path), ".fa", {}, target_to_taxon, ["r0"],
        str(top), "g", 2, 10, 500, "famsa",
    )
    assert picked == ["r0", "r1"]
    assert _headers(top / "g.aln.fa") == ["r0", "r1"]

def test_hits_split_into_group_genes_seeded_per_locus():
    from sapphyre.genomic.diamond import _group_reference_entries, _split_into_groups
    from sapphyre.utils.diamond_utils import Hit

    def hit(node, ref):
        return Hit(node, ref, 1, 1e-10, 50.0, 1, 30, "g", f"u{node}{ref}", ref)

    groups = {"g": {"iteration1_g_group0": ["a1", "a2"], "iteration1_g_group1": ["b1"]}}
    # locus 1: nodes 1-2 (group0 and group1 hits); locus 2: node 3 far away (group0 only)
    coords = {"1": ("s", 100, 0, 0, 0), "2": ("s", 900, 0, 0, 0), "3": ("s", 900_000, 0, 0, 0)}
    output = {"g": [hit(1, "a1"), hit(2, "b1"), hit(3, "a2")], "other": [hit(9, "x")]}
    _split_into_groups(output, groups, coords, 50_000)

    nodes = {g: sorted(h.node for h in hits) for g, hits in output.items()}
    assert nodes == {"other": [9], "iteration1_g_group0": [1, 2, 3], "iteration1_g_group1": [1, 2]}
    assert {h.gene for h in output["iteration1_g_group1"]} == {"iteration1_g_group1"}

    picked, variants = _group_reference_entries(
        groups, {"g": ["g|a1", "g|a2", "g|b1"]}, {"g|a1": ["g", "A"], "g|a2": ["g", "A2"], "g|b1": ["g", "B"]},
    )
    assert picked == {"iteration1_g_group0": ["A", "A2"], "iteration1_g_group1": ["B"]}
    assert variants == {"iteration1_g_group0": ["g|a1", "g|a2"], "iteration1_g_group1": ["g|b1"]}


def test_group_gene_names_round_trip_to_their_base_gene():
    import re

    from sapphyre.utils.reporter_utils import normalize_gene_name

    assert normalize_gene_name("iteration1_GH23_group2") == "GH23"
    aligner_group = re.compile(r"^iteration\d+_(.*)_group\d+\.aln\.fa(?:\.gz)?$")
    assert aligner_group.match("iteration1_GH23_group2.aln.fa").group(1) == "GH23"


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


def test_internal_filter_kicks_the_weaker_of_two_overlapping_hits():
    from sapphyre.utils.diamond_utils import Hit, InternalArgs, internal_filter

    weak = Hit(7, "r1", 2, 1e-10, 49.3, 673, 1224, "g", "weak", "r")
    strong = Hit(7, "r2", -1, 1e-12, 52.8, 782, 958, "g", "strong", "r")
    # genome hits arrive in frame-visit order, so the weaker one can come first
    for hits in ([weak, strong], [strong, weak]):
        assert internal_filter(InternalArgs("g", [hits], False)).this_kicks == {"weak"}

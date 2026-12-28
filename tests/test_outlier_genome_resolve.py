"""Auto-generated unit tests for sapphyre/outlier/genome_resolve.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.outlier.genome_resolve import del_cols
from sapphyre.outlier.genome_resolve import get_coverage
from sapphyre.outlier.genome_resolve import count_trimmed_codons
from sapphyre.outlier.genome_resolve import check_covered_bad_regions


def test_del_cols():
    assert (del_cols("ABCDE", {1,3})) == ('A-C-E')
    assert (del_cols("ABCDEF", {1}, True)) == ('ABC---')
    assert (del_cols("ABCDE", set())) == ('ABCDE')
    assert (del_cols("ABCDE", {10})) == ('ABCDE')


def test_get_coverage():
    assert (get_coverage(["A-C-","-B-D"], 4)) == (1.0)
    assert (get_coverage(["----"], 4)) == (0.0)


def test_count_trimmed_codons():
    assert (count_trimmed_codons("AAABBBCCC","---BBB---")) == ((1, 1))
    assert (count_trimmed_codons("AAABBBCCC","---------")) == (None)
    assert (count_trimmed_codons("AAABBBCCCDDD","---BBBCCC---")) == ((1, 1))


def test_check_covered_bad_regions():
    assert (check_covered_bad_regions("AAXXXAA", 2)) == ((2, 5))
    assert (check_covered_bad_regions("AXXXXA", 2)) == ((1, 5))
    assert (check_covered_bad_regions("AAXAXAA", 3)) == ((None, None))
    assert (check_covered_bad_regions("AAAAA", 2)) == ((None, None))


def test_log_resolved_consensus_alt_splice_log(monkeypatch, tmp_path):
    import sapphyre.outlier.genome_resolve as gr
    import sapphyre.utils.alt_splice_cluster as asc

    def fake(gene, *args, debug=False, log_dir=None):
        asc._dbg_lines = [] if asc._alt_splice_debug else None
        asc._log("gene %s", gene)
        if asc._dbg_lines is not None:
            asc._dbg_taken.extend(asc._dbg_lines)
        asc._dbg_lines = None
        return (gene,)

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(gr, "_resolve_gene", fake)
    assert gr.log_resolved_consensus("g1", debug=1) == ("g1", [], [])
    assert gr.log_resolved_consensus("g2", debug=2) == ("g2", ["gene g2"], [])
    assert gr.log_resolved_consensus("g3", debug=2) == ("g3", ["gene g3"], [])
    assert asc._alt_splice_debug is False
    assert list(tmp_path.iterdir()) == []


def test_drop_duplicate_rows():
    from sapphyre.outlier.genome_resolve import drop_duplicate_rows
    rows = [
        "g.aa.fa,0,3,0.9,0,1; 2; 3,,BASE,,",
        "g.aa.fa,0_1,3,0.9,0,3; 2; 1,,IMX,,",          # same records as the BASE once resolve kicked one
        "g.aa.fa,1,2,0.8,0,7; 8,,BASE,,",
        "g.aa.fa,1_2,3,0.8,0,7; 9; 10,,N-terminal,,",
        "g.aa.fa,1_1,3,0.8,0,7; 9; 10,,N-terminal,,",  # two alternatives become equal: lower suffix stays
        "g.aa.fa,2,2,0.7,0,4; 5,,,,",
    ]
    out, dropped = drop_duplicate_rows(rows)
    assert out == ["g.aa.fa,0,3,0.9,0,1; 2; 3,,,,",
                   "g.aa.fa,1,2,0.8,0,7; 8,,BASE,,",
                   "g.aa.fa,1_1,3,0.8,0,7; 9; 10,,N-terminal,,",
                   "g.aa.fa,2,2,0.7,0,4; 5,,,,"]
    assert sorted(dropped) == [("0_1", "0"), ("1_2", "1_1")]


def test_serial_taxa_each_write_their_own_resolve_debug_log(tmp_path, monkeypatch):
    from argparse import Namespace

    from sapphyre.outlier import genome_resolve as gr

    monkeypatch.chdir(tmp_path)
    taxa = []
    for name in ("T1.fa", "T2.fa"):
        taxon = tmp_path / "datasets" / name
        (taxon / "sequences").mkdir(parents=True)
        (taxon / "sequences" / "genomic.json").write_text('{"is_genome": true}')
        blosum = taxon / "OS" / "iteration1" / "outlier" / "blosum"
        for kind in ("aa", "nt"):
            (blosum / kind).mkdir(parents=True)
        (blosum / "aa" / "g1.aa.fa").write_text(
            ">g1|r1|R|.\nMKVLAAGIFG\n>g1|q|T|NODE_1|1|1\nMKVLAAGIFG\n")
        (blosum / "nt" / "g1.nt.fa").write_text(
            ">g1|q|T|NODE_1|1|1\nATGAAAGTGCTGGCGGCGGGCATTTTTGGC\n")
        (blosum / "OS_coords.gff").write_text(
            "##gff-version 3\nsc1\tSapphyre\texon\t100\t129\t30.0\t+\t.\tName=1;Parent=g1;\n")
        taxa.append(taxon)
    args = dict(orthoset="OS", compress=False, debug=1, processes=1,
                resolve_consensus=0.65, resolve_min_ambig=7, resolve_region_overlap=0.15)
    for taxon in taxa:
        gr.main(Namespace(INPUT=str(taxon), **args), "blosum")
    assert gr._log_file is None
    for taxon in taxa:
        log = taxon / "OS" / "iteration1" / "logs" / "resolve_debug.log"
        assert log.read_text().count("cluster_gene took") == 1


def _span(seq):
    from types import SimpleNamespace

    from sapphyre_tools import find_index_pair
    start, end = find_index_pair(seq, "-")
    return SimpleNamespace(sequence=seq, start=start, end=end)


def test_split_trims_stay_inside_the_overlap():
    from sapphyre.outlier.genome_resolve import _split_trims
    from sapphyre.utils.split_calc import build_ref_columns

    ref = "MKVLAAGIFG" * 10
    refs = build_ref_columns([ref, ref])
    # a 100-col record matching the references contains a diverged 20-59 record
    outer, inner = _span(ref), _span("-" * 20 + "W" * 40 + "-" * 40)
    k, outer_cut, inner_cut = _split_trims(outer, inner, (20, 60), refs)
    assert (k, outer_cut, inner_cut) == (60, set(), set(range(20, 60)))
    # the same pair given in the other order: roles follow the spans
    k, inner_cut2, outer_cut2 = _split_trims(inner, outer, (20, 60), refs)
    assert (inner_cut2, outer_cut2) == (set(range(20, 60)), set())


def test_split_trims_left_right_pair_is_unchanged():
    from sapphyre.outlier.genome_resolve import _split_trims
    from sapphyre.utils.split_calc import build_ref_columns

    ref = "MKVLAAGIFG" * 10
    refs = build_ref_columns([ref, ref])
    # a covers 0-59 and is wrong at 50-59; b covers 40-99 and is wrong at 40-44
    a = _span(ref[:50] + "W" * 10 + "-" * 40)
    b = _span("-" * 40 + "W" * 5 + ref[45:])
    assert _split_trims(a, b, (40, 60), refs) == (50, set(range(50, 60)), set(range(40, 50)))


def test_split_trims_leave_no_column_uncovered_after_an_inversion():
    from itertools import combinations

    from sapphyre_tools import find_index_pair

    from sapphyre.outlier.genome_resolve import _split_trims, del_cols
    from sapphyre.utils.split_calc import build_ref_columns

    ref = "MKVLAAGIFG" * 10
    refs = build_ref_columns([ref, ref])
    put = lambda lo, hi, bad=(): _span("".join(
        ("W" if i in bad else ref[i]) if lo <= i < hi else "-" for i in range(100)))
    # A splits B at 60 and C at 50, so C then starts before B; the old rule then cut C over 50-59, which only C held
    recs = [put(0, 70, range(50, 70)), put(40, 90, range(40, 60)), put(45, 100, range(45, 50))]
    for prev, node in combinations(recs, 2):
        ov = (max(prev.start, node.start), min(prev.end, node.end))
        if ov[0] >= ov[1]:
            continue
        _k, cut_prev, cut_node = _split_trims(prev, node, ov, refs)
        for r, cut in ((prev, cut_prev), (node, cut_node)):
            r.sequence = del_cols(r.sequence, cut)
            r.start, r.end = find_index_pair(r.sequence, "-")
    assert {i for r in recs for i, c in enumerate(r.sequence) if c != "-"} == set(range(100))


def test_no_region_is_ruled_out_only_where_the_consensus_has_none():
    """_may_have_region may say yes for nothing, never no for a region check_covered_bad_regions finds."""
    import random
    from sapphyre_tools import convert_consensus, dumb_consensus, find_index_pair
    from sapphyre.outlier.genome_resolve import _may_have_region, check_covered_bad_regions
    rng, ruled_out, regions = random.Random(7), 0, 0
    for _ in range(3000):
        width, base = 120, [rng.choice("ACGT") for _ in range(120)]
        rows = []
        for _ in range(rng.randint(1, 6)):
            a = rng.randrange(0, 100)
            b = rng.randint(a + 1, width)
            noise = rng.choice((0, 0.05, 0.3))
            rows.append("".join("-" if not a <= i < b or rng.random() < 0.05 else rng.choice("ACGT") if rng.random() < noise else c
                                for i, c in enumerate(base)))
        spans = [find_index_pair(r, "-") for r in rows]
        found = check_covered_bad_regions(convert_consensus(rows, dumb_consensus(rows, 0.75, 0)), 7)[0] is not None
        may = _may_have_region(rows, spans, 0.75, 7)
        assert may or not found
        ruled_out += not may
        regions += found
    assert ruled_out > 500 and regions > 500


def test_cluster_file_is_written_when_no_cluster_is_left(tmp_path, monkeypatch):
    # chelicerate genomes against the UGT set: the one hit left is too short, and exonfill then opens this file
    import csv
    from argparse import Namespace

    from sapphyre.outlier import genome_resolve as gr

    monkeypatch.chdir(tmp_path)
    taxon = tmp_path / "datasets" / "T1.fa"
    (taxon / "sequences").mkdir(parents=True)
    (taxon / "sequences" / "genomic.json").write_text('{"is_genome": true}')
    blosum = taxon / "OS" / "iteration1" / "outlier" / "blosum"
    for kind in ("aa", "nt"):
        (blosum / kind).mkdir(parents=True)
    ref = "MKVLAAGIFG" * 10
    (blosum / "aa" / "g1.aa.fa").write_text(f">g1|r1|R|.\n{ref}\n>g1|q|T|NODE_1|1|1\n{ref[:10] + '-' * 90}\n")
    (blosum / "nt" / "g1.nt.fa").write_text(f">g1|q|T|NODE_1|1|1\n{'ATGAAAGTGCTGGCGGCGGGCATTTTTGGC' + '-' * 270}\n")
    (blosum / "OS_coords.gff").write_text(
        "##gff-version 3\nsc1\tSapphyre\texon\t100\t129\t30.0\t+\t.\tName=1;Parent=g1;\n")
    gr.main(Namespace(INPUT=str(taxon), orthoset="OS", compress=False, debug=0, processes=1,
                      resolve_consensus=0.65, resolve_min_ambig=7, resolve_region_overlap=0.15), "blosum")
    with open(taxon / "OS" / "iteration1" / "outlier" / "resolve" / "resolve_clusters.csv") as fp:
        reader = csv.DictReader(fp)
        assert list(reader) == [] and "nodes_in_cluster" in reader.fieldnames
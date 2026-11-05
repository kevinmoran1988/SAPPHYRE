"""Auto-generated unit tests for sapphyre/consensus_merge.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

import pytest

from sapphyre.consensus_merge import get_IUPAC
from sapphyre.consensus_merge import expand_region
from sapphyre.consensus_merge import get_header_parts, Node
from sapphyre.consensus_merge import build_weighted_columns
from sapphyre.consensus_merge import do_consensus
from sapphyre.consensus_merge import get_node_gff_info
from sapphyre.consensus_merge import get_group_gff_coords_and_strand
from sapphyre.consensus_merge import _build_merge_header
from sapphyre.consensus_merge import detect_ambig_with_gaps


def test_get_IUPAC():
    assert (get_IUPAC({'A','G'})) == ('R')
    assert (get_IUPAC({'A','C','G','T'})) == ('N')
    assert (get_IUPAC({'A','-'})) == ('A')
    assert (get_IUPAC(set())) == ('N')


def test_expand_region():
    assert (expand_region((5,10),(2,20))) == ((2, 20))


def test_get_header_parts():
    assert (get_header_parts([Node('gene|refA|taxa1|node1','node1','AAT',2,0,3), Node('gene|refA|taxa1|node2','node2','AGT',1,0,3), Node('gene|refB|taxa1|node3','node3','AAT',1,0,3)])) == (('node1&&node2&&node3', 'refA', 'taxa1'))


def test_build_weighted_columns():
    assert (build_weighted_columns([Node('h|r|t|n1','n1','AAT',2,0,3), Node('h|r|t|n2','n2','AGT',1,0,3)])) == (([{'A': 3}, {'A': 2, 'G': 1}, {'T': 3}], [3, 3, 3]))


def test_do_consensus():
    assert (do_consensus([Node('h|r|t|1','1','AC',1,0,2), Node('h|r|t|2','2','AG',1,0,2)], 0.5)) == ('AX')


def test_get_node_gff_info():
    assert (get_node_gff_info('node1&&node2', {'node1': ('parent1', 100, 200, '+'), 'node2': ('parent1', 150, 250, '-')})) == (('parent1', 100, 200, '+'))
    assert (get_node_gff_info('nodeX', {'node1': ('parent1', 100, 200, '+')})) == ((None, None, None, None))


def test_get_group_gff_coords_and_strand():
    assert (get_group_gff_coords_and_strand([Node('h|r|t|a','a','AA',1,0,2), Node('h|r|t|b','b','AA',1,0,2)], {'a':('p',10,20,'+'), 'b':('p',30,40,'-')})) == (('10-40', '+'))


def test__build_merge_header():
    assert (_build_merge_header('geneX', [Node('gene|refA|taxa1|node1','node1','AAA',3,0,3), Node('gene|refA|taxa1|node2','node2','AAA',2,0,3)], False, False, None, {})) == (('node1&&node2', 'geneX|refA|taxa1|node1&&node2|5'))


def test_detect_ambig_with_gaps():
    assert (detect_ambig_with_gaps([Node('h|r|t|1','1','AAAA',1,0,4), Node('h|r|t|2','2','A--A',1,0,4), Node('h|r|t|3','3','A--A',1,0,4)], 0.25)) == ([((1, 2), [(1, 2)])])
    assert (detect_ambig_with_gaps([Node('h|r|t|1','1','AAAA',1,0,4), Node('h|r|t|4','4','AAAA',1,0,4)], 0.25)) == ([])


@pytest.mark.parametrize("packed", [False, True])
def test_exonfill_rows_are_read_by_cluster_index(tmp_path, packed):
    from sapphyre.consensus_merge import _read_rows, _row_spans
    from sapphyre.utils.checkpoint import FlatFolder, pack_flat
    rows = tmp_path / "rows"
    rows.mkdir()
    h = ">g|row|tax|clus_0_2\n"
    (rows / "g.rows.aa.fa").write_text(h + "-MK-L\n")
    (rows / "g.rows.nt.fa").write_text(h + "---ATGAAA---CTG\n")
    (rows / "g.pep.fa").write_text(h + "MKL\n")
    (rows / "g.cds.fa").write_text(h + "ATGAAACTG\n")
    (rows / "g.exons.tsv").write_text("# header\n0_2\t1\tr1\t100\t106\t+\t1\t2\t0\t1\t0\n"
                                      "0_2\t2\tr1\t200\t205\t+\t3\t3\t1\t0\t0\n")
    if packed:
        # as the exonfill stage leaves it: every file gzipped, sealed into one tar
        pack_flat(rows)
        assert sorted(p.name for p in rows.iterdir()) == [".checkpoint.tar"]
    folder = FlatFolder(rows)
    got, residues = _read_rows(folder, "g.aa.fa", "g.nt.fa")
    assert got == {"0_2": ("-MK-L", "---ATGAAA---CTG", "MKL", "ATGAAACTG")}
    assert residues == {("0_2", "r1"): (1, 3)}
    assert _row_spans(folder) == {("g", "0_2", "r1"): (100, 205)}
    assert _read_rows(folder, "h.aa.fa", "h.nt.fa") is None


def _rows_for(*specs):
    return [{"gene": "g", "cluster_index": ci, "cluster_coverage": str(cov),
             "nodes_in_cluster": "; ".join(nodes), "isoform_type": typ}
            for ci, cov, nodes, typ in specs]


# a fragment base (one exon) whose full-length alternatives differ at exon e4
_GFF = {"e1": ("r", 100, 150, "+"), "e2": ("r", 200, 250, "+"), "e3": ("r", 300, 350, "+"),
        "e4a": ("r", 400, 450, "+"), "e4b": ("r", 500, 550, "+"), "e5": ("r", 600, 650, "+"),
        "c0": ("r", 50, 90, "+")}


def test_an_untyped_root_row_with_alternatives_becomes_base():
    from sapphyre.consensus_merge import _label_unlabelled_bases
    rows = _rows_for(("1", 0.96, ["e1", "e2"], ""), ("1_1", 0.95, ["e1", "e4a"], "IMX"),
                     ("2", 0.9, ["e1"], ""),  # no alternatives
                     ("3", 0.9, ["e1"], "BASE"), ("3_1", 0.9, ["e2"], "N-terminal"),
                     ("4_1", 0.9, ["e2"], "IMX"))  # no root row: left for promotion
    assert _label_unlabelled_bases(rows) == [("g", "1")]
    assert [r["isoform_type"] for r in rows] == ["BASE", "IMX", "", "BASE", "N-terminal", "IMX"]


def test_exonfill_marks_a_parent_base_only_when_it_gains_an_alternative():
    from sapphyre.outlier.exonfill_place import _mark_new_base
    line = "g.aa.fa,1,2,0.9633,0,e1; e2,,,,"
    fam = [(line.split(","), ["e1", "e2"], line), (["g.aa.fa", "1_1", "", "", "", "", "", "IMX"], [], None)]
    _mark_new_base(fam, 0)
    assert fam[0][2] == "g.aa.fa,1,2,0.9633,0,e1; e2,,BASE,,"
    lone = [(line.split(","), ["e1", "e2"], line)]
    _mark_new_base(lone, 0)
    assert lone[0][2] == line
    alt_parent = [("g.aa.fa,1_1,2,0.9,0,e1,,,,".split(","), [], None), (["g.aa.fa", "1_1_1"] + [""] * 6, [], None)]
    _mark_new_base(alt_parent, 0)
    assert alt_parent[0][0][7] == ""


def test_a_base_under_the_floor_hands_base_to_its_best_passing_alternative():
    from sapphyre.consensus_merge import _promote_failed_bases
    rows = _rows_for(("3", 0.2, ["e2"], "BASE"),
                     ("3_1", 0.9, ["e1", "e2", "e3", "e4a", "e5"], "C-terminal"),
                     ("3_2", 0.8, ["e1", "e2", "e3", "e4b", "e5"], "C-terminal"),
                     ("3_3", 0.7, ["c0", "e2", "e3", "e4a", "e5"], "C-terminal"))
    out = _promote_failed_bases(rows, 0.5, _GFF)
    assert [r["isoform_type"] for r in rows] == ["", "BASE", "IMX", "N-terminal"]
    assert out == [("g", "3", "3_1", [("3_2", "IMX"), ("3_3", "N-terminal")])]


def test_a_base_over_the_floor_or_without_passing_alternatives_is_kept():
    from sapphyre.consensus_merge import _promote_failed_bases
    kept = _rows_for(("1", 0.6, ["e2"], "BASE"), ("1_1", 0.9, ["e1", "e2"], "N-terminal"))
    alone = _rows_for(("2", 0.2, ["e2"], "BASE"), ("2_1", 0.4, ["e1", "e2"], "N-terminal"))
    assert _promote_failed_bases(kept + alone, 0.5, _GFF) == []
    assert [r["isoform_type"] for r in kept + alone] == ["BASE", "N-terminal", "BASE", "N-terminal"]


def test_a_lone_passing_alternative_becomes_a_plain_row_and_ties_go_to_the_lowest_suffix():
    from sapphyre.consensus_merge import _promote_failed_bases
    lone = _rows_for(("4", 0.1, ["e2"], "BASE"), ("4_1", 0.9, ["e1", "e2"], "N-terminal"))
    assert _promote_failed_bases(lone, 0.5, _GFF) == [("g", "4", "4_1", [])]
    assert [r["isoform_type"] for r in lone] == ["", ""]
    tie = _rows_for(("5", 0.1, ["e2"], "BASE"), ("5_2", 0.8, ["e2", "e4b"], "C-terminal"),
                    ("5_10", 0.8, ["e2", "e4a"], "C-terminal"))
    assert _promote_failed_bases(tie, 0.5, _GFF)[0][2] == "5_2"


def test_rows_under_the_floor_are_kept_tagged_only_beside_a_passing_row():
    from sapphyre.consensus_merge import _keep_under_floor
    group = _rows_for(("3", 0.2, ["e2"], "BASE"), ("3_1", 0.9, ["e1", "e2"], "BASE"),
                      ("3_2", 0.3, ["e1", "e4b"], "C-terminal"))
    group[0]["pseudogenic"] = "stop:3"
    lone = _rows_for(("6", 0.2, ["e2"], ""))
    failing = _rows_for(("7", 0.2, ["e2"], "BASE"), ("7_1", 0.4, ["e1", "e2"], "N-terminal"))
    assert _keep_under_floor(group + lone + failing, 0.5) == {("g", "3"), ("g", "3_2")}
    assert [(r["isoform_type"], r.get("pseudogenic", "")) for r in group] == [("", "stop:3"), ("BASE", ""), ("", "low_coverage")]
    assert [(r["isoform_type"], r.get("pseudogenic", "")) for r in lone + failing] == [("", ""), ("BASE", ""), ("N-terminal", "")]


def test_retyping_follows_the_strand():
    from sapphyre.consensus_merge import _retype_against
    minus = {k: (r, s, e, "-") for k, (r, s, e, _) in _GFF.items()}
    # on the minus strand the highest coordinate is the 5' end
    assert _retype_against(["e2", "e3", "e5"], ["e2", "e3"], minus) == "N-terminal"
    assert _retype_against(["c0", "e2", "e3"], ["e2", "e3"], minus) == "C-terminal"
    assert _retype_against(["e2", "e3"], ["e2", "e3"], minus) is None


def test__retype_against_tie_is_order_free():
    # qcScoCret2 sdscam 25_4: its own FLANK and the base's FLANK end on the same base (- strand)
    import os, subprocess, sys
    code = ("from sapphyre.consensus_merge import _retype_against;"
            "g={'own':('s',45711852,45711917,'-'),'b0':('s',45711841,45711917,'-'),'b1':('s',45700000,45700100,'-')};"
            "print(_retype_against(['own','b1'],['b0','b1'],g))")
    got = {subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={**os.environ, "PYTHONHASHSEED": str(seed)}).stdout.strip() for seed in range(8)}
    assert got == {"IMX"}


def test__alt_label_tie_is_order_free():
    import os, subprocess, sys
    code = ("from sapphyre.outlier.exonfill_place import _alt_label;"
            "loc={'own':('s',45711852,45711917,'-'),'b0':('s',45711841,45711917,'-'),'b1':('s',45700000,45700100,'-')};"
            "print(_alt_label(['b0','b1'],['own'],{'own':('','alt')},loc))")
    got = {subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={**os.environ, "PYTHONHASHSEED": str(seed)}).stdout.strip() for seed in range(8)}
    assert got == {"IMX"}


def _merge_case(tmp_path, ambig, stale_nt_ref=False, bad_count=False):
    """One genome gene, two clusters; in clus_0 a gap-kmer move puts NODE_8 ahead of NODE_7."""
    import os
    from sapphyre.consensus_merge import ConsensusMerge
    from sapphyre.utils.parsers import parse_fasta
    cod = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA",
           "L": "CTT", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
           "W": "TGG", "Y": "TAT", "-": "---"}
    to_nt = lambda s: "".join(cod[c] for c in s)

    def mk(*spans):
        s = ["-"] * 24
        for at, txt in spans:
            s[at:at + len(txt)] = txt
        return "".join(s)

    ref = "ACDEFGPQRHIKLMNSTVWYACDE"
    tail = ref[15:]
    clus0 = [("NODE_5", mk((0, "ACDEFG"), (6, "PQR"), (15, tail))),
             ("NODE_6", mk((0, "WWWWWW" if ambig else "ACDEFG"), (15, tail))),
             ("NODE_7", mk((8, "R"), (15, tail[:6]))),
             ("NODE_8", mk((12, "PQR"), (15, tail)))]
    clus1 = [("NODE_20", ref), ("NODE_21", ref)]
    d = tmp_path / ("b" if ambig else "a")
    for sub in ("in/aa", "in/nt", "out/aa", "out/nt"):
        os.makedirs(d / sub)
    with open(d / "in/aa/g1.aa.fa", "w") as fa, open(d / "in/nt/g1.nt.fa", "w") as fn:
        fa.write(f">g1|ref1|taxA|ref_1.\n{ref}\n")
        if stale_nt_ref:
            fn.write(f">g1|ref1|taxA|ref_1.\n{to_nt(ref)}\n")
        count = "x" if bad_count else "1"
        for node, seq in clus0 + clus1:
            fa.write(f">g1|ref1|taxA|{node}|1|{count}\n{seq}\n")
            fn.write(f">g1|ref1|taxA|{node}|1|{count}\n{to_nt(seq)}\n")
    clusters = {"g1.aa.fa": [("0", 1.0, [n for n, _ in clus0], "", ""), ("1", 1.0, [n for n, _ in clus1], "", "")]}
    ConsensusMerge(str(d / "in/aa"), str(d / "in/nt"), str(d / "out/aa"), str(d / "out/nt"),
                   True, False, False, 0, 0.75, 0.5, {}, clusters).do_gene("g1.aa.fa", "g1.nt.fa")
    return [[h for h, _ in parse_fasta(str(d / f"out/{k}/g1.{k}.fa")) if not h.endswith(".")] for k in ("aa", "nt")]


def test_merge_skips_a_reference_row_in_an_old_nt_file(tmp_path, capsys):
    aa, nt = _merge_case(tmp_path, False, stale_nt_ref=True)
    assert aa == nt and len(aa) == 2
    assert "Malformed header" in capsys.readouterr().out


def test_merge_defaults_a_bad_count_to_one_in_aa_and_nt(tmp_path, capsys):
    aa, nt = _merge_case(tmp_path, False, bad_count=True)
    assert aa == nt and len(aa) == 2
    assert "Defaulting count to 1" in capsys.readouterr().out


def test_genome_merge_writes_the_same_headers_to_aa_and_nt_after_a_kmer_move(tmp_path):
    aa, nt = _merge_case(tmp_path, False)
    assert aa == nt and len(aa) == 2
    # clus_0 fails the AA ambiguity check: it goes from NT too
    aa, nt = _merge_case(tmp_path, True)
    assert aa == nt and [h.rsplit("|", 1)[1] for h in aa] == ["clus_1"]


def test_unclustered_fragments_keep_gff_order_under_any_hash_seed(tmp_path):
    import os, subprocess, sys
    taxa = tmp_path / "t"
    ex = taxa / "os" / "iteration1" / "outlier" / "exonfill"
    for sub in ("aa", "nt"):
        os.makedirs(ex / sub)
    os.makedirs(taxa / "os" / "iteration1" / "outlier" / "clusters" / "aa")
    os.makedirs(taxa / "os" / "iteration1" / "outlier" / "clusters" / "nt")
    os.makedirs(ex / "work")
    (ex / "work" / "exonfill.exonscores.tsv").write_text("")
    # one clustered record, then four unclustered fragments on one start
    (ex / "os_exonfill_coords.gff").write_text("##sequence-region s1 1 1000\ns1\tSapphyre\texon\t100\t200\t.\t+\t.\tID=k;Name=keep;Parent=g\n" + "".join(
        f"s1\tSapphyre\texon\t500\t600\t.\t+\t.\tID=f{i};Name=frag_{i};Parent=g\n" for i in (203, 200, 202, 201)))
    (taxa / "os" / "iteration1" / "outlier" / "clusters" / "cluster_clusters.csv").write_text(
        "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,pseudogenic,isoform_type\n"
        "g.aa.fa,0,1,1.0,0,keep,,BASE\n")
    # a genome run, rooted at <taxa>/os/iteration1
    code = ("import os, types; from sapphyre import consensus_merge as m\n"
            "m.is_genome_by_flag = lambda p: True; m.run_root = lambda t, o: os.path.join(t, o, 'iteration1')\n"
            "a = types.SimpleNamespace(gene_finding_mode='normal', orthoset='os', archive_checkpoints=False, processes=1,"
            " verbose=0, cluster_min_coverage=0.5, compress=False, consensus_threshold=0.5, debug=0, cluster_log_output=None)\n"
            f"m.do_folder({str(taxa)!r}, a)\n"
            f"print(' '.join(l.split('ID=')[1].split(';')[0] for l in open({str(taxa / 'os' / 'iteration1' / 'merge' / 'os_coords_iter1.gff')!r})"
            " if 'pseudogenic_exon' in l))")
    got = {subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={**os.environ, "PYTHONHASHSEED": str(seed)}).stdout.strip().splitlines()[-1] for seed in range(6)}
    assert got == {"fragment_frag_203 fragment_frag_200 fragment_frag_202 fragment_frag_201"}


def test_merge_opens_a_sealed_exonfill_for_the_pseudogene_checks_and_seals_it_again(tmp_path, monkeypatch):
    import os, types
    from sapphyre import consensus_merge as m
    from sapphyre.outlier import mxm_label, pseudogene_detect
    from sapphyre.utils.checkpoint import seal
    taxa = tmp_path / "t"
    ex = taxa / "os" / "iteration1" / "outlier" / "exonfill"
    for sub in ("aa", "nt"):
        os.makedirs(ex / sub)
        os.makedirs(taxa / "os" / "iteration1" / "outlier" / "clusters" / sub)
    (ex / "aa" / "g.aa.fa").write_text(">g|r|x|.\nMK\n")
    (ex / "os_exonfill_coords.gff").write_text("##sequence-region s1 1 1000\ns1\tSapphyre\texon\t1\t6\t.\t+\t.\tID=n1;Name=n1;Parent=g\n")
    (taxa / "os" / "iteration1" / "outlier" / "clusters" / "cluster_clusters.csv").write_text(
        "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,pseudogenic,isoform_type\n"
        "g.aa.fa,0,1,1.0,0,n1,,BASE\n")
    seal(str(ex), True)
    seen = []

    def run(**kw):
        seen.append(os.path.isdir(kw["aa_dir"]))
        return kw["rows"], kw["fieldnames"]

    monkeypatch.setattr(pseudogene_detect, "run", run)
    monkeypatch.setattr(mxm_label, "run", lambda **kw: (kw["rows"], kw["fieldnames"]))
    # a genome run, rooted at <taxa>/os/iteration1
    monkeypatch.setattr(m, "is_genome_by_flag", lambda p: True)
    monkeypatch.setattr(m, "run_root", lambda t, o: os.path.join(t, o, "iteration1"))
    args = types.SimpleNamespace(gene_finding_mode="normal", orthoset="os", archive_checkpoints=True, processes=1,
                                 verbose=0, cluster_min_coverage=0.5, compress=False, consensus_threshold=0.5, debug=0,
                                 cluster_log_output=None)
    assert m.do_folder(str(taxa), args)
    assert seen == [True]
    assert (ex / "aa.tar").exists() and not (ex / "aa").exists()


@pytest.mark.parametrize("packed", [False, True])
def test_exonfill_rows_tables_read_like_the_per_gene_files(tmp_path, packed):
    """format 2 (rows.tsv + exons.tsv): the same rows, residues and spans as the per-gene files above, and the
    gene's MSA widened from exonfill's own aa / nt by the W line"""
    from sapphyre.consensus_merge import RowsTable, _open_rows, _read_rows, _row_spans
    from sapphyre.outlier.exonfill_place import EXONS_HEADER, ROWS_HEADER, _widening_from
    from sapphyre.utils.checkpoint import pack_flat
    ef = tmp_path / "exonfill"
    rows, aa, nt = ef / "rows", ef / "aa", ef / "nt"
    for d in (rows, aa, nt):
        d.mkdir(parents=True)
    (aa / "g.aa.fa").write_text(">g|ref|r|.\nMKL\n>g|t|tax|r1|1|1\nMK-\n")
    (nt / "g.nt.fa").write_text(">g|ref|r|.\nATGAAACTG\n>g|t|tax|r1|1|1\nATGAAA---\n")
    (rows / "rows.tsv").write_text(ROWS_HEADER + "W\tg\t3\t-1:1,1:1\n" + "R\tg\t0_2\t-MK-L\t---ATGAAA---CTG\tMKL\tATGAAACTG\n")
    (rows / "exons.tsv").write_text(EXONS_HEADER + "g\t0_2\t1\tr1\t100\t106\t+\t1\t2\t0\t1\t0\n"
                                    "g\t0_2\t2\tr1\t200\t205\t+\t3\t3\t1\t0\t0\n")
    if packed:
        pack_flat(rows)
    table = _open_rows(str(rows))
    assert isinstance(table, RowsTable)
    got, residues = _read_rows(table, "g.aa.fa", "g.nt.fa")
    assert got == {"0_2": ("-MK-L", "---ATGAAA---CTG", "MKL", "ATGAAACTG")}
    assert residues == {("0_2", "r1"): (1, 3)}
    assert _row_spans(table) == {("g", "0_2", "r1"): (100, 205)}
    assert _read_rows(table, "h.aa.fa", "h.nt.fa") is None
    widen = _widening_from({-1: 1, 1: 1}, 3)[1]
    assert widen("MKL") == "-MK-L" and widen("ATGAAACTG", 3) == "---ATGAAA---CTG"
    assert table.widened("g.aa.fa.gz", "g.nt.fa.gz") == (
        [("g|ref|r|.", "-MK-L"), ("g|t|tax|r1|1|1", "-MK--")],
        [("g|ref|r|.", "---ATGAAA---CTG"), ("g|t|tax|r1|1|1", "---ATGAAA------")])

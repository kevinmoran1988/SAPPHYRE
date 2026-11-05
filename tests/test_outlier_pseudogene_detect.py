"""Auto-generated unit tests for sapphyre/outlier/pseudogene_detect.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

import pytest

from sapphyre.outlier.pseudogene_detect import _suffix_rank


def test__suffix_rank():
    assert (_suffix_rank("5")) == (0)
    assert (_suffix_rank("5_3")) == (3)
    assert (_suffix_rank("5_x")) == (1073741824)
    assert (_suffix_rank("clus")) == (0)


from sapphyre.outlier.pseudogene_detect import Findings


def test_findings_counts_only_disablements_with_no_room_for_an_intron():
    # (genomic, nt|ref_col, region, no_intron_fits)
    f = Findings(frameshifts=[(100, 1, 0, True), (900, 2, 1, False)],
                 stops=[(200, 40, 0, True), (950, 70, 1, False)],
                 noncanonical=1)
    assert f.strict == 3          # two tight disablements plus the bad splice site
    assert f.flags() == "fs:1;stop:1;noncanonical:1"
    assert f.flags(gap=True) == "fs:1;stop:1"   # the pair sitting in a gap an intron could fill


def test_findings_are_clean_when_nothing_is_disabled():
    f = Findings()
    assert f.strict == 0
    assert f.flags() == "" and f.flags(gap=True) == ""


def test_one_stop_or_frameshift_calls_but_one_bad_site_does_not():
    from sapphyre.outlier.pseudogene_detect import _splice_called
    assert _splice_called(Findings(stops=[(200, 40, 0, True)]))
    assert _splice_called(Findings(frameshifts=[(100, 1, 0, True)]))
    assert not _splice_called(Findings(stops=[(950, 70, 1, False)]))  # in a gap an intron fits
    assert not _splice_called(Findings(frameshifts=[(900, 2, 1, False)]))
    assert not _splice_called(Findings(noncanonical=1))
    assert _splice_called(Findings(noncanonical=2))


def test_tags_are_counted_by_kind():
    from sapphyre.outlier.pseudogene_detect import _tag_breakdown, _tag_kind
    assert _tag_kind("truncated") == "truncated"
    assert _tag_kind("stop:1") == "stop"
    assert _tag_kind("fs:2") == "fs"
    assert _tag_kind("fs:1;stop:1") == _tag_kind("stop:1;fragment") == "mixed"
    assert _tag_kind("noncanonical:2") == "noncanonical"
    assert _tag_kind("repeat_copy") == "repeat_copy"
    assert _tag_breakdown(["truncated", "stop:1", "stop:2", "fs:1", "fs:1;stop:1"]) == (
        5, "0 repeat_copy, 1 truncated, 2 stop, 1 fs, 1 mixed")
    assert _tag_breakdown(["fragment", "noncanonical:2", "repeat_copy"]) == (
        3, "1 repeat_copy, 0 truncated, 0 stop, 0 fs, 0 mixed, 1 noncanonical, 1 fragment")


from sapphyre.outlier.pseudogene_detect import PseudoResult, detect_truncated_copies, _exonfill_own_stops


def _row(idx, kind, cols, cov):
    return PseudoResult(cluster_id=f"g_{idx}", family="g", cluster_idx=idx, current_label="",
                        isoform_type=kind, scaffold="s", gff_start=0, gff_end=0, csv_coverage=cov,
                        covered_cols=frozenset(cols), ref_columns=frozenset(range(100)), nodes_in_cluster="")


def test_shorter_c_terminal_end_at_its_own_stop_is_not_truncated():
    base = _row("0", "BASE", range(100), 1.0)
    alt = _row("0_1", "C-terminal", range(80), 0.8)   # ends 20 columns early
    assert detect_truncated_copies([base, alt]) == {"g_0_1"}
    assert detect_truncated_copies([base, alt], frozenset({("g", "0_1")})) == set()
    # its unplaced last residues in a trailing column past the references do not move its end
    tail = _row("0_1", "C-terminal", list(range(80)) + [150], 0.8)
    assert detect_truncated_copies([base, tail], frozenset({("g", "0_1")})) == set()


def test_missing_stretch_before_its_own_end_still_truncates():
    base = _row("0", "BASE", range(100), 1.0)
    alt = _row("0_1", "C-terminal", list(range(30)) + list(range(50, 80)), 0.6)
    assert detect_truncated_copies([base, alt], frozenset({("g", "0_1")})) == {"g_0_1"}
    imx = _row("0_2", "IMX", range(80), 0.8)   # only C-terminal ends are exempt
    assert detect_truncated_copies([base, imx], frozenset({("g", "0_2")})) == {"g_0_2"}


def test_own_stops_read_from_the_last_exon_of_each_chain(tmp_path):
    exon = "s\texonfill\texon\t{0}\t{1}\t.\t+\t.\tID=x;Parent={2};nodes=1-2{3}\n"
    (tmp_path / "exonfill.gff3").write_text("##gff-version 3\n"
        + exon.format(1, 9, "g#0", "") + exon.format(20, 29, "g#0", ";acceptor=AG;stop=1")
        + exon.format(1, 9, "g#0_1", ";stop=1") + exon.format(20, 29, "g#0_1", ";acceptor=AG")
        + exon.format(40, 49, "g#0~m1", ";stop=1") + exon.format(60, 69, "g#r12", ";stop=1")
        + exon.format(80, 89, "g#3@1", ";stop=1"))
    (tmp_path / "exonfill.alt_rows.tsv").write_text("g#0~m1\t0_2\n")
    assert _exonfill_own_stops(str(tmp_path)) == {("g", "0"), ("g", "0_2")}


def test_a_split_row_reads_junctions_in_pre_join_numbering(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_findings
    # chain g#0 before the join: E0, E1a, E1b, E2, E3; exonfill joins E1a+E1b into E1, so exonscores has 4 exons
    spans = [(100, 200), (300, 400), (600, 700), (900, 1000)]
    (tmp_path / "exonfill.exonscores.tsv").write_text("".join(
        f"g#0\t{i + 1}\ts\t+\t{a}\t{b}" + "\t0" * 8 + "\t\n" for i, (a, b) in enumerate(spans)))
    (tmp_path / "exonfill.joins.tsv").write_text("g#0\t1\t300-350:input;353-400:input\n")
    (tmp_path / "exonfill.junctions.tsv").write_text("".join(
        f"g#0\ts\t+\t{i}\t{i + 1}\tok\t{gap}\t0\tAG\tGT\t0\tx{i}\n" for i, gap in ((0, 99), (1, 2), (2, 199), (3, 199))))
    # frameshifts on E1b|E2 (x2) and E2|E3 (x3)
    (tmp_path / "exonfill.disablements.tsv").write_text("g#0\ts\t+\tx2\tfs\t500\t1\t1\ng#0\ts\t+\tx3\tfs\t800\t1\t1\n")
    gff = {"E0": ("s", 100, 200), "E1": ("s", 300, 400), "E2": ("s", 600, 700), "E3": ("s", 900, 1000)}
    row = PseudoResult(cluster_id="g_0_1", family="g", cluster_idx="0_1", current_label="", isoform_type="IMX",
                       scaffold="s", gff_start=100, gff_end=1000, csv_coverage=1.0, covered_cols=frozenset(),
                       ref_columns=frozenset(), nodes_in_cluster="E0; E2; E3")
    got = _exonfill_findings([row], str(tmp_path), gff)[("g", "0_1")]
    # the row has no E1, so only the E2|E3 frameshift is its own
    assert [p for p, *_ in got.frameshifts] == [800]


def _frameshift_in_a_hit(tmp_path, strand):
    """A loose frameshift at 230 inside a raw hit, in the 58 nt gap between two exons."""
    work = tmp_path / "it" / "outlier" / "exonfill"
    work.mkdir(parents=True)
    (tmp_path / "coords").mkdir()
    (tmp_path / "coords" / "o_coords.gff").write_text(f"s\tSapphyre\texon\t100\t400\t.\t{strand}\t.\tName=n;Parent=g\n")
    (work / "exonfill.exonscores.tsv").write_text("".join(
        f"g#0\t{i + 1}\ts\t{strand}\t{a}\t{b}" + "\t0" * 8 + "\t\n" for i, (a, b) in enumerate(((100, 200), (259, 400)))))
    (work / "exonfill.junctions.tsv").write_text(f"g#0\ts\t{strand}\t0\t1\tok\t58\t0\t--\t--\t-1\tx0\n")
    (work / "exonfill.disablements.tsv").write_text(f"g#0\ts\t{strand}\tx0\tfs\t230\t1\t0\n")
    row = PseudoResult(cluster_id="g_0", family="g", cluster_idx="0", current_label="", isoform_type="BASE", scaffold="s",
                       gff_start=100, gff_end=400, csv_coverage=1.0, covered_cols=frozenset(), ref_columns=frozenset(),
                       nodes_in_cluster="E0; E1")
    return row, str(work)


class _Gap:
    def __init__(self, seq):
        self.seq = seq

    def fetch(self, contig, a, b):
        assert (a, b) == (201, 258)
        return self.seq


@pytest.mark.parametrize("strand,gap,tight", [("+", "GT" + "A" * 54 + "AG", False), ("-", "CT" + "A" * 54 + "AC", False),
                                              ("+", "GC" + "A" * 54 + "AG", False), ("-", "CT" + "A" * 54 + "GC", False),
                                              ("+", "A" * 58, True), ("-", "GT" + "A" * 54 + "AG", True)])
def test_a_frameshift_in_a_hit_is_not_counted_where_an_intron_fits(tmp_path, strand, gap, tight):
    from sapphyre.outlier.pseudogene_detect import _exonfill_findings
    row, work = _frameshift_in_a_hit(tmp_path, strand)
    gff = {"E0": ("s", 100, 200), "E1": ("s", 259, 400)}
    got = _exonfill_findings([row], work, gff, _Gap(gap))[("g", "0")]
    assert [t for *_, t in got.frameshifts] == [tight]


def test_a_frameshift_in_a_hit_counts_without_the_genome(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_findings
    row, work = _frameshift_in_a_hit(tmp_path, "+")
    gff = {"E0": ("s", 100, 200), "E1": ("s", 259, 400)}
    assert [t for *_, t in _exonfill_findings([row], work, gff)[("g", "0")].frameshifts] == [True]


def test_run_says_when_the_msa_folder_is_missing(tmp_path, monkeypatch):
    from sapphyre.outlier import pseudogene_detect
    errs = []
    monkeypatch.setattr(pseudogene_detect, "logerr", errs.append)
    (tmp_path / "work").mkdir()
    (tmp_path / "work" / "exonfill.exonscores.tsv").write_text("")
    (tmp_path / "x.gff").write_text("##gff-version 3\ns\tSapphyre\texon\t1\t30\t.\t+\t.\tID=n1;Name=n1;Parent=g\n")
    (tmp_path / "x.csv").write_text("gene,cluster_index,nodes_in_cluster\ng.aa.fa,0,n1\n")
    rows = [{"gene": "g.aa.fa", "cluster_index": "0", "nodes_in_cluster": "n1", "cluster_coverage": "1.0",
             "pseudogenic": "", "isoform_type": "BASE"}]
    pseudogene_detect.run(gff_path=str(tmp_path / "x.gff"), csv_path=str(tmp_path / "x.csv"),
                          aa_dir=str(tmp_path / "aa"), verbose=0, rows=rows, fieldnames=list(rows[0]))
    assert any("no MSA folder" in e for e in errs)


def _refined(tmp_path, chain, exons):
    """refined.tsv rows for one chain: exons = [(start, end, phase in)], chain spans = refined spans."""
    with open(tmp_path / "exonfill.refined.tsv", "a") as fp:
        for j, (a, b, p) in enumerate(exons):
            fp.write(f"{chain}\ts\t+\t{j}\t{a}\t{b}\t{a}\t{b}\tAG\tGT\t{p}\t0\tboth\tinput\n")


def _result(idx):
    return PseudoResult(cluster_id=f"g_{idx}", family="g", cluster_idx=idx, current_label="", isoform_type="BASE",
                        scaffold="s", gff_start=100, gff_end=700, csv_coverage=1.0, covered_cols=frozenset(),
                        ref_columns=frozenset(), nodes_in_cluster="E0; E1; E2")


@pytest.mark.parametrize("last_phase,jumps", [(0, {}), (2, {("g", "0"): 1})])
def test_a_phase_that_the_exon_before_does_not_leave_is_a_jump(tmp_path, last_phase, jumps):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    # 100 nt from phase 0 leaves phase 1; 101 nt from phase 1 leaves phase 0
    _refined(tmp_path, "g#0", [(100, 199, 0), (300, 400, 1), (600, 700, last_phase)])
    assert _exonfill_phase_jumps([_result("0")], str(tmp_path)) == jumps


def test_a_jump_where_a_frameshift_is_recorded_is_not_counted(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    _refined(tmp_path, "g#0", [(100, 199, 0), (300, 400, 1), (600, 700, 2)])
    (tmp_path / "exonfill.junctions.tsv").write_text("g#0\ts\t+\t0\t1\tok\t100\t0\tAG\tGT\t1\tx0\n"
                                                     "g#0\ts\t+\t1\t2\tok\t199\t0\tAG\tGT\t2\tx1\n")
    (tmp_path / "exonfill.disablements.tsv").write_text("g#0\ts\t+\tx1\tfs\t450\t1\t0\n")
    assert _exonfill_phase_jumps([_result("0")], str(tmp_path)) == {}


def test_an_alternative_chain_flags_its_own_row(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    _refined(tmp_path, "g#0", [(100, 199, 0), (300, 400, 1), (600, 700, 0)])
    _refined(tmp_path, "g#0~m1", [(100, 199, 0), (500, 560, 2), (600, 700, 0)])
    (tmp_path / "exonfill.alt_rows.tsv").write_text("g#0~m1\t0_2\n")
    assert _exonfill_phase_jumps([_result("0"), _result("0_2")], str(tmp_path)) == {("g", "0_2"): 1}


def test_run_writes_a_phase_jump_to_splice_flags(tmp_path):
    from sapphyre.outlier import pseudogene_detect
    (tmp_path / "work").mkdir()
    (tmp_path / "work" / "exonfill.exonscores.tsv").write_text("")
    _refined(tmp_path / "work", "g#0", [(1, 30, 0), (101, 130, 2)])
    (tmp_path / "x.gff").write_text("##gff-version 3\ns\tSapphyre\texon\t1\t30\t.\t+\t.\tID=n1;Name=n1;Parent=g\n")
    rows = [{"gene": "g.aa.fa", "cluster_index": "0", "nodes_in_cluster": "n1", "cluster_coverage": "1.0",
             "pseudogenic": "", "isoform_type": "BASE"}]
    pseudogene_detect.run(gff_path=str(tmp_path / "x.gff"), csv_path=str(tmp_path / "x.csv"),
                          aa_dir=str(tmp_path / "aa"), verbose=0, rows=rows, fieldnames=list(rows[0]))
    assert rows[0]["splice_flags"] == "phase_jump:1" and rows[0]["pseudogenic"] == ""


def test_gff_offsets_read_each_frame_convention(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _gff_offsets
    gff = tmp_path / "c.gff"
    gff.write_text("##gff-version 3\n##sequence-region s 1 1000\n"
                   # search hit, + strand: whole-scaffold frame 2, first codon at 101
                   "s\tSapphyre\texon\t100\t200\t1.0\t+\t.\tName=a;Parent=g;Note=2;LargsetNlen=1;\n"
                   # search hit, - strand: frame -3 counted from the scaffold end, first codon at 200
                   "s\tSapphyre\texon\t100\t200\t1.0\t-\t.\tName=b;Parent=h;Note=-3;LargsetNlen=1;\n"
                   # recovered exon: frame counted from its own 5' end
                   "s\tExonFinder\texon\t300\t360\t.\t-\t.\tID=GAP_g_0;Name=GAP_g_0;Parent=g;Note=gap_recovered,frame=-2,aa_len=20\n"
                   # - strand hit on a scaffold with no length: left out
                   "t\tSapphyre\texon\t100\t200\t1.0\t-\t.\tName=c;Parent=g;Note=-1;\n")
    assert _gff_offsets(str(gff)) == {("g", "s", 100, 200): 1, ("h", "s", 100, 200): 0, ("g", "s", 300, 360): 1}


@pytest.mark.parametrize("with_gff,jumps", [(False, {}), (True, {("g", "0"): 1})])
def test_an_exon_without_a_refined_phase_takes_its_gff_frame(tmp_path, with_gff, jumps):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    # exon 0 has no refined phase; frame 1 puts its first codon at 100 (offset 0), so 100 nt leave offset 2 (phase 1)
    _refined(tmp_path, "g#0", [(100, 199, -1), (300, 400, 0)])
    gff = tmp_path / "c.gff"
    gff.write_text("s\tSapphyre\texon\t100\t199\t1.0\t+\t.\tName=a;Parent=g;Note=1;\n")
    got = _exonfill_phase_jumps([_result("0")], str(tmp_path), str(gff) if with_gff else None)
    assert got == jumps


def test_a_gff_frame_that_fits_is_not_a_jump(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    _refined(tmp_path, "g#0", [(100, 199, -1), (300, 400, 1)])
    gff = tmp_path / "c.gff"
    gff.write_text("s\tSapphyre\texon\t100\t199\t1.0\t+\t.\tName=a;Parent=g;Note=1;\n")
    assert _exonfill_phase_jumps([_result("0")], str(tmp_path), str(gff)) == {}


def test_phase_jumps_read_alike_from_a_sealed_work_folder(tmp_path):
    from sapphyre.outlier.pseudogene_detect import _exonfill_phase_jumps
    from sapphyre.utils.checkpoint import pack_flat
    _refined(tmp_path, "g#0", [(100, 199, 0), (300, 400, 1), (600, 700, 2)])
    _refined(tmp_path, "g#0~m1", [(100, 199, 0), (500, 560, 2), (600, 700, 0)])
    (tmp_path / "exonfill.alt_rows.tsv").write_text("g#0~m1\t0_2\n")
    (tmp_path / "exonfill.junctions.tsv").write_text("g#0\ts\t+\t0\t1\tok\t100\t0\tAG\tGT\t1\tx0\n"
                                                     "g#0\ts\t+\t1\t2\tok\t199\t0\tAG\tGT\t2\tx1\n")
    (tmp_path / "exonfill.disablements.tsv").write_text("g#0\ts\t+\tx1\tfs\t450\t1\t0\n")
    results = [_result("0"), _result("0_2")]
    loose = _exonfill_phase_jumps(results, str(tmp_path))
    pack_flat(tmp_path)
    assert [p.name for p in tmp_path.iterdir()] == [".checkpoint.tar"]
    assert _exonfill_phase_jumps(results, str(tmp_path)) == loose == {("g", "0_2"): 1}


def test_run_reads_a_sealed_work_folder(tmp_path):
    from sapphyre.outlier import pseudogene_detect
    from sapphyre.utils.checkpoint import pack_flat
    (tmp_path / "work").mkdir()
    (tmp_path / "work" / "exonfill.exonscores.tsv").write_text("")
    _refined(tmp_path / "work", "g#0", [(1, 30, 0), (101, 130, 2)])
    pack_flat(tmp_path / "work")
    (tmp_path / "x.gff").write_text("##gff-version 3\ns\tSapphyre\texon\t1\t30\t.\t+\t.\tID=n1;Name=n1;Parent=g\n")
    rows = [{"gene": "g.aa.fa", "cluster_index": "0", "nodes_in_cluster": "n1", "cluster_coverage": "1.0",
             "pseudogenic": "", "isoform_type": "BASE"}]
    pseudogene_detect.run(gff_path=str(tmp_path / "x.gff"), csv_path=str(tmp_path / "x.csv"),
                          aa_dir=str(tmp_path / "aa"), verbose=0, rows=rows, fieldnames=list(rows[0]))
    assert rows[0]["splice_flags"] == "phase_jump:1" and rows[0]["pseudogenic"] == ""

"""Auto-generated unit tests for sapphyre/outlier/pseudogene_detect.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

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

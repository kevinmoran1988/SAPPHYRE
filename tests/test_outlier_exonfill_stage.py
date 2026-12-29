"""Shared acceptor pass in exonfill_stage."""
from sapphyre.outlier import exonfill_stage
from sapphyre.outlier.exonfill_stage import _share_acceptors, _tagged_chains


def _refined(row, start, end="140979007", input_start="140978946"):
    return [f"Alpha#24{row}", "NC_1", "+", "1", input_start, "140979005", start, end, "AG", "GT", "0", "0", "both", "input"]


def _scores(row, aa, nodes):
    return [f"Alpha#24{row}", "2", "NC_1", "+", "140978946", "140979005", "796", "815", "input", "0", str(aa), "NaN", "NaN", nodes]


def _write(tmp_path, refined, scores):
    (tmp_path / "exonfill.refined.tsv").write_text("".join("\t".join(f) + "\n" for f in refined))
    (tmp_path / "exonfill.exonscores.tsv").write_text("".join("\t".join(f) + "\n" for f in scores))


def _read(tmp_path, name):
    return [l.rstrip("\n").split("\t") for l in open(tmp_path / name)]


def test_rows_take_the_commonest_in_frame_acceptor(tmp_path):
    short = ",".join(str(n) for n in range(797, 816))
    long = "789,790,791,792,793,794,795,796," + short
    _write(tmp_path, [_refined("", "140978925"), _refined("_1", "140978949"), _refined("_2", "140978949")],
           [_scores("", 27, long), _scores("_1", 19, short), _scores("_2", 19, short)])
    assert _share_acceptors(str(tmp_path)) == (1, 1)
    assert [f[6] for f in _read(tmp_path, "exonfill.refined.tsv")] == ["140978949"] * 3
    first = _read(tmp_path, "exonfill.exonscores.tsv")[0]
    assert (first[10], first[13]) == ("19", short)


def test_an_out_of_frame_acceptor_is_left_alone(tmp_path):
    nodes = ",".join(str(n) for n in range(797, 816))
    _write(tmp_path, [_refined("", "140978925"), _refined("_1", "140978949"), _refined("_2", "140978950")],
           [_scores("", 19, nodes), _scores("_1", 19, nodes), _scores("_2", 19, nodes)])
    assert _share_acceptors(str(tmp_path)) == (0, 0)
    assert [f[6] for f in _read(tmp_path, "exonfill.refined.tsv")] == ["140978925", "140978949", "140978950"]


def test_rows_with_different_ends_stay_apart(tmp_path):
    nodes = ",".join(str(n) for n in range(797, 816))
    _write(tmp_path, [_refined("", "140978925"), _refined("_1", "140978949", "140979010")],
           [_scores("", 19, nodes), _scores("_1", 19, nodes)])
    assert _share_acceptors(str(tmp_path)) == (0, 0)


def test_a_tagged_row_gets_no_vote_but_still_moves(tmp_path):
    nodes = ",".join(str(n) for n in range(797, 816))
    _write(tmp_path, [_refined("", "140978925"), _refined("_1", "140978949"), _refined("_2", "140978949")],
           [_scores("", 19, nodes), _scores("_1", 19, nodes), _scores("_2", 19, nodes)])
    assert _share_acceptors(str(tmp_path), {"Alpha#24_1", "Alpha#24_2"}) == (1, 2)
    assert [f[6] for f in _read(tmp_path, "exonfill.refined.tsv")] == ["140978925"] * 3


def test_a_group_of_tagged_rows_still_votes(tmp_path):
    nodes = ",".join(str(n) for n in range(797, 816))
    _write(tmp_path, [_refined("", "140978925"), _refined("_1", "140978949"), _refined("_2", "140978949")],
           [_scores("", 19, nodes), _scores("_1", 19, nodes), _scores("_2", 19, nodes)])
    assert _share_acceptors(str(tmp_path), {"Alpha#24", "Alpha#24_1", "Alpha#24_2"}) == (1, 1)
    assert [f[6] for f in _read(tmp_path, "exonfill.refined.tsv")] == ["140978949"] * 3


def _chain_files(tmp_path, rows):
    """rows: (cluster index, isoform type, coverage, first node, last node)."""
    chains, scores, csv_rows = [], [], ["gene,cluster_index,isoform_type,pass2_group,cluster_coverage\n"]
    for ck, kind, coverage, a, b in rows:
        chains += [f"G\tAlpha#{ck}\tAlpha\tNC_1\t+\t1\t100\n", f"E\tAlpha#{ck}\t101\t130\t1\t10\tinput\n"]
        nodes = ",".join(str(n) for n in range(a, b + 1))
        scores.append("\t".join([f"Alpha#{ck}", "1", "NC_1", "+", "101", "130", "1", "10", "input", "0", "10", "NaN", "NaN", nodes]) + "\n")
        csv_rows.append(f"Alpha.aa.fa,{ck},{kind},,{coverage}\n")
    (tmp_path / "exonfill.chains.tsv").write_text("".join(chains))
    (tmp_path / "exonfill.exonscores.tsv").write_text("".join(scores))
    (tmp_path / "resolve_clusters.csv").write_text("".join(csv_rows))


def test_tagged_chains_lists_repeat_copies_and_truncated_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(exonfill_stage, "detect_repeat_copies", lambda rows, seq_of, threads: {"Alpha#24_3"})
    _chain_files(tmp_path, [("24", "BASE", 0.9, 1, 40), ("24_1", "IMX", 0.8, 1, 30), ("24_2", "IMX", 0.8, 1, 31), ("24_3", "IMX", 0.8, 1, 40)])
    assert _tagged_chains(str(tmp_path), {"NC_1": "A" * 200}, str(tmp_path), 1) == {"Alpha#24_1", "Alpha#24_3"}


def test_a_row_ending_at_its_own_stop_is_measured_to_its_end(tmp_path, monkeypatch):
    monkeypatch.setattr(exonfill_stage, "detect_repeat_copies", lambda rows, seq_of, threads: set())
    _chain_files(tmp_path, [("24", "BASE", 0.9, 1, 40), ("24_1", "C-terminal", 0.8, 1, 20)])
    (tmp_path / "exonfill.gff3").write_text("NC_1\tx\texon\t101\t130\t.\t+\t.\tParent=Alpha#24_1;stop=1\n")
    assert _tagged_chains(str(tmp_path), {"NC_1": "A" * 200}, str(tmp_path), 1) == set()


def test_references_are_handed_over_without_gaps(tmp_path):
    dest = tmp_path / "refs"
    exonfill_stage._write_refs([("g1", ["--MKL-V*", "..KLVW", "mst-"]), ("g2", ["-KLV"])], str(dest))
    assert dest.read_text() == "g1\tMKLV\ng1\tKLVW\ng1\tMST\ng2\tKLV\n"


def test_an_n_terminal_row_with_nested_exons_is_flagged_nested(tmp_path):
    resolve, aa = tmp_path / "resolve", tmp_path / "aa"
    resolve.mkdir(); aa.mkdir()
    (resolve / "g_coords.gff").write_text("".join(
        f"s\t.\texon\t{a}\t{b}\t.\t+\t.\tName={n}\n" for n, a, b in (("a", 100, 150), ("b", 300, 350), ("c", 600, 650))))
    (resolve / "resolve_clusters.csv").write_text(
        "gene,cluster_index,nodes_in_cluster,isoform_type,nested_imx\n"
        "g.aa.fa,1,a; c,,\ng.aa.fa,1_1,b; c,N-terminal,b\ng.aa.fa,1_2,b; c,N-terminal,\n")
    (aa / "g.aa.fa").write_text(">ref|x|y.\n" + "M" * 30 + "\n>g|1|x|a\n" + "M" * 10 + "-" * 20 + "\n"
                                ">g|1|x|b\n" + "-" * 10 + "M" * 10 + "-" * 10 + "\n>g|1|x|c\n" + "-" * 20 + "M" * 10 + "\n")
    out = tmp_path / "chains.tsv"
    exonfill_stage._write_chains(str(resolve), str(aa), {"g": list(range(30))}, str(out))
    flags = {f[1]: (f[7] if len(f) > 7 else "") for f in (l.split("\t") for l in out.read_text().splitlines()) if f[0] == "G"}
    assert flags == {"g#1": "", "g#1_1": "nested", "g#1_2": "flank_only"}
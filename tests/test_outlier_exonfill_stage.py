"""Shared acceptor pass in exonfill_stage."""
from sapphyre.outlier.exonfill_stage import _share_acceptors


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

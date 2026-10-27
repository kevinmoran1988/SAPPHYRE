"""Unit tests for sapphyre/auto.py; see tests/README.md."""

from argparse import Namespace

from sapphyre.auto import apply_stage_overrides


def test_apply_stage_overrides():
    flags = Namespace(min_seq_length=45, min_orf=15)
    assert (apply_stage_overrides("prepare", flags, {"min_seq_length": 90, "overwrite": False})) == ({"min_seq_length": 45, "overwrite": False})
    assert (apply_stage_overrides("diamond", flags, {"sensitivity": "more"})) == ({"sensitivity": "more", "min_orf": 15})
    assert (apply_stage_overrides("merge", flags, {"majority": 0.75})) == ({"majority": 0.75})
    unset = Namespace(min_seq_length=None, min_orf=None)
    assert (apply_stage_overrides("prepare", unset, {"min_seq_length": 60})) == ({"min_seq_length": 60})
    assert (apply_stage_overrides("diamond", unset, {"min_orf": None, "sensitivity": "more"})) == ({"min_orf": 30, "sensitivity": "more"})
    assert (apply_stage_overrides("prepare", unset, {})) == ({"min_seq_length": 90})


def _prepared(root, *names):
    for name in names:
        (root / name / "sequences").mkdir(parents=True)


def test_prepared_taxa_found_where_prepare_wrote_them(tmp_path, monkeypatch):
    from sapphyre.auto import _prepared_taxa

    monkeypatch.chdir(tmp_path)
    _prepared(tmp_path / "datasets" / "DS", "a.fa", "b.fa")
    want = ["datasets/DS/a.fa", "datasets/DS/b.fa"]
    # a run that prepares: any spelling of INPUT finds datasets/<last component>
    for inp in (str(tmp_path / "input" / "DS"), "DS", "../input/DS", "x/input/DS", "input/DS"):
        assert sorted(_prepared_taxa(inp, "datasets", "datasets")) == want
    # a run that starts after prepare: the in-folder form, or the prepared folder itself
    for inp in ("datasets/DS", "input/DS"):
        assert sorted(_prepared_taxa(inp, "datasets")) == want
    assert sorted(_prepared_taxa(str(tmp_path / "datasets" / "DS"), "datasets")) == [
        str(tmp_path / p) for p in want]


def test_prepared_taxa_never_guess_another_dataset(tmp_path, monkeypatch):
    from sapphyre.auto import _prepared_taxa

    monkeypatch.chdir(tmp_path)
    _prepared(tmp_path / "datasets" / "DS", "a.fa")
    (tmp_path / "datasets" / "sub" / "DS").mkdir(parents=True)
    (tmp_path / "raw" / "Other").mkdir(parents=True)
    (tmp_path / "raw" / "Other" / "x.fa").write_text(">x\nACGT\n")
    assert _prepared_taxa("datasets/sub/DS", "datasets") == []
    # raw input files are not prepared taxa
    assert _prepared_taxa("raw/Other", "datasets") == []

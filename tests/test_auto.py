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

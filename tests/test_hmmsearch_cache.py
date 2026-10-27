"""Tests for the hmmsearch mode stamp (sapphyre/hmmsearch/__init__.py) and run_bath's stale-table removal."""

from types import SimpleNamespace

import pytest

from sapphyre import hmmsearch
from sapphyre.hmmsearch import global_windows, windows
from sapphyre.utils import checkpoint, common, hmmsearch_utils


@pytest.fixture
def searched(monkeypatch, tmp_path):
    """Run hmmsearch.main on tmp_path as the run root; returns the overwrite flag each search saw."""
    seen = []
    for mod in (windows, global_windows):
        monkeypatch.setattr(mod, "main", lambda a: seen.append(a.overwrite) or True)
    monkeypatch.setattr(common, "run_root", lambda *_a: str(tmp_path))
    monkeypatch.setattr(checkpoint, "seal_flat_folders", lambda *_a: None)

    def run(gfm="normal", overwrite=False):
        hmmsearch.main(SimpleNamespace(mode="normal", gene_finding_mode=gfm, map_full_seq=False,
                                       overwrite=overwrite, INPUT="t", orthoset="os"))
        return seen[-1], (tmp_path / hmmsearch.MODE_STAMP).read_text()
    return run


def test_unstamped_cache_is_stamped_and_kept(searched):
    assert searched() == (False, "normal")


def test_matching_stamp_keeps_the_cache(searched):
    searched()
    assert searched() == (False, "normal")


def test_conflicting_stamp_searches_again(searched):
    searched()
    assert searched(gfm="multi") == (True, "global_windows")
    assert searched(gfm="multi") == (False, "global_windows")


def test_run_bath_removes_a_rejected_gz_before_searching(monkeypatch, tmp_path):
    tbl = tmp_path / "G.bathtbl"
    (tmp_path / "G.bathtbl.gz").write_bytes(b"stale")
    calls = []

    def run_tool(cmd, *_a, **_kw):
        calls.append((cmd[0], (tmp_path / "G.bathtbl.gz").exists()))
        if cmd[0] == "bathsearch":
            tbl.write_text("")
    monkeypatch.setattr(hmmsearch_utils, "run_tool", run_tool)
    hmmsearch_utils.run_bath("G", "aln", "nt", str(tbl), 1, 0, str(tmp_path), str(tmp_path))
    assert calls == [("bathbuild", False), ("bathsearch", False)]

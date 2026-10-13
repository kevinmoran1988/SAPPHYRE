"""consensus_merge.main: success, partial failure or failure across taxa."""

from sapphyre import consensus_merge
from sapphyre.utils.common import PARTIAL


def _run(monkeypatch, tmp_path, results):
    folders = []
    for i, ok in enumerate(results):
        folder = tmp_path / f"t{i}"
        folder.mkdir()
        folders.append(str(folder))
    outcome = dict(zip(folders, results))
    monkeypatch.setattr(consensus_merge, "set_taxa_log", lambda folder, args: None)
    monkeypatch.setattr(consensus_merge, "log_step", lambda *a, **k: None)
    monkeypatch.setattr(consensus_merge, "do_folder", lambda folder, args: outcome[folder])

    class Args:
        INPUT = folders

    return consensus_merge.main(Args())


def test_all_merged(monkeypatch, tmp_path):
    assert _run(monkeypatch, tmp_path, [True, True]) is True


def test_some_skipped(monkeypatch, tmp_path):
    assert _run(monkeypatch, tmp_path, [True, False]) is PARTIAL


def test_all_skipped(monkeypatch, tmp_path):
    assert _run(monkeypatch, tmp_path, [False, False]) is False

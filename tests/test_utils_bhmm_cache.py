"""Unit tests for sapphyre/utils/bhmm_cache.py."""

from sapphyre.utils.bhmm_cache import cache_dir, clear, entry_paths, lookup


def test_clear_drops_cached_entries(tmp_path):
    folder = cache_dir(str(tmp_path))
    template, model = entry_paths(folder, "Gamma", 1)
    (tmp_path / "bhmm").mkdir()
    open(template, "w").close()
    open(model, "w").close()
    assert lookup(folder, "Gamma", 1) == (template, model)
    clear(folder)
    assert lookup(folder, "Gamma", 1) is None


def test_clear_missing_folder(tmp_path):
    clear(cache_dir(str(tmp_path)))

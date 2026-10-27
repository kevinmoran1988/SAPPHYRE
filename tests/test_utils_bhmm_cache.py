"""Unit tests for sapphyre/utils/bhmm_cache.py."""

from sapphyre.utils.bhmm_cache import cache_dir, clear, clear_search_caches, entry_paths, lookup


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


def test_clear_search_caches_drops_models_and_search_tables_only(tmp_path):
    for folder, name in (("bhmm", ".checkpoint.tar"), ("hmmsearch", "Gamma.bathtbl.gz"), ("top", "Gamma.aln.fa")):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / name).write_text("x")
    clear_search_caches(str(tmp_path))
    assert not (tmp_path / "bhmm").exists() and not (tmp_path / "hmmsearch").exists()
    assert (tmp_path / "top" / "Gamma.aln.fa").exists()

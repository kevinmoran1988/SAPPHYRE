"""Reads-mode hmmsearch tests for sapphyre/hmmsearch/reads.py, and the -mfs guard in sapphyre/hmmsearch."""

from types import SimpleNamespace


def test_mfs_is_refused_where_hits_come_from_scaffold_records():
    from sapphyre.hmmsearch import main
    for mode, gfm in (("exhaustive", "normal"), ("global_windows", "normal"), ("normal", "multi")):
        assert main(SimpleNamespace(mode=mode, gene_finding_mode=gfm, map_full_seq=True)) is False

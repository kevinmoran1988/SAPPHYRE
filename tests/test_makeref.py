"""Auto-generated unit tests for sapphyre/makeref.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
import math

from sapphyre.makeref import _is_fasta_file
from sapphyre.makeref import calculate_splice
from sapphyre.makeref import cull, AlignedRecord
from sapphyre.makeref import internal_cull
from sapphyre.makeref import delete_empty_columns
from sapphyre.makeref import severe_violation
from sapphyre.makeref import _species_key
from sapphyre.makeref import run_local_check, Sequence


def test__is_fasta_file():
    assert (_is_fasta_file('x.fa.gz')) == (True)
    assert (_is_fasta_file('x.txt')) == (False)


def test_calculate_splice():
    assert (calculate_splice('AAA','BBB',0,{0:['A'],1:['B'],2:['B']})) == (1)


def test_cull():
    assert ([(r.header, r.seq) for r in cull([AlignedRecord('a','--ABC--','g'), AlignedRecord('b','--ABD--','g')], 0.5)]) == ([('a', 'ABC'), ('b', 'ABD')])


def test_cull_trims_to_the_columns_that_pass():
    kept = cull([AlignedRecord('a', '-AB-C-', 'g'), AlignedRecord('b', 'XAB-CY', 'g')], 0.6)
    assert [(r.header, r.seq) for r in kept] == [('a', 'AB-C'), ('b', 'AB-C')]


def test_cull_no_column_meets_threshold():
    assert cull([AlignedRecord('a', 'A--', 'g'), AlignedRecord('b', '--C', 'g')], 0.9) == []


def test_internal_cull():
    assert ([(r.header, r.seq) for r in internal_cull([AlignedRecord('a','A-C','g'), AlignedRecord('b','A-C','g')], 0.4)]) == ([('a', 'AC'), ('b', 'AC')])


def test_internal_cull_drops_mostly_gap_columns():
    kept = internal_cull(
        [AlignedRecord('a', 'AB-CD', 'g'), AlignedRecord('b', 'A--CD', 'g'), AlignedRecord('c', 'ABX-D', 'g')],
        0.4,
    )
    # Column 2 is two-thirds gaps; only 'c' has a residue there.
    assert [(r.header, r.seq, r.start, r.end) for r in kept] == [('a', 'ABCD', 0, 4), ('b', 'A-CD', 0, 4), ('c', 'AB-D', 0, 4)]


def test_internal_cull_at_full_threshold_keeps_everything():
    records = [AlignedRecord('a', 'A-C', 'g'), AlignedRecord('b', 'A-T', 'g')]
    kept = internal_cull(records, 1.0)
    assert kept is records
    assert [(r.header, r.seq) for r in kept] == [('a', 'A-C'), ('b', 'A-T')]


def test_delete_empty_columns():
    records = [AlignedRecord('a','A-C','g'), AlignedRecord('b','A-T','g')]
    assert (delete_empty_columns(records)) == (None)
    assert ([(r.header, r.seq, r.start, r.end) for r in records]) == ([('a', 'AC', 0, 2), ('b', 'AT', 0, 2)])


def test_severe_violation_drops_outlier():
    base = 'ACDEFGHIKLMNPQRSTVWY'
    records = [AlignedRecord(f't{k}_0:00000{k}', base[:k] + ('A' if base[k] != 'A' else 'C') + base[k + 1:], 'g1') for k in range(5)]
    records.append(AlignedRecord('t9_0:000009', 'WWPPWWPPWWPPWWPPWWPP', 'g1'))
    kept, violations = severe_violation(records)
    assert [r.header for r in kept] == ['t0_0:000000', 't1_0:000001', 't2_0:000002', 't3_0:000003', 't4_0:000004']
    # Rows are gene, upper bound, header, difference (the violations.log header order).
    assert violations == ['g1,0.2,t9_0:000009,1.0']


def test_severe_violation_empty():
    assert severe_violation([]) == ([], [])


def test__species_key():
    assert _species_key('7539_0') == '7539'
    assert _species_key('7539_12') == '7539'
    assert _species_key('Drosophila_melanogaster') == 'Drosophila_melanogaster'
    assert _species_key('10090') == '10090'
    assert _species_key('abc_1') == 'abc_1'


_UBIQUITIN = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
_GFP = 'MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHD'
_AA = 'ARNDCQEGHILKMFPSTWYV'


def _variant(k):
    seq = list(_UBIQUITIN)
    for pos in (5 + 9 * k, 40 + 7 * k):
        pos %= len(seq)
        seq[pos] = _AA[(_AA.index(seq[pos]) + 7) % 20]
    return ''.join(seq)


def test_run_local_check_marks_failed_records():
    seqs = [_variant(k) for k in range(7)] + [_GFP[:30] + _variant(7)[30:]]
    taxa = [f'{1001 + k}_0' for k in range(8)]
    headers = [f'{taxon}:{k:06d}' for k, taxon in enumerate(taxa)]
    records = [AlignedRecord(h, s, 'g') for h, s in zip(headers, seqs)]
    sequences = [Sequence(h, h, s, taxon, 'g') for h, s, taxon in zip(headers, seqs, taxa)]
    passed, failed = run_local_check(records, sequences, 0.4, 0.5)
    assert [r.header for r in passed] == headers[:7]
    assert [(r.header, r.fail, r.all_mean) for r in failed] == [('1008_0:000007', 'local:1-30', 0.4)]
    assert math.isclose(failed[0].mean, 0.8461392847333482, abs_tol=1e-9)


def test_splice_overlap_merges_fragments_with_an_identical_overlap():
    from collections import defaultdict
    from sapphyre.makeref import splice_overlap, DEFAULT_ALLOWED_ADJACENCY, DEFAULT_MAXIMUM_OVERLAP
    full = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV"
    # one taxon's gene model split in two, sharing 5 identical columns
    a = AlignedRecord("7227_0:aa", full[:25] + "-" * 15, "g")
    b = AlignedRecord("7227_0:bb", "-" * 20 + full[20:], "g")
    consensus = defaultdict(list)
    for rec in (a, b):
        for i, let in enumerate(rec.seq[rec.start:rec.end], rec.start):
            if let != "-":
                consensus[i].append(let)
    records, merged, logs = splice_overlap([a, b], consensus, DEFAULT_ALLOWED_ADJACENCY, DEFAULT_MAXIMUM_OVERLAP)
    assert [(r.header, r.seq) for r in records] == [("7227_0:aa&&bb", full)]
    assert any(line.startswith("Spliced") for line in logs)


def test_raw_holds_exactly_the_current_input(tmp_path):
    from sapphyre.makeref import SequenceSet, generate_raw
    from sapphyre.utils.parsers import parse_fasta

    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "g1.fa").write_text(">1001:1 {}\nOLD\n")  # a plain copy from an earlier -c run
    (raw / "g0.fa.gz").write_bytes(b"")  # a gene no longer in the input
    seq_set = SequenceSet("s")
    for taxon, seq in (("1001", "MKV"), ("1002", "MKL")):
        seq_set.add_sequence(Sequence(f"{taxon}:1", f"{taxon}:1", seq, taxon, "g1"))
    generate_raw(seq_set, 1, raw, True)
    assert sorted(p.name for p in raw.iterdir()) == ["g1.fa.gz"]
    assert [s for _h, s in parse_fasta(raw / "g1.fa.gz")] == ["MKV", "MKL"]


def test_cached_alignment_is_reused_only_for_the_same_input(tmp_path):
    from sapphyre.makeref import _aln_matches_raw

    aln = tmp_path / "g1.aln.fa"
    aln.write_text(">1001:1\nMK-V\n>1002:1\nMKLV\n")
    assert _aln_matches_raw(aln, [("1001:1", "MKV"), ("1002:1", "mklv")])
    assert not _aln_matches_raw(aln, [("1001:1", "MKV"), ("1002:1", "MKLV"), ("1003:1", "MKV")])  # added
    assert not _aln_matches_raw(aln, [("1001:1", "MMV"), ("1002:1", "MKLV")])  # edited
    assert not _aln_matches_raw(aln, [("1001:1", "MKV")])  # removed


def test_json_headers_are_read_as_written(tmp_path):
    import json

    import pytest

    from sapphyre.makeref import generate_subset

    rows = [("a1", {"organism_name": "TrueBug_1", "pub_og_id": "g1"}),
            ("a2", {"organism_name": "drosophila o'neili", "pub_og_id": "g1", "note": ""}),
            ("a3", {"organism_name": "Falsus", "pub_og_id": "g1", "exclusive": True})]
    fa = tmp_path / "g1.fa"
    fa.write_text("".join(f">{h} {json.dumps(d)}\nMKV\n" for h, d in rows)
                  + ">a4 {'organism_name': 'Apis', 'pub_og_id': 'g1', 'exclusive': True}\nMKV\n")
    subset, exclusive = generate_subset([str(fa)], set(), False, False)
    assert [s.taxon for s in subset.get_gene_dict()["g1"]] == ["TrueBug_1", "drosophila_o'neili", "Falsus", "Apis"]
    assert exclusive == {"a3", "a4"}

    fa.write_text(">a5 {'organism_name': 'Apis', 'pub_og_id': \nMKV\n")
    with pytest.raises(ValueError, match="Failed to parse JSON"):
        generate_subset([str(fa)], set(), False, False)


def test_rebuild_keeps_nothing_of_a_dropped_gene(tmp_path, monkeypatch):
    import random
    import sys

    import wrap_rocks

    import sapphyre.__main__ as cli
    from sapphyre import makeref

    monkeypatch.setattr(cli, "_reexec_with_jemalloc", lambda: None)
    monkeypatch.setattr(cli, "_check_required_binaries", lambda _a: None)
    for var in ("SAPPHYRE_ALT_SPLICE_CLUSTER", "POLARS_MAX_THREADS"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr(makeref, "make_diamonddb", lambda *_a: {})
    monkeypatch.setattr(makeref, "orthoset_orders", lambda *_a: {})
    rng = random.Random(1)
    aas = "ACDEFGHIKLMNPQRSTVWY"
    core = {g: "".join(rng.choice(aas) for _ in range(80)) for g in ("g1", "g2")}
    in_dir, sets = tmp_path / "in", tmp_path / "orthosets"
    in_dir.mkdir(), sets.mkdir()

    def build(genes):
        for f in in_dir.iterdir():
            f.unlink()
        for g in genes:
            (in_dir / f"{g}.fa").write_text("".join(f">{t}:1\n{core[g]}\n" for t in ("1001", "1002", "1003", "1004")))
        monkeypatch.setattr(sys, "argv", ["sapphyre", "-p", "1", "makeref", str(in_dir), "-s", "S",
                                          "-od", str(sets), "-all"])
        cli.main()

    build(["g1", "g2"])
    for legacy in ("raw_nt", "trimmed_nt", "cleaned_nt"):
        (sets / "S" / legacy).mkdir(exist_ok=True)  # left by a build from when references carried NT
    build(["g1"])
    assert sorted(p.name for p in (sets / "S" / "aln").iterdir()) == ["g1.aln.fa.gz"]
    assert not any((sets / "S" / legacy).exists() for legacy in ("raw_nt", "trimmed_nt", "cleaned_nt"))
    db = wrap_rocks.RocksDB(str(sets / "S" / "rocksdb"), read_only=True)
    try:
        assert db.get_bytes("getcore:g1") is not None and db.get_bytes("getcore:g2") is None
    finally:
        db.close()


def test_orthodb_ids_keep_their_taxon_with_or_without_a_gene_prefix():
    from collections import Counter

    from sapphyre.makeref import _parse_one_record

    class _Subset:
        def __init__(self):
            self.seqs = []

        def add_sequence(self, seq):
            self.seqs.append(seq)

    subset = _Subset()
    for desc in (
        "5951at33208_10020_0:001a48",  # gene prefix
        "7460_0:001a48",  # plain v10 id
        "10090:000517",  # v9 with isoform
    ):
        _parse_one_record(
            desc, "MKV", "5951at33208.fa", False, set(), Counter(), set(), subset, set(),
        )
    assert [(s.header, s.taxon) for s in subset.seqs] == [
        ("10020_0:001a48", "10020_0"),
        ("7460_0:001a48", "7460_0"),
        ("10090:000517", "10090"),
    ]

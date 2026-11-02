"""References carry AA only: the AA file holds reference rows, the NT file does not.

The test_live_* tests feed each stage what the pipeline writes (both reporters
put references in the AA file alone) and check the NT output lines up with the
AA candidates. The test_removed_* tests pin what went away with NT references.
"""

import argparse
import random

import msgspec
import pytest

from sapphyre.utils.parsers import parse_fasta

CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA",
         "L": "CTT", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
         "W": "TGG", "Y": "TAT", "-": "---"}
FROM_CODON = {v: k for k, v in CODON.items()}
REF = "".join(random.Random(3).choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(90))
REF_ROWS = [(f"g1|r{i}|R{i}|.", REF) for i in range(5)]


def to_nt(aa):
    return "".join(CODON[c] for c in aa)


def translate(nt):
    return "".join(FROM_CODON[nt[i:i + 3]] for i in range(0, len(nt), 3))


def candidate(i, seq):
    return (f"g1|r0|T{i}|{i}|1|1", seq)


def write(path, rows):
    path.write_text("".join(f">{h}\n{s}\n" for h, s in rows))


CANDIDATES = [
    candidate(1, REF),
    candidate(2, "-" * 12 + REF[12:80] + "-" * 10),
    candidate(3, "WWWWWW" + REF[6:]),  # a head that disagrees with the references
]


@pytest.mark.parametrize("is_genome", [False, True])
def test_live_flexcull_writes_nt_for_candidates_only(tmp_path, is_genome):
    from sapphyre.flexcull import BLOSUM62, Flexcull

    aa_dir, nt_dir, out = tmp_path / "aa", tmp_path / "nt", tmp_path / "out"
    for d in (aa_dir, nt_dir, out / "aa", out / "nt"):
        d.mkdir(parents=True)
    write(aa_dir / "g1.aa.fa", REF_ROWS + CANDIDATES)
    write(nt_dir / "g1.nt.fa", [(h, to_nt(s)) for h, s in CANDIDATES])
    mat = {k: {s: v for s, v in row.items() if v > 0} for k, row in BLOSUM62.items()}
    flexcull = Flexcull(str(aa_dir), str(nt_dir), str(out), 6, 0, 15, 0, False, 0.5, 2, 0.0, mat, is_genome, False, 0.4)
    _log, _culled, _codons, ends = flexcull.do_gene("g1.aa.fa", False)

    aa = list(parse_fasta(str(out / "aa" / "g1.aa.fa")))
    nt = list(parse_fasta(str(out / "nt" / "g1.nt.fa")))
    aa_candidates = [(h, s) for h, s in aa if not h.endswith(".")]
    assert len(aa) - len(aa_candidates) == len(REF_ROWS)
    assert [h for h, _ in nt] == [h for h, _ in aa_candidates]
    assert [translate(s) for _, s in nt] == [s for _, s in aa_candidates]
    if is_genome:
        assert ends[("g1", "3")] == (18, 0)  # the culled head, in bases


def test_live_trimmed_ends_measures_the_bases_each_row_lost():
    from sapphyre.flexcull import _trimmed_ends

    before = [("g1|r|T|NODE_1|1|1", "AAATTTCCC"), ("g1|r|T|NODE_2|1|1", "AAATTTCCC")]
    after = [("g1|r|T|NODE_1|1|1", "---TTTCCC"), ("g1|r|T|NODE_2|1|1", "AAATTTCCC")]
    assert _trimmed_ends(before, after, "g1") == {("g1", "NODE_1"): (3, 0)}


def test_live_internal_records_keep_references_in_aa_only():
    from sapphyre.outlier.internal import run_internal_records

    aa_out, nt_out, *_ = run_internal_records(
        REF_ROWS + CANDIDATES[:2], [(h, to_nt(s)) for h, s in CANDIDATES[:2]],
        0.5, 0.9, 0.5, 0.9, True, 1, 1, 1,
    )
    assert [h for h, _ in aa_out] == [h for h, _ in REF_ROWS + CANDIDATES[:2]]
    assert [h for h, _ in nt_out] == [h for h, _ in CANDIDATES[:2]]


def test_live_internal_files_keep_references_in_aa_only(tmp_path):
    from sapphyre.outlier.internal import run_internal

    nt_in = tmp_path / "in_nt"
    out = tmp_path / "out"
    for d in (nt_in, out / "aa", out / "nt"):
        d.mkdir(parents=True)
    write(tmp_path / "g1.aa.fa", REF_ROWS + CANDIDATES[:2])
    write(nt_in / "g1.nt.fa", [(h, to_nt(s)) for h, s in CANDIDATES[:2]])
    run_internal(str(tmp_path / "g1.aa.fa"), str(nt_in), str(out), str(out / "nt"), 0.5, 0.9, 0.5, 0.9, True,
                 False, None, None, 1, 1, 1, 0)
    assert [h for h, _ in parse_fasta(str(out / "aa" / "g1.aa.fa"))] == [h for h, _ in REF_ROWS + CANDIDATES[:2]]
    assert [h for h, _ in parse_fasta(str(out / "nt" / "g1.nt.fa"))] == [h for h, _ in CANDIDATES[:2]]


def _codon_input():
    # Out of start order, so the output order is really the AA order.
    aa = REF_ROWS + [CANDIDATES[1], CANDIDATES[0]]
    return aa, [(h, to_nt(s).replace("-", "")) for h, s in (CANDIDATES[0], CANDIDATES[1])]


def _assert_codons_follow_aa(out_file):
    nt = list(parse_fasta(str(out_file)))
    assert [h for h, _ in nt] == [CANDIDATES[1][0], CANDIDATES[0][0]]
    assert [translate(s) for _, s in nt] == [CANDIDATES[1][1], CANDIDATES[0][1]]


def test_live_codon_map_from_records_skips_aa_references(tmp_path):
    from sapphyre.utils.codon_map_nt import align_nt_from_records

    aa, nt = _codon_input()
    assert align_nt_from_records(aa, nt, str(tmp_path / "g1.nt.fa"), 1, 0, False, gene="g1")
    _assert_codons_follow_aa(tmp_path / "g1.nt.fa")


def test_live_codon_map_from_files_skips_aa_references(tmp_path):
    from sapphyre.utils.codon_map_nt import align_nt

    aa, nt = _codon_input()
    write(tmp_path / "g1.aa.fa", aa)
    write(tmp_path / "in.nt.fa", nt)
    assert align_nt(str(tmp_path / "g1.aa.fa"), str(tmp_path / "in.nt.fa"), str(tmp_path / "g1.nt.fa"), 1, 0, False)
    _assert_codons_follow_aa(tmp_path / "g1.nt.fa")


def test_live_codon_map_fails_when_nt_has_a_row_aa_lacks(tmp_path):
    from sapphyre.utils.codon_map_nt import align_nt_from_records

    aa, nt = _codon_input()
    extra = nt + [(CANDIDATES[2][0], to_nt(CANDIDATES[2][1]))]
    assert align_nt_from_records(aa, extra, str(tmp_path / "g1.nt.fa"), 1, 0, False, gene="g1") is False


def test_live_rename_keeps_aa_references_and_pairs_candidates():
    from sapphyre.finalize import rename_taxon

    aa = REF_ROWS + CANDIDATES[:2]
    nt = [(h, to_nt(s)) for h, s in CANDIDATES[:2]]
    new_aa, new_nt, _ = rename_taxon(aa, nt, False, {"T1": "One", "T2": "Two"}, None, "")
    assert new_aa[:5] == REF_ROWS
    assert [h.split("|")[1] for h, _ in new_aa[5:]] == ["One", "Two"]
    assert [h for h, _ in new_nt] == [h for h, _ in new_aa[5:]]
    assert [s for _, s in new_nt] == [s for _, s in nt]


def test_live_core_sequences_read_sets_built_with_and_without_nt():
    from sapphyre.utils.reporter_utils import get_core_sequences

    row = ["T1", "T1:1", "MKV"]

    class DB:
        def __init__(self, value):
            self.value = msgspec.json.encode(value)

        def get_bytes(self, _key):
            return self.value

    assert get_core_sequences("g1", DB({"aa": [row]}), 0) == [tuple(row)]
    assert get_core_sequences("g1", DB({"aa": [row], "nt": [["T1", "T1:1", "ATG"]]}), 0) == [tuple(row)]


def _makeref_args(input_path, sets):
    return argparse.Namespace(
        compress=False, gene_finding_mode="normal", processes=1, INPUT=str(input_path), set="S",
        orthoset_dir=str(sets), realign=False, skip_splice=False, skip_multi_headers=False,
        skip_deviation_filter=True, skip_violation_filter=True, local_check_drop=0.4, local_check_whole_gap=0.5,
        align=True, count=False, cull_percent=0.5, cull_internal=0.5, align_method="famsa", align_threads=1,
        overwrite=True, diamond=False, all=False, kick=None, non_coding_genes=None, ref_order_only=False,
    )


def test_removed_makeref_ignores_the_nt_of_a_run_folder(tmp_path):
    import wrap_rocks

    from sapphyre import makeref

    rows = [(f"{1000 + i}:1", REF) for i in range(4)]
    run, sets = tmp_path / "run", tmp_path / "sets"
    (run / "merge" / "aa").mkdir(parents=True)
    (run / "merge" / "nt").mkdir(parents=True)
    sets.mkdir()
    write(run / "merge" / "aa" / "g1.aa.fa", rows)
    write(run / "merge" / "nt" / "g1.nt.fa", [(h, to_nt(s)) for h, s in rows])
    assert makeref.main(_makeref_args(run, sets))

    built = sets / "S"
    assert not [p.name for p in built.iterdir() if p.name.endswith("_nt")]
    assert (built / "cleaned").is_dir()
    db = wrap_rocks.RocksDB(str(built / "rocksdb"), read_only=True)
    try:
        assert list(msgspec.json.decode(db.get_bytes("getcore:g1"))) == ["aa"]
    finally:
        db.close()


def test_removed_makeref_has_no_nt_input_flag(monkeypatch, capsys):
    import sys

    import sapphyre.__main__ as cli

    monkeypatch.setattr(cli, "_reexec_with_jemalloc", lambda: None)
    monkeypatch.setattr(sys, "argv", ["sapphyre", "makeref", "in", "-s", "S", "-nt", "nt"])
    with pytest.raises(SystemExit):
        cli.main()
    assert "-nt" in capsys.readouterr().err


def test_removed_makeref_reads_an_orthograph_database_without_its_nt(tmp_path):
    import sqlite3

    import wrap_rocks

    from sapphyre import makeref

    db_path, sets = tmp_path / "set.sqlite", tmp_path / "sets"
    sets.mkdir()
    con = sqlite3.connect(db_path)
    con.executescript(
        """CREATE TABLE orthograph_taxa(id INTEGER, name TEXT);
           CREATE TABLE orthograph_aaseqs(id INTEGER, taxid INTEGER, header TEXT, sequence TEXT);
           CREATE TABLE orthograph_sequence_pairs(id INTEGER, aa_seq INTEGER, nt_seq INTEGER);
           CREATE TABLE orthograph_orthologs(ortholog_gene_id TEXT, sequence_pair INTEGER);"""
    )  # no orthograph_ntseqs: the table is no longer read
    for i in range(1, 5):
        con.execute("INSERT INTO orthograph_taxa VALUES(?,?)", (i, f"T{i}"))
        con.execute("INSERT INTO orthograph_aaseqs VALUES(?,?,?,?)", (i, i, f"{i}:1", REF))
        con.execute("INSERT INTO orthograph_sequence_pairs VALUES(?,?,?)", (i, i, i))
        con.execute("INSERT INTO orthograph_orthologs VALUES(?,?)", ("g1", i))
    con.commit()
    con.close()

    assert makeref.main(_makeref_args(db_path, sets))
    db = wrap_rocks.RocksDB(str(sets / "S" / "rocksdb"), read_only=True)
    try:
        assert sorted(row[0] for row in msgspec.json.decode(db.get_bytes("getcore:g1"))["aa"]) == ["T1", "T2", "T3", "T4"]
    finally:
        db.close()


def test_removed_cull_of_no_records_is_empty():
    from sapphyre.makeref import cull

    assert cull([], 0.5) == []

"""Auto-generated unit tests for sapphyre/merge.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from collections import Counter

from sapphyre.merge import _is_coord_span
from sapphyre.merge import candidate_header_fields
from sapphyre.merge import expand_region
from sapphyre.merge import Sequence
from sapphyre.merge import grab_merge_start_end
from sapphyre.merge import make_seq_dict
from sapphyre.merge import disperse_into_overlap_groups
from sapphyre.merge import non_overlap_chunks
from sapphyre.merge import calculate_split


def test__is_coord_span():
    assert (_is_coord_span('10-20')) == (True)
    assert (_is_coord_span('10-')) == (False)
    assert (_is_coord_span('1-2-3')) == (False)


def test_candidate_header_fields():
    assert (candidate_header_fields('gene|ref|taxa|node|10-20|+')) == (['gene', 'ref', 'taxa', 'node'])
    assert (candidate_header_fields('gene|ref|taxa|node|count|extra')) == (['gene', 'ref', 'taxa', 'node', 'count', 'extra'])
    assert (candidate_header_fields('a|b|c')) == (['a', 'b', 'c'])


def test_expand_region():
    assert (expand_region((5,10),(2,8))) == ((2, 10))
    assert (expand_region((0,3),(4,9))) == ((0, 9))


def test_Sequence_get_count():
    assert (Sequence(0,5,'g|ref|taxa|n1|3|2','ABCDE').get_count(second_run=True)) == (3)
    assert (Sequence(0,5,'g|ref|taxa|n1|3|2','ABCDE').get_count(second_run=False)) == (2)
    assert (Sequence(3,8,'g|ref|taxa|n2','XYZ').get_count(second_run=False)) == (1)


def test_grab_merge_start_end():
    assert (grab_merge_start_end([Sequence(0,5,'A','ABCDE'), Sequence(3,8,'B','XYZ')])) == ((0, 8))


def test_make_seq_dict():
    assert (make_seq_dict([Sequence(0,5,'A','ABCDE'), Sequence(3,8,'B','XYZ')])[0]) == ({'A': 'ABCDE', 'B': 'XYZ'})


def test_disperse_into_overlap_groups():
    assert ([(reg,[s.header for s in g]) for reg,g in disperse_into_overlap_groups([Sequence(0,5,'A','AAAAA-----'), Sequence(3,8,'B','---BBBBB--'), Sequence(20,25,'C','CCCCC')])]) == ([((0, 8), ['A', 'B']), ((20, 25), ['C'])])


def test_non_overlap_chunks():
    assert ([(reg,[s.header for s in g]) for reg,g in non_overlap_chunks([Sequence(0,5,'A','AAAAA-----'), Sequence(3,8,'B','---BBBBB--'), Sequence(20,25,'C','CCCCC')])]) == ([((0, 8), ['A', 'B']), ((20, 25), ['C'])])


def test_calculate_split():
    # references favour A up to column 5 and B from 6: A keeps 3-5, B takes 6 on
    assert (calculate_split('AAAAAAAAA-', '---BBBBBBB', {i: ({'A':10,'B':0} if i < 6 else {'A':0,'B':10}) for i in range(12)})) == (6)
    # a fragment matching the references across the whole overlap keeps all of it
    assert (calculate_split('AAAAAAAAA-', '---BBBBBBB', {i: Counter(A=10) for i in range(12)})) == (9)
    assert (calculate_split('AAAAAAAAA-', '---BBBBBBB', {i: Counter(B=10) for i in range(12)})) == (3)


def _second_run_merge(tmp_path, cands):
    """merge.do_gene as reconcile runs it; returns column 5's residue and codon."""
    from sapphyre import merge
    from sapphyre.utils.parsers import parse_fasta

    ref = ("g|refsp|R1|.", *_k_run("K", "AAA"))
    (tmp_path / "aa").mkdir(parents=True), (tmp_path / "nt").mkdir()
    merge.directory_check(tmp_path)
    for kind, col in (("aa", 1), ("nt", 2)):
        (tmp_path / kind / f"g.{kind}.fa").write_text("".join(f">{r[0]}\n{r[col]}\n" for r in [ref, *cands]))
    merge.do_gene("g.aa.fa", str(tmp_path), str(tmp_path / "aa" / "g.aa.fa"), str(tmp_path / "nt" / "g.nt.fa"),
                  [], True, 0, 0.75, 4, 0, True, False, False, 0)
    (_h, aa), = [r for r in parse_fasta(str(tmp_path / "merge" / "aa" / "g.aa.fa")) if not r[0].endswith(".")]
    (_h, nt), = [r for r in parse_fasta(str(tmp_path / "merge" / "nt" / "g.nt.fa")) if not r[0].endswith(".")]
    return aa[5], nt[15:18]


def _k_run(aa5, codon5):
    return "MKKKK" + aa5 + "KKKKKK", "ATG" + "AAA" * 4 + codon5 + "AAA" * 6


def test_second_run_majority_counts_an_iupac_codon_as_its_residue(tmp_path):
    a, c = ("g|refsp|T1|A|2", *_k_run("K", "AAA")), ("g|refsp|T1|C|1", *_k_run("R", "AGA"))
    # B carries AAR (K), as consensus merge writes it: K holds 3 of 4 in both votes
    assert _second_run_merge(tmp_path / "iupac", [a, ("g|refsp|T1|B|1", *_k_run("K", "AAR")), c]) == ("K", "AAA")
    assert _second_run_merge(tmp_path / "plain", [a, ("g|refsp|T1|B|1", *_k_run("K", "AAG")), c]) == ("K", "AAA")


_CODON = {"M": "ATG", "K": "AAA", "V": "GTG", "L": "CTG", "A": "GCT", "G": "GGT", "I": "ATT", "F": "TTT",
          "W": "TGG", "P": "CCG", "-": "---"}


def test_second_run_merge_keeps_each_fragment_where_it_matches(tmp_path):
    from sapphyre import merge
    from sapphyre.utils.parsers import parse_fasta

    ref = "MKVLAAGIFGLL"
    # A (cols 0-8) is wrong at 6-7, B (cols 3-11) at 3-4; each is right on its own side
    a = "MKVLAAWWF---"
    b = "---PPAGIFGLL"
    recs = [("g|refsp|R1|.", ref), ("g|refsp|R2|.", ref), ("g|refsp|T1|A|1", a), ("g|refsp|T1|B|1", b)]
    (tmp_path / "aa").mkdir(), (tmp_path / "nt").mkdir()
    merge.directory_check(tmp_path)
    (tmp_path / "aa" / "g.aa.fa").write_text("".join(f">{h}\n{s}\n" for h, s in recs))
    (tmp_path / "nt" / "g.nt.fa").write_text("".join(f">{h}\n{''.join(_CODON[c] for c in s)}\n" for h, s in recs))
    merge.do_gene("g.aa.fa", str(tmp_path), str(tmp_path / "aa" / "g.aa.fa"), str(tmp_path / "nt" / "g.nt.fa"),
                  [], True, 0, 0.75, 4, 0, True, False, False, 0)
    (_h, aa), = [r for r in parse_fasta(str(tmp_path / "merge" / "aa" / "g.aa.fa")) if not r[0].endswith(".")]
    (_h, nt), = [r for r in parse_fasta(str(tmp_path / "merge" / "nt" / "g.nt.fa")) if not r[0].endswith(".")]
    assert aa == ref
    assert nt == "".join(_CODON[c] for c in ref)


def test_merged_contig_names_the_gene_s_top_reference(tmp_path, monkeypatch):
    from argparse import Namespace

    from msgspec import json
    from wrap_rocks import RocksDB

    from sapphyre import merge
    from sapphyre.utils.parsers import parse_fasta

    db = RocksDB(str(tmp_path / "hits"))
    db.put_bytes("getall:valid_refs", json.encode({"g": ["taxB", "taxA"]}))
    db.close()
    monkeypatch.setattr(merge, "hits_db_path", lambda *_a: str(tmp_path / "hits"))
    ref = "MKVLAAGIFGLL"
    recs = [("g|refsp|R1|.", ref), ("g|taxA|T1|n1|1", ref[:6] + "-" * 6),
            ("g|taxB|T1|n2|1", "--" + ref[2:9] + "---"), ("g|taxB|T1|n3|1", "-" * 5 + ref[5:])]
    for kind, conv in (("aa", lambda s: s), ("nt", lambda s: "".join(_CODON[c] for c in s))):
        (tmp_path / "align" / kind).mkdir(parents=True)
        (tmp_path / "align" / kind / f"g.{kind}.fa").write_text("".join(f">{h}\n{conv(s)}\n" for h, s in recs))
    merge.do_folder(tmp_path, Namespace(
        orthoset="OS", second_run=True, debug=0, majority=0.75, majority_count=4, verbose=0,
        ignore_overlap_chunks=True, special_merge=False, compress=False, min_count=0, processes=1))
    (h, _s), = [r for r in parse_fasta(str(tmp_path / "merge" / "aa" / "g.aa.fa")) if not r[0].endswith(".")]
    assert h.split("|")[1] == "taxB"


def test_rows_across_scaffolds_are_found():
    from sapphyre.consensus_merge import _rows_across_scaffolds
    gff = {"a": ("s1", 1, 10, "+"), "b": ("s1", 20, 30, "+"), "c": ("s2", 5, 9, "+")}
    entries = [("0", 1.0, ["a", "b"], "", ""), ("0_1", 1.0, ["a", "c"], "", ""), ("1", 1.0, ["b_1", "x"], "", "")]
    assert _rows_across_scaffolds(entries, gff) == {"0_1": ["s1", "s2"]}

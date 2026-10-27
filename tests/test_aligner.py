"""Auto-generated unit tests for sapphyre/aligner.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.aligner import _references_are_aligned
from sapphyre.aligner import _is_coord_span
from sapphyre.aligner import _make_exon_header
from sapphyre.aligner import _candidate_header_fields
from sapphyre.aligner import _parse_frame
from sapphyre.aligner import _exon_residue_mapping
from sapphyre.aligner import _sort_records_by_input_order


def test__references_are_aligned():
    assert (_references_are_aligned([('a','AB-'),('b','A-C')])) == (True)
    assert (_references_are_aligned([('a','AB'),('b','A-C')])) == (False)
    assert (_references_are_aligned([('a','AB')])) == (True)


def test__is_coord_span():
    assert (_is_coord_span('100-250')) == (True)
    assert (_is_coord_span('abc-def')) == (False)
    assert (_is_coord_span('100')) == (False)


def test__make_exon_header():
    assert (_make_exon_header('g|t|h|NODE_5|1|x', 2)) == ('g|t|h|NODE_5_E2|1|x')
    assert (_make_exon_header('a|b|c', 3)) == ('a|b|c_E3')


def test__candidate_header_fields():
    assert (_candidate_header_fields('g|t|h|node|1|100-250|+')) == (['g', 't', 'h', 'node', '1'])
    assert (_candidate_header_fields('g|t|h|node')) == (['g', 't', 'h', 'node'])


def test__parse_frame():
    assert (_parse_frame(['g','t','h','n','-2'])) == (-2)
    assert (_parse_frame(['g','t','h','n'])) == (1)


def test__exon_residue_mapping():
    assert (_exon_residue_mapping([(0,3),(5,2)], {1})) == (([0, 2, 5, 6], {0: 0, 2: 0, 5: 1, 6: 1}))


def test__sort_records_by_input_order():
    assert (_sort_records_by_input_order([('b','x'),('a','y')], {'a':0,'b':1})) == ([('a', 'y'), ('b', 'x')])


from sapphyre.aligner import _merged_column_map, _match_columns, _placements, _place_in_merged
from sapphyre.aligner import _best_group_combine


def test_groups_without_rows_are_skipped_when_combining_group_alignments():
    merged = [("g|r1|r1|.", "ABC")]
    rows = (["r1"], {"r1": "ABC", "1": "A-C"})
    out = _best_group_combine([("1", "AC")], merged, [None, rows], {"r1": "g|r1|r1|."})
    assert out == [("g|r1|r1|.", "ABC"), ("1", "A-C")]


def test_no_usable_group_leaves_the_gene_to_the_single_profile_alignment():
    merged = [("g|r1|r1|.", "ABC")]
    # a group whose references are not in the merged set is unusable too
    foreign = (["r9"], {"r9": "ABC", "1": "A-C"})
    assert _best_group_combine([("1", "AC")], merged, [None, None], {"r1": "g|r1|r1|."}) is None
    assert _best_group_combine([("1", "AC")], merged, [None, foreign], {"r1": "g|r1|r1|."}) is None


def test_profile_columns_map_to_merged_columns_through_shared_references():
    rows = {"r1": "AB-C", "r2": "A-DC", "1": "AxyC"}
    merged_cols = {"m1": [0, 2, 5], "m2": [0, 3, 5]}
    assert _merged_column_map(rows, {"r1": "m1", "r2": "m2"}, merged_cols) == [0, 2, 3, 5]


def test_match_columns_are_where_a_reference_is_uppercase():
    assert _match_columns({"r1": "Ab-C", "r2": "a-dC", "1": "XYZW"}, ["r1", "r2"]) == [True, False, False, True]


def test_residues_take_mapped_match_columns_in_order_and_the_rest_are_unplaced():
    # insert residue, then a residue mapped back before the last placed one
    placements = _placements("aB-CD", [None, 4, None, 2, 6], [False, True, False, True, True])
    assert placements == [("A", None), ("B", 4), ("C", None), ("D", 6)]


def test_unplaced_residues_become_insertion_columns_after_the_last_placed_column():
    out = _place_in_merged(
        [("r.", "AB-")],
        [("1", [("X", None), ("Y", 1), ("Z", None)]), ("2", [("P", 0), ("Q", 2)])],
    )
    assert out == [("r.", "-AB--"), ("1", "X-YZ-"), ("2", "-P--Q")]


def test_leading_and_trailing_inserts_share_their_slots_across_candidates():
    out = _place_in_merged(
        [("r.", "ABC")],
        [("1", [("X", None), ("Y", None), ("P", 0), ("Q", 2), ("Z", None)]), ("2", [("W", None), ("R", 1)])],
    )
    assert out == [("r.", "--ABC-"), ("1", "XYP-QZ"), ("2", "W--R--")]


def test_a_candidate_with_no_placed_residues_is_all_gaps():
    assert _place_in_merged([("r.", "AB")], [("1", [])]) == [("r.", "AB"), ("1", "--")]


def _place_in_merged_per_column(merged_refs, placed):
    """The column-by-column layout _place_in_merged replaced, kept as the reference."""
    from collections import defaultdict
    width = len(merged_refs[0][1])
    slot_width = defaultdict(int)
    layouts = []
    for header, residues in placed:
        cols, ins, last = {}, defaultdict(list), -1
        for res, m in residues:
            if m is None:
                ins[last].append(res)
            else:
                cols[m] = res
                last = m
        for slot, block in ins.items():
            slot_width[slot] = max(slot_width[slot], len(block))
        layouts.append((header, cols, ins))

    def lay(col_res, ins):
        out = ["".join(ins.get(-1, [])).ljust(slot_width[-1], "-")]
        for j in range(width):
            out.append(col_res(j))
            if slot_width[j]:
                out.append("".join(ins.get(j, [])).ljust(slot_width[j], "-"))
        return "".join(out)

    out = [(h, lay(lambda j, s=s: s[j], {})) for h, s in merged_refs]
    out += [(h, lay(lambda j, c=cols: c.get(j, "-"), ins)) for h, cols, ins in layouts]
    return out


def test_layout_matches_the_per_column_layout_on_random_alignments():
    import random
    rng = random.Random(7)
    for _ in range(300):
        width = rng.randint(1, 30)
        refs = [(f"r{i}.", "".join(rng.choice("ACDE-") for _ in range(width))) for i in range(rng.randint(1, 3))]
        placed = []
        for k in range(rng.randint(0, 6)):
            residues, last = [], -1
            for _ in range(rng.randint(0, 25)):
                if last + 1 < width and rng.random() < 0.6:
                    last = rng.randint(last + 1, width - 1)
                    residues.append((rng.choice("FGHIK"), last))
                else:
                    residues.append((rng.choice("LMNPQ"), None))
            placed.append((str(k), residues))
        assert _place_in_merged(refs, placed) == _place_in_merged_per_column(refs, placed)


_CODON = dict(A="GCT", C="TGT", D="GAT", E="GAA", F="TTT", G="GGT", H="CAT", I="ATT", K="AAA", L="CTT",
              M="ATG", N="AAT", P="CCT", Q="CAA", R="CGT", S="TCT", T="ACT", V="GTT", W="TGG", Y="TAT",
              **{"*": "TAA"})
_REF = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ"
_INTRON = "GTRLSH*NNSFLAG"


def _align_one(tmp_path, ref, cand, frame="1", nt=None, other=None):
    """Genome-mode output_sequences on one candidate against three references; returns (ok, NT bp per
    record, GFF (record, bp) rows after apply_gff_culls, whether the AA file is left)."""
    import os
    from sapphyre.aligner import Aligner
    from sapphyre.utils.parsers import parse_fasta
    from sapphyre_tools import apply_gff_culls
    d = str(tmp_path)
    os.makedirs(f"{d}/tmp", exist_ok=True)
    h = f"g1|taxA|taxA|NODE_7|{frame}"
    res = cand.replace("-", "")
    cands = [(h, cand)] + ([("g1|taxA|taxA|NODE_8|1", other)] if other else [])
    with open(f"{d}/g1.nt.fa", "w") as f:
        f.write(f">{h}\n{nt or ''.join(_CODON[c] for c in res)}\n")
        for oh, os_ in cands[1:]:
            f.write(f">{oh}\n{''.join(_CODON[c] for c in os_.replace('-', ''))}\n")
    al = Aligner(True, "", "", "", "", "", "", 1, f"{d}/tmp", False, 0, 0, 1, False, None)
    aligned = [(f"r{k}|x|.", ref) for k in range(3)] + cands
    names = {x: x for x, _ in cands}
    ok, gc, gi = al.output_sequences(f"{d}/{{}}.aa.fa", f"{d}/{{}}.nt.fa", f"{d}/{{}}.out.nt.fa",
                                     aligned, {}, "g1", names, {}, {x: i for i, (x, _) in enumerate(cands)})
    strand = "-" if frame.startswith("-") else "+"
    with open(f"{d}/src.gff", "w") as f:
        f.write(f"chr1\tSapphyre\texon\t2001\t{2000 + 3 * len(res)}\t.\t{strand}\t.\tName=NODE_7;Parent=g1;Note={frame};\n")
        if other:
            f.write("chr1\tSapphyre\texon\t9001\t9100\t.\t+\t.\tName=NODE_8;Parent=g1;Note=1;\n")
    wrote, _ = apply_gff_culls(f"{d}/src.gff", f"{d}/out.gff", gc, gi)
    rows = []
    for line in open(f"{d}/out.gff" if wrote else f"{d}/src.gff"):
        r = line.split("\t")
        if "NODE_8" not in r[8]:
            rows.append((r[8].split(";")[0][5:], int(r[4]) - int(r[3]) + 1))
    nt_out = f"{d}/g1.out.nt.fa"
    nt = sorted((x.split("|")[3], len(s.replace("-", ""))) for x, s in parse_fasta(nt_out)
                if not x.endswith(".") and "NODE_8" not in x) if os.path.exists(nt_out) else []
    return ok, nt, sorted(rows), os.path.exists(f"{d}/g1.aa.fa")


def test_column_cull_gff_matches_the_exons_the_aligner_keeps(tmp_path):
    junk, gap = "WWPWWPW*", "-" * 14
    cases = [
        ("-----" + _REF, "GGGGG" + junk + _REF[8:], "1"),                    # an edge piece below 10 residues
        ("-----" + _REF, "GGGGG" + junk + _REF[8:], "-2"),
        (_REF[:42] + gap + "PILSRV", _REF[:42] + _INTRON + "PILSRV", "1"),  # a short last exon
        (_REF[:6] + gap + _REF[6:30] + gap + _REF[30:], _REF[:6] + _INTRON + _REF[6:30] + _INTRON + _REF[30:], "1"),
        (_REF[:6] + gap + _REF[6:30] + gap + _REF[30:], _REF[:6] + _INTRON + _REF[6:30] + _INTRON + _REF[30:], "-1"),
    ]
    for i, (ref, cand, frame) in enumerate(cases):
        ok, nt, gff, _ = _align_one(tmp_path / str(i), ref, cand, frame)
        assert ok and nt and gff == nt, (i, nt, gff)


def test_record_whose_exons_are_all_short_leaves_no_gff_row(tmp_path):
    gap = "-" * 14
    # NODE_8, a normal record, keeps the gene alive
    ref = _REF[:9] + gap + _REF[9:18]
    ok, nt, gff, _ = _align_one(tmp_path, ref, _REF[:9] + _INTRON + _REF[9:18], other=_REF[:9] + gap + _REF[9:18])
    assert ok and nt == [] and gff == []


def test_codon_mapping_failure_drops_the_gene(tmp_path):
    nt = "".join(_CODON[c] for c in _REF)
    ok, nt_rows, _, aa_left = _align_one(tmp_path, _REF, _REF, nt=nt[:9] + "CCC" + nt[12:])
    assert ok and nt_rows == [] and not aa_left

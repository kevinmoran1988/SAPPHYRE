"""Tests for the reads_resolve tie branch in sapphyre/outlier/reads_resolve.py."""

import random

import pytest

from sapphyre.outlier import reads_resolve as rr

CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTC", "G": "GGC",
         "H": "CAC", "I": "ATC", "K": "AAG", "L": "CTC", "M": "ATG", "N": "AAC",
         "P": "CCC", "Q": "CAA", "R": "CGC", "S": "AGC", "T": "ACA", "V": "GTA",
         "W": "TGG", "Y": "TAC"}
N = 150
REF = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV"
       "HSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEA"
       "IWAGIKATEAMKTAYIAKQRQISFVKSHFS")[:N]


def _sub(cols, pick):
    s = list(REF)
    for c in cols:
        alts = [a for a in sorted(CODON) if a != REF[c]]
        s[c] = alts[pick % len(alts)]
    return "".join(s)


# alleles differing only in AA columns 70-85: T ties W (within 1.10x), L is outside the window
ALLELES = {"W": REF, "T": _sub(range(70, 80), 3), "L": _sub(range(70, 86), 11)}


STAGGER = [(40, 95), (46, 101), (52, 107), (58, 113)]


def _run(tmp_path, alleles, debug, spans=STAGGER):
    aa_dir, nt_dir = tmp_path / "aa", tmp_path / "nt"
    aa_dir.mkdir(), nt_dir.mkdir()
    # four reference taxa, one row each: resolve gives each taxon one vote
    aa_recs, nt_recs = [(f"G1|ref{i}|R{i}|.", REF) for i in range(4)], []

    def add(full, s, e, name):
        aa = "-" * s + full[s:e] + "-" * (N - e)
        aa_recs.append((f"G1|q|TAXA|{name}|1|1", aa))
        nt_recs.append((f"G1|q|TAXA|{name}|1|1", "".join("---" if c == "-" else CODON[c] for c in aa)))

    # LF and RF flank the region and match every allele, so each contig merges both
    add(REF, 0, 62, "LF")
    add(REF, 92, 150, "RF")
    for a in alleles:
        for k, (s, e) in enumerate(spans):
            add(ALLELES[a], s, e, f"{a}{k}")
    for d, kind, recs in ((aa_dir, "aa", aa_recs), (nt_dir, "nt", nt_recs)):
        (d / f"G1.{kind}.fa").write_text("".join(f">{h}\n{s}\n" for h, s in recs))
    res = rr.do_gene("G1.aa.fa", str(aa_dir), str(nt_dir), False, 0.75, 7, debug)
    return sorted(h.split("|")[3] for h, _ in res[1]), res[2]


@pytest.mark.parametrize("debug", [0, 1])
@pytest.mark.parametrize("alleles, kept", [
    ("WT", ["LF", "RF", "T0", "T1", "T2", "T3", "W0", "W1", "W2", "W3"]),
    ("WL", ["LF", "RF", "W0", "W1", "W2", "W3"]),
    # the outside rival L shares LF/RF with the winner; only L's own reads go
    ("WTL", ["LF", "RF", "T0", "T1", "T2", "T3", "W0", "W1", "W2", "W3"]),
])
def test_tie_keeps_flank_reads_shared_with_the_winner(tmp_path, alleles, kept, debug):
    assert _run(tmp_path, alleles, debug)[0] == kept



def _two_region_gene(tmp_path, alt):
    """Region 1 (cols 0-90): ref and `alt` reads. Region 2: a 9-nt difference every
    read there spans, so no read counts as in it and it never has a contig."""
    rnd = random.Random(5)
    aas = sorted(CODON)
    ref = "".join(rnd.choice(aas) for _ in range(160))

    def mutate(cols, all_three):
        s = list(ref)
        for c in cols:
            old = CODON[ref[c]]
            s[c] = next(a for a in aas if a != ref[c] and (
                all(x != y for x, y in zip(CODON[a], old)) if all_three else CODON[a][0] != old[0]))
        return "".join(s)

    alt = mutate(*alt)
    narrow = mutate(range(130, 133), True)
    reads = [(seq, a, b) for seq in (ref, alt) for a, b in [(0, 60), (8, 68), (15, 75), (22, 82), (30, 90)]]
    reads += [(seq, a, b) for seq in (ref, narrow) for a, b in [(100, 158), (101, 159), (102, 160), (100, 160)]]
    aa, nt = [(f"G1|ref{i}|R{i}|.", ref) for i in range(3)], []
    for n, (full, a, b) in enumerate(reads, 1):
        row = "-" * a + full[a:b] + "-" * (160 - b)
        aa.append((f"G1|q|TAXA|{n}|1|1", row))
        nt.append((f"G1|q|TAXA|{n}|1|1", "".join("---" if c == "-" else CODON[c] for c in row)))
    for sub, recs in (("aa", aa), ("nt", nt)):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / f"G1.{sub}.fa").write_text("".join(f">{h}\n{s}\n" for h, s in recs))
    return rr.do_gene("G1.aa.fa", str(tmp_path / "aa"), str(tmp_path / "nt"), False, 0.75, 7, 1)


@pytest.mark.parametrize("alt, contests, absorbed", [
    ((range(44, 51), False), 1, 0),  # an allele that ties the ref
    (((40, 44, 48), True), 0, 1),    # an allele absorbed into the ref
])
def test_region_without_reads_does_not_force_another_pass(tmp_path, alt, contests, absorbed):
    _aa, nt_out, log, _had, kicks, _unres, records, stats = _two_region_gene(tmp_path, alt)
    # one pass over the two regions, so each contest and absorption is counted once
    assert sum(line.startswith("Found region between") for line in log) == 2
    assert (kicks, len(records), stats["contigs_absorbed"]) == (0, contests, absorbed)
    assert len(nt_out) == 18

"""Decontamination by clade membership.

A contig is kept when it can be tied to the target clade, and removed when it
cannot and nothing else speaks for it.

  anchored      the contig has a BLAST hit covering at least half of it to a
                whitelisted reference taxon, or to another contig that has one.
                Taxa listed with --exempt (outgroups, say) are passed through
                untouched and anchor nothing.
  in-clade ref  the ortholog reference its header names is one the user listed
                with --in-clade-refs, or, without that file, one that is more
                common among anchored contigs than among unanchored ones.

Each library gets a verdict from its anchored share and its foreign share
(unanchored contigs whose reference is out of the clade):

  drop    anchored share below --drop-below. Every unanchored contig is
          removed and the library is listed in decontam_kick.txt.
  mixed   foreign share at or above --mixed-above. Every unanchored contig is
          removed.
  clean   only unanchored contigs with an out-of-clade reference are removed.

Contamination between members of the clade passes this test by construction,
so it is reported rather than removed: decontam_batches.csv compares how often
two libraries share an identical contig when they were sequenced together
against equally divergent pairs that were not. It needs to know which libraries
shared a run, from the batch column of --names or from library ids that carry a
flowcell, and is skipped when no two libraries share one.

--foreign-match swaps the test. Nothing has to be tied to the clade: a contig
is removed only when it matches an --exempt taxon over at least half its length
and better than it matches any taxon of the clade. A contig with no such match
is kept, so missing references cost nothing. The --exempt taxa are the evidence
here and still pass through untouched.

--scan reads a finalized alignment instead and reports, per taxon, how many of
its differences from otherwise conserved columns sit next to another one.
Divergence scatters such sites; foreign sequence merged into a few genes packs
them into runs, and a taxon is flagged when at least half of them are clustered.
"""

import csv
import os
import statistics
from collections import Counter, defaultdict
from itertools import combinations
from multiprocessing import Pool

from ..utils.common import log_worker_errors
from ..utils.parsers import parse_fasta
from .crosscontam import (
    _batch_of,
    _drop_stale_artifacts,
    _extract_taxa,
    _load_taxonomy,
    _load_whitelist,
    _prepare_output_dirs,
    _read_hits,
    _run_blast,
    _seq_key,
    apply_gene,
)

MIN_COVERAGE = 0.5
IDENTICAL = 99.5
IDENTICAL_COVERAGE = 0.8
MIN_PAIR_SPAN = 100
MIN_PAIR_SHARE = 0.04
MIN_ALIGNED_LOCI = 30
BATCH_BINS = 5
# Identity to an out-of-clade taxon at which a contig reads as its material.
FOREIGN_IDENTITY = 97.0

CONSERVED = 0.9
MIN_COLUMN_TAXA = 12
MIN_COLUMN_FLOOR = 4
RUN_GAP = 5
RUN_SITES = 4
SCAN_MIN_PRIVATE = 30
SCAN_CLUSTERED = 0.5

VERDICT_DROP = "drop"
VERDICT_MIXED = "mixed"
VERDICT_CLEAN = "clean"

REASON_UNANCHORED = "unanchored"
REASON_OUT_OF_CLADE = "unanchored_out_of_clade_ref"
REASON_LIBRARY = "library_dropped"
REASON_FOREIGN = "foreign_match"

LIBRARY_FIELDS = [
    "library",
    "name",
    "batch",
    "verdict",
    "contigs",
    "anchored_pct",
    "foreign_pct",
    "in_clade_ref_pct",
    "top_reference",
    "top_reference_pct",
    "gc3_pct",
    "removed",
    "loci_before",
    "loci_after",
]
PAIR_FIELDS = [
    "library_a",
    "library_b",
    "same_batch",
    "shared_loci",
    "identical_loci",
    "identical_pct",
    "aligned_loci",
    "identity_pct",
]
BATCH_FIELDS = [
    "identity_from",
    "identity_to",
    "pairs_same_batch",
    "pairs_different_batch",
    "identical_pct_same_batch",
    "identical_pct_different_batch",
    "excess",
]
REFERENCE_FIELDS = [
    "reference",
    "anchored_pct",
    "unanchored_pct",
    "in_clade",
]
FOREIGN_LIBRARY_FIELDS = [
    "library",
    "name",
    "batch",
    "contigs",
    "foreign_contigs",
    "foreign_pct",
    "top_donor",
    "top_donor_name",
    "top_donor_pct",
    "loci_before",
    "loci_after",
]

SCAN_FIELDS = [
    "taxon",
    "genes",
    "comparable_sites",
    "private_sites",
    "private_pct",
    "clustered_pct",
    "runs",
    "genes_with_runs",
    "flagged",
]


def _reference_of(header):
    """Ortholog reference named in a FASTA header."""
    parts = header.split("|")
    return parts[1] if len(parts) > 1 else ""


def _gc3(sequence):
    """(GC count, base count) over third codon positions."""
    third = sequence[2::3].upper()
    gc = third.count("G") + third.count("C")
    return gc, gc + third.count("A") + third.count("T")


def _parse_hits(lines):
    """Yield (id_a, id_b, identity, span_a, span_b) from BLAST tabular rows."""
    for line in lines:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 7 or cols[0] == cols[1]:
            continue
        yield (
            cols[0],
            cols[1],
            float(cols[2]),
            abs(int(cols[4]) - int(cols[3])) + 1,
            abs(int(cols[6]) - int(cols[5])) + 1,
        )


def _gene_evidence(hits, lengths, taxa_of, external):
    """Return (anchored ids, per-pair evidence) for one gene.

    The pair evidence maps a sorted pair of non-external taxa to
    ``[longest span, identity at that span, identical]`` and only counts hits
    between two anchored contigs.
    """
    direct = set()
    partners = defaultdict(set)
    between = []
    for id_a, id_b, identity, span_a, span_b in hits:
        if id_a not in taxa_of or id_b not in taxa_of:
            continue
        taxa_a, taxa_b = taxa_of[id_a], taxa_of[id_b]
        if taxa_a == taxa_b:
            continue
        for me, them, span in ((id_a, id_b, span_a), (id_b, id_a, span_b)):
            if taxa_of[me] in external or span < MIN_COVERAGE * lengths[me]:
                continue
            if taxa_of[them] in external:
                direct.add(me)
            else:
                partners[me].add(them)
        if taxa_a not in external and taxa_b not in external:
            between.append((id_a, id_b, identity, span_a, span_b))

    anchored = set(direct)
    for me, others in partners.items():
        if not direct.isdisjoint(others):
            anchored.add(me)

    pairs = {}
    for id_a, id_b, identity, span_a, span_b in between:
        if id_a not in anchored or id_b not in anchored:
            continue
        pair = tuple(sorted((taxa_of[id_a], taxa_of[id_b])))
        entry = pairs.setdefault(pair, [0, 0.0, False])
        span = min(span_a, span_b)
        if span >= MIN_PAIR_SPAN and span > entry[0]:
            entry[0], entry[1] = span, identity
        if identity >= IDENTICAL and (
            span_a >= IDENTICAL_COVERAGE * lengths[id_a]
            or span_b >= IDENTICAL_COVERAGE * lengths[id_b]
        ):
            entry[2] = True
    return anchored, pairs


@log_worker_errors
def scan_gene(gene_file, blast_db_path, nt_input, external, exempt, overwrite=False):
    """Pass 1: per-contig anchoring and per-pair evidence for one gene."""
    sequences, headers = {}, {}
    for header, seq in parse_fasta(os.path.join(nt_input, gene_file)):
        key = _seq_key(header, seq)
        sequences[key] = seq
        headers[key] = header

    taxa_of = {
        key: taxa
        for key, taxa in ((key, _extract_taxa(header)) for key, header in headers.items())
        if taxa not in exempt
    }
    lengths = {key: len(seq) for key, seq in sequences.items()}
    if len(sequences) < 2:
        _drop_stale_artifacts(blast_db_path, gene_file)
        anchored, pairs = set(), {}
    else:
        blast_path = _run_blast(gene_file, blast_db_path, sequences, overwrite)
        anchored, pairs = _gene_evidence(
            _parse_hits(_read_hits(blast_path)), lengths, taxa_of, external
        )

    contigs = []
    for key, taxa in taxa_of.items():
        if taxa in external:
            continue
        contigs.append(
            (taxa, headers[key], key in anchored, _reference_of(headers[key]))
            + _gc3(sequences[key])
        )
    present = {taxa_of[key] for key in anchored}
    return gene_file, contigs, present, pairs


@log_worker_errors
def scan_gene_foreign(gene_file, blast_db_path, nt_input, external, exempt, overwrite=False):
    """Contigs of one gene that match an exempt taxon better than any in-clade one."""
    sequences, headers = {}, {}
    for header, seq in parse_fasta(os.path.join(nt_input, gene_file)):
        key = _seq_key(header, seq)
        sequences[key] = seq
        headers[key] = header
    taxa_of = {key: _extract_taxa(header) for key, header in headers.items()}
    lengths = {key: len(seq) for key, seq in sequences.items()}
    judged = Counter(
        taxa for taxa in taxa_of.values() if taxa not in external and taxa not in exempt
    )
    matches = []
    if len(sequences) < 2:
        _drop_stale_artifacts(blast_db_path, gene_file)
        return gene_file, judged, matches
    blast_path = _run_blast(gene_file, blast_db_path, sequences, overwrite)
    best_in = defaultdict(float)
    best_out = {}
    for id_a, id_b, identity, span_a, span_b in _parse_hits(_read_hits(blast_path)):
        if id_a not in taxa_of or id_b not in taxa_of or taxa_of[id_a] == taxa_of[id_b]:
            continue
        for me, them, span in ((id_a, id_b, span_a), (id_b, id_a, span_b)):
            mine = taxa_of[me]
            if mine in external or mine in exempt or span < MIN_COVERAGE * lengths[me]:
                continue
            if taxa_of[them] in exempt:
                if identity > best_out.get(me, (0.0, None))[0]:
                    best_out[me] = (identity, them)
            elif identity > best_in[me]:
                best_in[me] = identity
    for me, (identity, them) in best_out.items():
        if identity >= FOREIGN_IDENTITY and identity > best_in[me]:
            matches.append(
                (taxa_of[me], headers[me], identity, taxa_of[them], headers[them], best_in[me])
            )
    return gene_file, judged, matches


def _infer_in_clade(anchored_refs, unanchored_refs):
    """References more common among anchored contigs than unanchored ones."""
    anchored_total = sum(anchored_refs.values())
    unanchored_total = sum(unanchored_refs.values())
    if not anchored_total:
        return set()
    if not unanchored_total:
        return set(anchored_refs)
    return {
        ref
        for ref, count in anchored_refs.items()
        if count / anchored_total > unanchored_refs.get(ref, 0) / unanchored_total
    }


def _reference_rows(anchored_refs, unanchored_refs, in_clade):
    """One row per ortholog reference: how anchored and unanchored contigs use it."""
    anchored_total = sum(anchored_refs.values()) or 1
    unanchored_total = sum(unanchored_refs.values()) or 1
    rows = [
        {
            "reference": ref,
            "anchored_pct": round(100 * anchored_refs.get(ref, 0) / anchored_total, 2),
            "unanchored_pct": round(100 * unanchored_refs.get(ref, 0) / unanchored_total, 2),
            "in_clade": "yes" if ref in in_clade else "no",
        }
        for ref in set(anchored_refs) | set(unanchored_refs)
    ]
    rows.sort(key=lambda r: (r["in_clade"] != "yes", -r["anchored_pct"]))
    return rows


def _library_verdict(anchored_share, foreign_share, drop_below, mixed_above):
    """Classify a library from its anchored and foreign shares."""
    if anchored_share < drop_below:
        return VERDICT_DROP
    if foreign_share >= mixed_above:
        return VERDICT_MIXED
    return VERDICT_CLEAN


def _decide(anchored, in_clade_ref, verdict, drop_libraries=False):
    """Reason a contig is removed, or None when it stays."""
    if verdict == VERDICT_DROP and drop_libraries:
        return REASON_LIBRARY
    if anchored:
        return None
    if verdict != VERDICT_CLEAN:
        return REASON_UNANCHORED
    if not in_clade_ref:
        return REASON_OUT_OF_CLADE
    return None


def _summarise_libraries(gene_results, in_clade, drop_below, mixed_above, drop_libraries):
    """Return (library rows, verdicts, kicks by gene, removal log)."""
    stats = defaultdict(Counter)
    refs = defaultdict(Counter)
    loci = defaultdict(set)
    for gene_file, contigs, _present, _pairs in gene_results:
        for taxa, _header, anchored, ref, gc, bases in contigs:
            entry = stats[taxa]
            entry["contigs"] += 1
            entry["anchored"] += anchored
            entry["foreign"] += (not anchored) and ref not in in_clade
            entry["in_clade_ref"] += ref in in_clade
            entry["gc"] += gc
            entry["bases"] += bases
            refs[taxa][ref] += 1
            loci[taxa].add(gene_file)

    verdicts = {}
    for taxa, entry in stats.items():
        verdicts[taxa] = _library_verdict(
            entry["anchored"] / entry["contigs"],
            entry["foreign"] / entry["contigs"],
            drop_below,
            mixed_above,
        )

    kicks_by_gene = defaultdict(set)
    removed = []
    loci_after = defaultdict(set)
    for gene_file, contigs, _present, _pairs in gene_results:
        for taxa, header, anchored, ref, _gc, _bases in contigs:
            reason = _decide(anchored, ref in in_clade, verdicts[taxa], drop_libraries)
            if reason is None:
                loci_after[taxa].add(gene_file)
                continue
            kicks_by_gene[gene_file].add(header)
            stats[taxa]["removed"] += 1
            removed.append((gene_file, taxa, reason, header))

    rows = []
    for taxa in sorted(stats, key=lambda t: stats[t]["anchored"] / stats[t]["contigs"]):
        entry = stats[taxa]
        total = entry["contigs"]
        top_ref, top_count = refs[taxa].most_common(1)[0]
        rows.append(
            {
                "library": taxa,
                "verdict": verdicts[taxa],
                "contigs": total,
                "anchored_pct": round(100 * entry["anchored"] / total, 1),
                "foreign_pct": round(100 * entry["foreign"] / total, 1),
                "in_clade_ref_pct": round(100 * entry["in_clade_ref"] / total, 1),
                "top_reference": top_ref,
                "top_reference_pct": round(100 * top_count / total, 1),
                "gc3_pct": round(100 * entry["gc"] / entry["bases"], 1) if entry["bases"] else 0.0,
                "removed": entry["removed"],
                "loci_before": len(loci[taxa]),
                "loci_after": len(loci_after[taxa]),
            }
        )
    return rows, verdicts, kicks_by_gene, removed


def _pair_rows(gene_results, eligible, batch_map, group_data):
    """One row per eligible library pair with enough shared loci."""
    min_loci = max(MIN_ALIGNED_LOCI, MIN_PAIR_SHARE * len(gene_results))
    shared = Counter()
    identical = Counter()
    aligned = defaultdict(lambda: [0, 0.0])
    for _gene_file, _contigs, present, pairs in gene_results:
        shared.update(combinations(sorted(present & eligible), 2))
        for pair, (span, identity, same) in pairs.items():
            if pair[0] not in eligible or pair[1] not in eligible:
                continue
            identical[pair] += same
            if span:
                aligned[pair][0] += 1
                aligned[pair][1] += identity

    rows = []
    for pair, count in shared.items():
        loci, total_identity = aligned[pair]
        if count < min_loci or loci < MIN_ALIGNED_LOCI:
            continue
        group_a, group_b = group_data.get(pair[0]), group_data.get(pair[1])
        if group_a and group_a == group_b:
            continue
        rows.append(
            {
                "library_a": pair[0],
                "library_b": pair[1],
                "same_batch": "yes"
                if _batch_of(pair[0], batch_map) == _batch_of(pair[1], batch_map)
                else "no",
                "shared_loci": count,
                "identical_loci": identical[pair],
                "identical_pct": round(100 * identical[pair] / count, 2),
                "aligned_loci": loci,
                "identity_pct": round(total_identity / loci, 2),
            }
        )
    rows.sort(key=lambda r: -r["identical_pct"])
    return rows


def _batch_table(pair_rows, bins=BATCH_BINS):
    """Compare same-batch and different-batch pairs within identity bins."""
    ordered = sorted(pair_rows, key=lambda r: r["identity_pct"])
    if not ordered:
        return []
    size = max(1, -(-len(ordered) // bins))
    table = []
    for start in range(0, len(ordered), size):
        chunk = ordered[start : start + size]
        same = [r["identical_pct"] for r in chunk if r["same_batch"] == "yes"]
        different = [r["identical_pct"] for r in chunk if r["same_batch"] == "no"]
        row = {
            "identity_from": chunk[0]["identity_pct"],
            "identity_to": chunk[-1]["identity_pct"],
            "pairs_same_batch": len(same),
            "pairs_different_batch": len(different),
            "identical_pct_same_batch": round(statistics.median(same), 2) if same else "",
            "identical_pct_different_batch": round(statistics.median(different), 2) if different else "",
            "excess": "",
        }
        if same and different:
            row["excess"] = round(statistics.median(same) - statistics.median(different), 2)
        table.append(row)
    return table


def _write_csv(path, fields, rows, delimiter=","):
    with open(path, "w", newline="") as outfile:
        writer = csv.DictWriter(outfile, fieldnames=fields, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def _read_list(path):
    with open(path, encoding="utf-8-sig") as infile:
        return {line.strip() for line in infile if line.strip()}


def main(args):
    """Filter each input folder by clade membership and write the reports."""
    external = frozenset(_load_whitelist(args.whitelist))
    exempt = frozenset(_read_list(args.exempt)) if args.exempt else frozenset()
    if getattr(args, "foreign_match", False):
        if not exempt:
            print("--foreign-match needs --exempt: the out-of-clade taxa contigs are compared against.")
            return False
        return _foreign_main(args, external, exempt)
    if not external:
        print("decontam needs --whitelist: the reference taxa that anchor the clade.")
        return False
    taxonomy_data, group_data, batch_map, _generate = _load_taxonomy(args.names)
    given_refs = _read_list(args.in_clade_refs) if args.in_clade_refs else None
    drop_below = args.drop_below / 100
    mixed_above = args.mixed_above / 100

    # Scan and check every folder before rewriting any, so a folder with nothing
    # to anchor on leaves them all as they were.
    scanned = []
    for input_folder in args.INPUT:
        nt_input = os.path.join(input_folder, "nt")
        genes = [g for g in os.listdir(nt_input) if g.endswith((".fa", ".fa.gz"))]
        blast_db_path = os.path.join(input_folder, "blast_dbs")
        os.makedirs(blast_db_path, exist_ok=True)

        scan_jobs = [
            (gene, blast_db_path, nt_input, external, exempt, args.overwrite) for gene in genes
        ]
        if args.processes <= 1:
            gene_results = [scan_gene(*job) for job in scan_jobs]
        else:
            with Pool(args.processes) as pool:
                gene_results = pool.starmap(scan_gene, scan_jobs)

        anchored_refs, unanchored_refs = Counter(), Counter()
        for _gene_file, contigs, _present, _pairs in gene_results:
            for _taxa, _header, anchored, ref, _gc, _bases in contigs:
                (anchored_refs if anchored else unanchored_refs)[ref] += 1
        if not anchored_refs:
            print(f"{input_folder}: no contig matches a whitelisted taxon; nothing to anchor on.")
            return False
        scanned.append((input_folder, nt_input, genes, gene_results, anchored_refs, unanchored_refs))

    for input_folder, nt_input, genes, gene_results, anchored_refs, unanchored_refs in scanned:
        aa_input = os.path.join(input_folder, "aa")
        aa_align_input = os.path.join(input_folder, "align", "aa")
        nt_align_input = os.path.join(input_folder, "align", "nt")
        in_clade = given_refs if given_refs is not None else _infer_in_clade(anchored_refs, unanchored_refs)
        source = "given" if given_refs is not None else "inferred, set them with --in-clade-refs"
        print(f"In-clade references ({source}): {', '.join(sorted(in_clade)) or 'none'}")

        library_rows, verdicts, kicks_by_gene, removed = _summarise_libraries(
            gene_results, in_clade, drop_below, mixed_above, args.drop_libraries
        )
        for row in library_rows:
            row["name"] = taxonomy_data.get(row["library"], "")
            row["batch"] = _batch_of(row["library"], batch_map)

        eligible = {taxa for taxa, verdict in verdicts.items() if verdict == VERDICT_CLEAN}
        pair_rows = _pair_rows(gene_results, eligible, batch_map, group_data)
        batch_rows = _batch_table(pair_rows)

        nt_output, aa_output = _prepare_output_dirs(input_folder)
        apply_jobs = [
            (
                gene,
                kicks_by_gene.get(gene, frozenset()),
                nt_input,
                aa_input,
                aa_align_input,
                nt_align_input,
                nt_output,
                aa_output,
                args.compress,
            )
            for gene in genes
        ]
        if args.processes <= 1:
            for job in apply_jobs:
                apply_gene(*job)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(apply_gene, apply_jobs)

        _write_csv(os.path.join(input_folder, "decontam_libraries.csv"), LIBRARY_FIELDS, library_rows)
        _write_csv(
            os.path.join(input_folder, "decontam_references.csv"),
            REFERENCE_FIELDS,
            _reference_rows(anchored_refs, unanchored_refs, in_clade),
        )
        _write_csv(os.path.join(input_folder, "decontam_pairs.csv"), PAIR_FIELDS, pair_rows)
        _write_csv(os.path.join(input_folder, "decontam_batches.csv"), BATCH_FIELDS, batch_rows)
        with open(os.path.join(input_folder, "decontam_removed.tsv"), "w", newline="") as outfile:
            writer = csv.writer(outfile, delimiter="\t")
            writer.writerow(["gene", "library", "reason", "header"])
            writer.writerows(sorted(removed))
        with open(os.path.join(input_folder, "decontam_kick.txt"), "w") as outfile:
            for row in library_rows:
                if row["verdict"] == VERDICT_DROP:
                    outfile.write(f"{row['library']}\n")

        _summarise(library_rows, len(removed), pair_rows, batch_rows)

    return True


def _foreign_main(args, external, exempt):
    """Remove contigs that match an exempt taxon better than any in-clade one."""
    taxonomy_data, _group_data, batch_map, _generate = _load_taxonomy(args.names)
    for input_folder in args.INPUT:
        nt_input = os.path.join(input_folder, "nt")
        genes = [g for g in os.listdir(nt_input) if g.endswith((".fa", ".fa.gz"))]
        blast_db_path = os.path.join(input_folder, "blast_dbs")
        os.makedirs(blast_db_path, exist_ok=True)
        scan_jobs = [
            (gene, blast_db_path, nt_input, external, exempt, args.overwrite) for gene in genes
        ]
        if args.processes <= 1:
            gene_results = [scan_gene_foreign(*job) for job in scan_jobs]
        else:
            with Pool(args.processes) as pool:
                gene_results = pool.starmap(scan_gene_foreign, scan_jobs)

        contigs, foreign = Counter(), Counter()
        loci_before, loci_after = Counter(), Counter()
        donors = defaultdict(Counter)
        kicks_by_gene = defaultdict(set)
        match_rows = []
        for gene_file, judged, matches in gene_results:
            hit = Counter()
            for taxa, header, identity, donor, donor_header, best_in in matches:
                hit[taxa] += 1
                donors[taxa][donor] += 1
                kicks_by_gene[gene_file].add(header)
                match_rows.append(
                    (gene_file, taxa, REASON_FOREIGN, header, identity, donor, donor_header, best_in)
                )
            for taxa, count in judged.items():
                contigs[taxa] += count
                foreign[taxa] += hit[taxa]
                loci_before[taxa] += 1
                loci_after[taxa] += hit[taxa] < count

        library_rows = []
        for taxa in sorted(contigs, key=lambda t: -foreign[t] / contigs[t]):
            top_donor, top_count = donors[taxa].most_common(1)[0] if donors[taxa] else ("", 0)
            library_rows.append(
                {
                    "library": taxa,
                    "name": taxonomy_data.get(taxa, ""),
                    "batch": _batch_of(taxa, batch_map),
                    "contigs": contigs[taxa],
                    "foreign_contigs": foreign[taxa],
                    "foreign_pct": round(100 * foreign[taxa] / contigs[taxa], 2),
                    "top_donor": top_donor,
                    "top_donor_name": taxonomy_data.get(top_donor, ""),
                    "top_donor_pct": round(100 * top_count / foreign[taxa], 1) if foreign[taxa] else 0.0,
                    "loci_before": loci_before[taxa],
                    "loci_after": loci_after[taxa],
                }
            )

        nt_output, aa_output = _prepare_output_dirs(input_folder)
        apply_jobs = [
            (
                gene,
                kicks_by_gene.get(gene, frozenset()),
                nt_input,
                os.path.join(input_folder, "aa"),
                os.path.join(input_folder, "align", "aa"),
                os.path.join(input_folder, "align", "nt"),
                nt_output,
                aa_output,
                args.compress,
            )
            for gene in genes
        ]
        if args.processes <= 1:
            for job in apply_jobs:
                apply_gene(*job)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(apply_gene, apply_jobs)

        _write_csv(
            os.path.join(input_folder, "decontam_foreign_libraries.csv"),
            FOREIGN_LIBRARY_FIELDS,
            library_rows,
        )
        with open(
            os.path.join(input_folder, "decontam_foreign_matches.tsv"), "w", newline=""
        ) as outfile:
            writer = csv.writer(outfile, delimiter="\t")
            writer.writerow(
                ["gene", "library", "reason", "header", "identity", "donor", "donor_header", "best_in_clade_identity"]
            )
            writer.writerows(sorted(match_rows))

        total = sum(contigs.values())
        removed = sum(foreign.values())
        print(f"Libraries judged: {len(contigs)}; contigs {total}; removed {removed}")
        for row in library_rows[:20]:
            if not row["foreign_contigs"]:
                break
            print(
                f"   {row['foreign_pct']:6.2f}%  {row['foreign_contigs']:6d} of {row['contigs']:6d}  "
                f"{row['name'] or row['library']}  <-  {row['top_donor_name'] or row['top_donor']}"
            )
    return True


def _summarise(library_rows, removed, pair_rows, batch_rows):
    """Console summary: verdicts, what was removed, and the batch comparison."""
    counts = Counter(row["verdict"] for row in library_rows)
    total = sum(row["contigs"] for row in library_rows)
    print(
        f"Libraries: {len(library_rows)} "
        f"({counts[VERDICT_CLEAN]} clean, {counts[VERDICT_MIXED]} mixed, {counts[VERDICT_DROP]} drop); "
        f"contigs removed: {removed} of {total}"
    )
    for row in library_rows:
        if row["verdict"] != VERDICT_CLEAN:
            print(
                f"   {row['verdict']:5s} {row['anchored_pct']:5.1f}% anchored  "
                f"{row['foreign_pct']:5.1f}% foreign  top ref {row['top_reference']} "
                f"{row['top_reference_pct']:.0f}%  {row['name'] or row['library']}"
            )
    compared = [row for row in batch_rows if row["excess"] != ""]
    if not any(row["same_batch"] == "yes" for row in pair_rows):
        print("Batch comparison skipped: no two clean libraries share a batch (see --names).")
    elif compared:
        print("Identical contigs shared within a batch, over equally divergent pairs across batches:")
        for row in compared:
            print(
                f"   identity {row['identity_from']:.1f}-{row['identity_to']:.1f}%: "
                f"{row['identical_pct_same_batch']:.2f}% vs {row['identical_pct_different_batch']:.2f}% "
                f"({row['excess']:+.2f})"
            )


def _private_sites(sequence, columns, min_taxa=MIN_COLUMN_TAXA):
    """Return (comparable site count, private positions) against column tallies."""
    comparable = 0
    private = []
    for i, residue in enumerate(sequence):
        if residue in "-X?*":
            continue
        total, top, top_count = columns[i]
        if total < min_taxa:
            continue
        others_agree = top_count - (residue == top)
        if others_agree / (total - 1) < CONSERVED:
            continue
        comparable += 1
        if residue != top:
            private.append(i)
    return comparable, private


def _runs(positions):
    """Maximal groups of at least RUN_SITES positions with gaps of RUN_GAP or less."""
    runs = []
    current = []
    for position in positions:
        if current and position - current[-1] <= RUN_GAP:
            current.append(position)
            continue
        if len(current) >= RUN_SITES:
            runs.append(current)
        current = [position]
    if len(current) >= RUN_SITES:
        runs.append(current)
    return runs


def _clustered(positions):
    """How many positions sit within RUN_GAP of another."""
    return sum(
        1
        for i, position in enumerate(positions)
        if (i and position - positions[i - 1] <= RUN_GAP)
        or (i + 1 < len(positions) and positions[i + 1] - position <= RUN_GAP)
    )


def _taxon_of(header):
    parts = header.split("|")
    return parts[2] if len(parts) > 2 else header


@log_worker_errors
def scan_alignment(path):
    """Per-taxon private-difference tallies for one finalized AA alignment."""
    records = [(_taxon_of(header), seq) for header, seq in parse_fasta(path)]
    if not records:
        return {}
    length = len(records[0][1])
    # Rows are scored by column: none may be shorter than the first or carry residues past it.
    if any(len(seq) < length or seq[length:].strip("-X?*") for _taxon, seq in records):
        raise ValueError(
            f"{path}: rows differ in length, so it is not an alignment (finalize --strip-gaps output?)"
        )
    columns = []
    for i in range(length):
        tally = Counter(seq[i] for _taxon, seq in records if seq[i] not in "-X?*")
        if tally:
            top, top_count = tally.most_common(1)[0]
            columns.append((sum(tally.values()), top, top_count))
        else:
            columns.append((0, "", 0))
    min_taxa = max(MIN_COLUMN_FLOOR, min(MIN_COLUMN_TAXA, len(records) - 1))
    out = {}
    for taxon, seq in records:
        comparable, private = _private_sites(seq, columns, min_taxa)
        if comparable:
            out[taxon] = (comparable, private)
    return out


def _scan_rows(per_gene):
    """Aggregate per-gene tallies into one row per taxon, plus the run list."""
    totals = defaultdict(lambda: [0, 0, 0, 0, 0, set()])
    run_rows = []
    for gene, taxa in per_gene:
        for taxon, (comparable, private) in taxa.items():
            entry = totals[taxon]
            entry[0] += 1
            entry[1] += comparable
            entry[2] += len(private)
            entry[3] += _clustered(private)
            for run in _runs(private):
                entry[4] += 1
                entry[5].add(gene)
                run_rows.append((taxon, gene, run[0], run[-1], len(run)))

    rows = []
    for taxon, (genes, comparable, private, clustered, runs, run_genes) in totals.items():
        rate = private / comparable
        clustered_share = clustered / private if private else 0.0
        rows.append(
            {
                "taxon": taxon,
                "genes": genes,
                "comparable_sites": comparable,
                "private_sites": private,
                "private_pct": round(100 * rate, 2),
                "clustered_pct": round(100 * clustered_share, 1),
                "runs": runs,
                "genes_with_runs": len(run_genes),
                "flagged": "yes"
                if private >= SCAN_MIN_PRIVATE and clustered_share >= SCAN_CLUSTERED
                else "no",
            }
        )
    rows.sort(key=lambda r: (r["flagged"] != "yes", -r["clustered_pct"]))
    return rows, sorted(run_rows)


def scan_main(args):
    """Report taxa whose private differences cluster in a finalized alignment."""
    for input_folder in args.INPUT:
        aa_folder = os.path.join(input_folder, "Processed", "Target", "aa")
        if not os.path.isdir(aa_folder):
            print(f"{input_folder}: no Processed/Target/aa; run finalize first.")
            return False
        genes = sorted(g for g in os.listdir(aa_folder) if ".fa" in g)
        paths = [os.path.join(aa_folder, gene) for gene in genes]
        if args.processes <= 1:
            results = [scan_alignment(path) for path in paths]
        else:
            with Pool(args.processes) as pool:
                results = pool.map(scan_alignment, paths)

        rows, run_rows = _scan_rows(zip((g.split(".")[0] for g in genes), results))
        _write_csv(os.path.join(input_folder, "decontam_scan.csv"), SCAN_FIELDS, rows)
        with open(os.path.join(input_folder, "decontam_scan_runs.tsv"), "w", newline="") as outfile:
            writer = csv.writer(outfile, delimiter="\t")
            writer.writerow(["taxon", "gene", "first_column", "last_column", "private_sites"])
            writer.writerows(run_rows)

        flagged = [row for row in rows if row["flagged"] == "yes"]
        print(f"Taxa scanned: {len(rows)}; flagged: {len(flagged)}")
        for row in flagged:
            print(
                f"   {row['private_pct']:5.2f}% private, {row['clustered_pct']:.0f}% clustered, "
                f"{row['runs']} runs in {row['genes_with_runs']} genes  {row['taxon']}"
            )
    return True

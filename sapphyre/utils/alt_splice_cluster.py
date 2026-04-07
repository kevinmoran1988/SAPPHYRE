"""Two-pass alt-splice clustering.

Pass 1: directional_cluster.cluster_ids (unchanged, imported directly).
Pass 2: For each module-only cluster, find the closest same-strand
        donor cluster that has module + scaffolds. Pair the module
        with the donor's scaffolds to create a new alt-splice cluster.
"""

from __future__ import annotations

from . import directional_cluster as _dc

# The env-var swap in directional_cluster replaces cluster_ids with ours,
# causing infinite recursion. Grab the original function object by
# checking its source file.
_original_cluster_ids = None
for _name, _obj in vars(_dc).items():
    if (callable(_obj) and hasattr(_obj, '__code__')
            and _obj.__code__.co_filename.endswith('directional_cluster.py')
            and getattr(_obj, '__qualname__', '') == 'cluster_ids'):
        _original_cluster_ids = _obj
        break
if _original_cluster_ids is None:
    _original_cluster_ids = _dc.cluster_ids

# Re-export everything genome_resolve.py needs.
ClusterRec = _dc.ClusterRec
determine_direction = _dc.determine_direction
quick_rec = _dc.quick_rec
node_to_components = _dc.node_to_components
node_to_ids = _dc.node_to_ids
get_min_distance = _dc.get_min_distance

_alt_splice_debug = False
_alt_splice_log_dir = None


def enable_alt_splice_debug(log_dir=None):
    """Enable alt-splice debug logging. Called when args.debug is set."""
    global _alt_splice_debug, _alt_splice_log_dir
    _alt_splice_debug = True
    _alt_splice_log_dir = log_dir


def _open_log(gene):
    if not _alt_splice_debug:
        return None
    if _alt_splice_log_dir:
        import os
        os.makedirs(_alt_splice_log_dir, exist_ok=True)
        return open(os.path.join(_alt_splice_log_dir, f"alt_splice_{gene}.log"), "w")
    return None


def _log(fh, msg):
    if fh is not None:
        fh.write(msg + "\n")


# ---------------------------------------------------------------------------
# Pass 2 helpers
# ---------------------------------------------------------------------------

def _check_monotonicity(cand_rec, scaff_mems, module_strand):
    """Return the subset of scaff_mems that maintain monotonic column
    progression relative to the candidate module.

    The invariant exploited by Pass 1 is that within a single gene
    copy, genomic position and protein-model (MSA column) position are
    monotonically related.  On plus-strand genes the relationship is
    co-directional: higher genomic position => higher MSA column.  On
    minus-strand genes it is anti-directional: higher genomic position
    => *lower* MSA column, because the gene is transcribed upstream
    relative to the reference assembly.

    Each scaffold is checked pairwise against the candidate module.
    The scaffold's genomic position relative to the module must be
    consistent with its MSA column position relative to the module
    under the strand-appropriate monotonic relationship.  Scaffolds
    that violate this are excluded.
    """
    if not scaff_mems:
        return []

    if cand_rec.genomic_start is None:
        # Cannot verify without a genomic anchor; keep all.
        return list(scaff_mems)

    kept = []
    for s in scaff_mems:
        if s.genomic_start is None:
            # No genomic coordinate to check; keep it (other
            # filters already validated it).
            kept.append(s)
            continue

        # Determine genomic relationship.
        scaff_is_higher_gpos = s.genomic_start > cand_rec.genomic_start
        scaff_is_lower_gpos = s.genomic_start < cand_rec.genomic_start
        if not scaff_is_higher_gpos and not scaff_is_lower_gpos:
            # Same genomic position; cannot determine ordering.
            # Use determine_direction on MSA coords as a fallback.
            d = determine_direction(
                s.start, s.end,
                cand_rec.start, cand_rec.end,
                "reverse" if module_strand == "-" else "forward",
            )
            if d is not None:
                kept.append(s)
            continue

        # Determine MSA column relationship using the non-gap data
        # column ranges.  Use the median data column as a robust
        # position estimate (avoids sensitivity to ragged edges).
        if not s.seq_data_coords or not cand_rec.seq_data_coords:
            kept.append(s)
            continue

        s_cols = sorted(s.seq_data_coords)
        m_cols = sorted(cand_rec.seq_data_coords)
        s_median = s_cols[len(s_cols) // 2]
        m_median = m_cols[len(m_cols) // 2]

        # On plus strand:
        #   higher gpos => must have higher (or equal) MSA columns
        #   lower gpos  => must have lower (or equal) MSA columns
        # On minus strand (transcription runs upstream):
        #   higher gpos => must have LOWER (or equal) MSA columns
        #   lower gpos  => must have HIGHER (or equal) MSA columns
        if module_strand == "+":
            if scaff_is_higher_gpos and s_median < m_median:
                # Scaffold is genomically downstream but covers
                # earlier protein-model columns: violates monotonicity.
                continue
            if scaff_is_lower_gpos and s_median > m_median:
                # Scaffold is genomically upstream but covers later
                # protein-model columns: violates monotonicity.
                continue
        else:  # minus strand
            if scaff_is_higher_gpos and s_median > m_median:
                # Scaffold is at higher gpos (genomically upstream
                # on minus strand = earlier in transcription = more
                # N-terminal), but its MSA columns are HIGHER
                # (more C-terminal): violates monotonicity.
                continue
            if scaff_is_lower_gpos and s_median < m_median:
                # Scaffold is at lower gpos (genomically downstream
                # on minus strand = later in transcription = more
                # C-terminal), but its MSA columns are LOWER
                # (more N-terminal): violates monotonicity.
                continue

        kept.append(s)

    return kept


def _find_best_donor(cand_rec, cand_ids, cand_cov, module_strand,
                     donors, info, ref_coords, median_ref_length,
                     max_id_distance, cand_parents, wall_positions=None):
    """Find the closest same-strand donor for a candidate module.

    Returns (best_donor, best_scaff_nodes, best_scaff_members, best_cov)
    or (None, None, None, 0.0) if no suitable donor is found.
    """
    best_dist = float("inf")
    best_donor = None
    best_scaff_nodes = None
    best_scaff_members = None
    best_cov = 0.0

    for di in donors:
        members_d, ids_d, coords_d, largest_d, scaffolds_d, _ = info[di]

        # Same strand.
        if not any(s.strand == module_strand for s in scaffolds_d):
            continue

        # ID distance.
        dist = get_min_distance(cand_ids, ids_d)
        if dist > max_id_distance:
            continue

        # Same parent.
        if not (cand_parents & {m.parent for m in members_d}):
            continue

        # Module overlap (only for donors that have a module).
        # Scaffold-only donors skip this check since they have no
        # module to compare against.
        is_module_d = info[di][5]
        if is_module_d:
            ov = len(cand_rec.seq_data_coords & largest_d.seq_data_coords)
            mod_ov = ov / max(1, min(len(cand_rec.seq_data_coords),
                                     len(largest_d.seq_data_coords)))
            if mod_ov < 0.50:
                continue

        # Collect same-strand scaffolds from donor, excluding any that
        # overlap significantly with the candidate module (those are
        # alternate modules from the candidate's perspective, not
        # complementary scaffolds).
        scaff_mems = []
        for s in scaffolds_d:
            if s.strand != module_strand:
                continue
            s_ov = len(s.seq_data_coords & cand_rec.seq_data_coords)
            s_frac = s_ov / max(1, len(s.seq_data_coords))
            if s_frac >= 0.50:
                continue
            scaff_mems.append(s)

        if not scaff_mems:
            continue

        # ---- Wall enforcement (per-scaffold) ----
        # Exclude scaffolds where a wall from another gene family
        # intervenes between the candidate module and the scaffold,
        # mirroring the hard-break logic in Pass 1.
        if wall_positions and cand_rec.genomic_start is not None:
            strand_walls = wall_positions.get(cand_rec.parent, {}).get(module_strand, [])
            if strand_walls:
                wall_ok = []
                for s in scaff_mems:
                    if s.genomic_start is None:
                        wall_ok.append(s)
                        continue
                    if s.parent != cand_rec.parent:
                        # Different contig; wall map does not apply.
                        wall_ok.append(s)
                        continue
                    if _dc._has_wall_between(strand_walls,
                                             cand_rec.genomic_start,
                                             s.genomic_start):
                        continue  # wall intervenes, reject scaffold
                    wall_ok.append(s)
                scaff_mems = wall_ok

            if not scaff_mems:
                continue

        # ---- Monotonicity enforcement ----
        # Verify that each scaffold, when placed in genomic order
        # with the candidate module, maintains monotonic progression
        # through the protein model. This is the same constraint
        # Pass 1 enforces via determine_direction during its
        # incremental walk. Scaffolds that break it are excluded.
        scaff_mems = _check_monotonicity(cand_rec, scaff_mems, module_strand)

        if not scaff_mems:
            continue

        scaff_nodes = {s.node for s in scaff_mems}
        scaff_coords = set()
        for s in scaff_mems:
            scaff_coords.update(s.seq_data_coords)

        # Genomic direction: scaffolds must be in the correct reading
        # direction from the candidate module.
        # Minus strand: scaffolds at lower gpos than module.
        # Plus strand: scaffolds at higher gpos than module.
        if cand_rec.genomic_start is not None:
            scaff_gpos = [s.genomic_start for s in scaff_mems
                          if s.genomic_start is not None]
            if scaff_gpos:
                avg_scaff_gpos = sum(scaff_gpos) / len(scaff_gpos)
                cand_gpos = cand_rec.genomic_start
                if module_strand == "-" and avg_scaff_gpos > cand_gpos:
                    continue
                if module_strand == "+" and avg_scaff_gpos < cand_gpos:
                    continue

        # Module vs scaffolds complementary (low overlap).
        ms_ov = len(cand_rec.seq_data_coords & scaff_coords)
        ms_frac = ms_ov / max(1, min(len(cand_rec.seq_data_coords),
                                     len(scaff_coords)))
        if ms_frac >= 0.50:
            continue

        # Coverage improvement.
        combined = set(cand_rec.seq_data_coords) | scaff_coords
        combined_cov = len(combined & ref_coords) / median_ref_length
        if combined_cov <= cand_cov:
            continue

        if dist < best_dist:
            best_dist = dist
            best_donor = di
            best_scaff_nodes = scaff_nodes
            best_scaff_members = scaff_mems
            best_cov = combined_cov

    return best_donor, best_scaff_nodes, best_scaff_members, best_cov


# ---------------------------------------------------------------------------
# Pass 2
# ---------------------------------------------------------------------------

def _pass2(p1_clusters, p1_csv, p1_kicks, node_to_rec, ref_coords,
           median_ref_length, max_id_distance, gene, fh,
           wall_positions=None):
    """Find alt-splice modules and pair them with donor scaffolds.

    Considers both Pass 1 cluster modules AND kicked module-sized nodes.

    Returns (alt_clusters, alt_csv, merged_indices).
      alt_clusters: list of (node_set, id_range, coverage) tuples.
      alt_csv: list of CSV strings for the new clusters.
      merged_indices: set of Pass 1 cluster indices that were consumed.
    """
    large_thresh = median_ref_length * 0.40
    alt_clusters = []
    alt_csv = []
    merged_indices = set()

    # Build per-cluster info.
    info = []
    for ci, (nodes, id_range, cov) in enumerate(p1_clusters):
        members = [node_to_rec[n] for n in nodes if n in node_to_rec]
        if not members:
            info.append(None)
            continue
        all_ids = set()
        all_coords = set()
        for m in members:
            all_ids.update(m.ids)
            all_coords.update(m.seq_data_coords)

        largest = max(members, key=lambda m: len(m.seq_data_coords))
        is_module = len(largest.seq_data_coords) >= large_thresh

        scaffolds = []
        if len(members) > 1:
            for m in members:
                if m is largest:
                    continue
                ov = len(m.seq_data_coords & largest.seq_data_coords)
                if ov / max(1, len(m.seq_data_coords)) < 0.70:
                    scaffolds.append(m)

            # For non-module clusters, all members could be scaffolds.
            # Treat the smallest-overlap members as scaffolds if they
            # are complementary to each other.
            if not is_module and not scaffolds:
                # All members are sub-module-sized. Any member that
                # doesn't heavily overlap the largest is a scaffold.
                for m in members:
                    if m is largest:
                        continue
                    scaffolds.append(m)

        info.append((members, all_ids, all_coords, largest, scaffolds, is_module))

    # Identify pseudogenic clusters from Pass 1 CSV.
    pseudo_indices = set()
    if p1_csv:
        for line in p1_csv:
            fields = line.split(",")
            if len(fields) >= 8 and fields[7].strip() == "Pseudogenic":
                try:
                    pseudo_indices.add(int(fields[1]))
                except ValueError:
                    pass

    # Donors: clusters with scaffolds (module+scaffold or scaffold-only).
    # Pseudogenic clusters are allowed as donors because the scaffolds
    # themselves are valid; the pseudogenic tag comes from the module pair.
    # _find_best_donor only borrows scaffold members, not the module.
    donors = [ci for ci in range(len(p1_clusters))
              if info[ci] is not None and info[ci][4]]

    _log(fh, f"[{gene}] PASS2 donors={len(donors)}")

    # Build unified candidate list from both Pass 1 clusters and kicked nodes.
    candidates = []

    # From Pass 1 clusters: module-only clusters (not pseudogenic).
    # Clusters that already have scaffolds are complete genes, not
    # alt-splice candidates -- leave them alone.
    for ci in range(len(p1_clusters)):
        if info[ci] is None or ci in pseudo_indices:
            continue
        members_i, ids_i, coords_i, largest_i, scaffolds_i, is_module_i = info[ci]
        if not is_module_i or scaffolds_i:
            continue
        candidates.append({
            "source": "cluster",
            "cluster_idx": ci,
            "rec": largest_i,
            "ids": set(largest_i.ids),
            "cov": p1_clusters[ci][2],
            "parents": {m.parent for m in members_i},
            "exclude_donor": ci,
        })

    # From kicked nodes: singletons that are module-sized.
    for kicked_node in p1_kicks:
        rec = node_to_rec.get(kicked_node)
        if rec is None or len(rec.seq_data_coords) < large_thresh:
            continue
        candidates.append({
            "source": "kicked",
            "cluster_idx": None,
            "rec": rec,
            "ids": set(rec.ids),
            "cov": len(rec.seq_data_coords & ref_coords) / median_ref_length,
            "parents": {rec.parent},
            "exclude_donor": None,
        })

    # Match each candidate to its best donor.
    # Track per-donor isoform count for _N suffix indexing.
    donor_iso_count = {}

    for cand in candidates:
        rec = cand["rec"]
        eligible_donors = [di for di in donors if di != cand["exclude_donor"]]

        best_donor, best_scaff_nodes, best_scaff_members, best_cov = (
            _find_best_donor(
                rec, cand["ids"], cand["cov"], rec.strand,
                eligible_donors, info, ref_coords, median_ref_length,
                max_id_distance, cand["parents"],
                wall_positions=wall_positions,
            )
        )

        if best_donor is None:
            continue

        # Create merged cluster.
        new_nodes = {rec.node} | best_scaff_nodes
        new_ids = set(rec.ids)
        for s in best_scaff_members:
            new_ids.update(s.ids)

        alt_clusters.append((
            new_nodes,
            (min(new_ids), max(new_ids)),
            best_cov,
        ))

        if cand["source"] == "cluster":
            merged_indices.add(cand["cluster_idx"])

        # Build the isoform index: donor's cluster index + _N suffix.
        if best_donor not in donor_iso_count:
            donor_iso_count[best_donor] = 1
        iso_num = donor_iso_count[best_donor]
        donor_iso_count[best_donor] += 1
        iso_index = f"{best_donor}_{iso_num}"

        node_names = sorted(n.removeprefix("NODE_") for n in new_nodes)
        alt_csv.append(
            f"{gene},{iso_index},{1 + len(best_scaff_members)},"
            f"{best_cov},0,0.0,{'; '.join(node_names)},,N-terminal"
        )

        label = rec.node
        if cand["source"] == "kicked":
            label += " (kicked)"
        _log(fh, f"[{gene}] ALT_SPLICE {label} + scaffolds "
                  f"from cluster[{best_donor}] cov={best_cov:.3f} "
                  f"iso={iso_index}")

    return alt_clusters, alt_csv, merged_indices


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def cluster_ids(
    gene,
    ids,
    max_id_distance,
    max_gap,
    ref_coords,
    median_ref_length,
    output_csv=False,
    **kwargs,
):
    """Two-pass clustering with alt-splice detection.

    All keyword arguments (req_seq_coverage, forced_pairs,
    max_candidate_overlap, min_new_fraction, min_new_coverage,
    fragment_ratio, wall_positions) are forwarded to
    directional_cluster.cluster_ids, which owns their defaults.
    """
    fh = _open_log(gene)
    ref_coords_set = (frozenset(ref_coords)
                      if not isinstance(ref_coords, frozenset) else ref_coords)

    _log(fh, f"[{gene}] records={len(ids)}")

    # Pass 1: original directional_cluster.
    p1_result = _original_cluster_ids(
        gene, ids, max_id_distance, max_gap, ref_coords,
        median_ref_length, output_csv=True,
        **kwargs,
    )
    p1_clusters, p1_kicks, p1_csv, p1_cassette_groups = p1_result

    _log(fh, f"[{gene}] PASS1 clusters={len(p1_clusters)} kicks={len(p1_kicks)}")

    # Pass 2: alt-splice merge.
    node_to_rec = {r.node: r for r in ids}

    alt_clusters, alt_csv, merged_indices = _pass2(
        p1_clusters, p1_csv, p1_kicks, node_to_rec, ref_coords_set,
        median_ref_length, max_id_distance, gene, fh,
        wall_positions=kwargs.get("wall_positions"))

    # Remove merged singletons from Pass 1.
    if merged_indices:
        remove_prefixes = {f"{gene},{ci}," for ci in merged_indices}
        kept_clusters = [c for i, c in enumerate(p1_clusters)
                         if i not in merged_indices]
        kept_csv = [line for line in (p1_csv or [])
                    if not any(line.startswith(p) for p in remove_prefixes)]
    else:
        kept_clusters = p1_clusters
        kept_csv = p1_csv or []

    all_clusters = kept_clusters + alt_clusters
    all_csv = kept_csv + alt_csv

    # Sort CSV so isoform rows (5_1, 5_2) follow their base row (5).
    def _csv_sort_key(line):
        idx = line.split(",")[1]
        parts = idx.split("_", 1)
        try:
            base = int(parts[0])
        except ValueError:
            base = 0
        sub = int(parts[1]) if len(parts) > 1 else -1
        return (base, sub)

    all_csv.sort(key=_csv_sort_key)

    # Renumber base indices sequentially to close gaps left by
    # merged clusters. E.g. 0, 0_1, 2, 3 -> 0, 0_1, 1, 2.
    old_to_new = {}
    new_base = 0
    renumbered = []
    for line in all_csv:
        fields = line.split(",")
        idx = fields[1]
        parts = idx.split("_", 1)
        old_base = parts[0]

        if old_base not in old_to_new:
            old_to_new[old_base] = str(new_base)
            new_base += 1

        if len(parts) > 1:
            fields[1] = f"{old_to_new[old_base]}_{parts[1]}"
        else:
            fields[1] = old_to_new[old_base]

        renumbered.append(",".join(fields))

    all_csv = renumbered

    _log(fh, f"[{gene}] PASS2 alt_splice={len(alt_clusters)} "
              f"merged_out={len(merged_indices)}")
    _log(fh, f"[{gene}] FINAL clusters={len(all_clusters)} "
              f"kicks={len(p1_kicks)}")

    if fh:
        fh.close()

    if output_csv:
        return all_clusters, p1_kicks, all_csv, p1_cassette_groups
    return all_clusters, p1_kicks, None, p1_cassette_groups

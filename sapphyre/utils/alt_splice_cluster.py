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

WRITE_DEBUG_LOGS = True


def _open_log(gene):
    if not WRITE_DEBUG_LOGS:
        return None
    return open(f"{gene}.log", "w")


def _log(fh, msg):
    if fh is not None:
        fh.write(msg + "\n")


# ---------------------------------------------------------------------------
# Pass 2
# ---------------------------------------------------------------------------

def _pass2(p1_clusters, p1_csv, node_to_rec, ref_coords,
           median_ref_length, max_id_distance, gene, fh):
    """Find alt-splice modules and pair them with donor scaffolds.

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
        if is_module and len(members) > 1:
            for m in members:
                if m is largest:
                    continue
                ov = len(m.seq_data_coords & largest.seq_data_coords)
                if ov / max(1, len(m.seq_data_coords)) < 0.70:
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

    # Donors: clusters with module + scaffolds, excluding pseudogenic.
    donors = [ci for ci in range(len(p1_clusters))
              if info[ci] is not None and info[ci][5] and info[ci][4]
              and ci not in pseudo_indices]

    _log(fh, f"[{gene}] PASS2 donors={len(donors)}")

    cluster_index = len(p1_clusters)

    for ci in range(len(p1_clusters)):
        if info[ci] is None:
            continue
        if ci in pseudo_indices:
            continue
        nodes_i, _, cov_i = p1_clusters[ci]
        members_i, ids_i, coords_i, largest_i, scaffolds_i, is_module_i = info[ci]

        if not is_module_i:
            continue

        module_strand = largest_i.strand

        # Find closest same-strand donor.
        best_dist = float("inf")
        best_donor = None
        best_scaff_nodes = None
        best_scaff_members = None
        best_cov = 0.0

        for di in donors:
            if di == ci:
                continue
            members_d, ids_d, coords_d, largest_d, scaffolds_d, _ = info[di]

            # Same strand.
            if not any(s.strand == module_strand for s in scaffolds_d):
                continue

            # ID distance.
            dist = get_min_distance(ids_i, ids_d)
            if dist > max_id_distance:
                continue

            # Same parent.
            if not ({m.parent for m in members_i} & {m.parent for m in members_d}):
                continue

            # Module overlap.
            ov = len(largest_i.seq_data_coords & largest_d.seq_data_coords)
            mod_ov = ov / max(1, min(len(largest_i.seq_data_coords),
                                     len(largest_d.seq_data_coords)))
            if mod_ov < 0.50:
                continue

            # Collect same-strand scaffolds from donor.
            scaff_nodes = set()
            scaff_coords = set()
            scaff_mems = []
            for s in scaffolds_d:
                if s.strand == module_strand:
                    scaff_nodes.add(s.node)
                    scaff_coords.update(s.seq_data_coords)
                    scaff_mems.append(s)

            if not scaff_nodes:
                continue

            # Module vs scaffolds complementary.
            # Also check genomic direction: scaffolds must be in the
            # correct reading direction from the candidate module.
            # Minus strand: scaffolds at lower gpos than module.
            # Plus strand: scaffolds at higher gpos than module.
            if largest_i.genomic_start is not None:
                scaff_gpos = [s.genomic_start for s in scaff_mems
                              if s.genomic_start is not None]
                if scaff_gpos:
                    avg_scaff_gpos = sum(scaff_gpos) / len(scaff_gpos)
                    cand_gpos = largest_i.genomic_start
                    if module_strand == "-":
                        # Minus: scaffolds should be at lower gpos.
                        if avg_scaff_gpos > cand_gpos:
                            continue
                    else:
                        # Plus: scaffolds should be at higher gpos.
                        if avg_scaff_gpos < cand_gpos:
                            continue

            ms_ov = len(largest_i.seq_data_coords & scaff_coords)
            ms_frac = ms_ov / max(1, min(len(largest_i.seq_data_coords),
                                         len(scaff_coords)))
            if ms_frac >= 0.50:
                continue

            combined = set(largest_i.seq_data_coords) | scaff_coords
            combined_cov = len(combined & ref_coords) / median_ref_length
            if combined_cov <= cov_i + 0.10:
                continue

            if dist < best_dist:
                best_dist = dist
                best_donor = di
                best_scaff_nodes = scaff_nodes
                best_scaff_members = scaff_mems
                best_cov = combined_cov

        if best_donor is None:
            continue

        # Create merged cluster.
        new_nodes = {largest_i.node} | best_scaff_nodes
        new_ids = set(largest_i.ids)
        for s in best_scaff_members:
            new_ids.update(s.ids)

        alt_clusters.append((
            new_nodes,
            (min(new_ids), max(new_ids)),
            best_cov,
        ))
        merged_indices.add(ci)

        node_names = sorted(n.removeprefix("NODE_") for n in new_nodes)
        alt_csv.append(
            f"{gene},{cluster_index},{1 + len(best_scaff_members)},"
            f"{best_cov},0,0.0,{'; '.join(node_names)},"
        )

        _log(fh, f"[{gene}] ALT_SPLICE {largest_i.node} + scaffolds "
                  f"from cluster[{best_donor}] cov={best_cov:.3f}")
        cluster_index += 1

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
    req_seq_coverage=0.5,
    forced_pairs=None,
    max_candidate_overlap=0.50,
    min_new_fraction=0.20,
    min_new_coverage=0.03,
    fragment_ratio=0.90,
    wall_positions=None,
):
    """Two-pass clustering with alt-splice detection."""
    fh = _open_log(gene)
    ref_coords_set = (frozenset(ref_coords)
                      if not isinstance(ref_coords, frozenset) else ref_coords)

    _log(fh, f"[{gene}] records={len(ids)}")

    # Pass 1: original directional_cluster.
    p1_result = _original_cluster_ids(
        gene, ids, max_id_distance, max_gap, ref_coords,
        median_ref_length, output_csv=True,
        req_seq_coverage=req_seq_coverage,
        forced_pairs=forced_pairs,
        max_candidate_overlap=max_candidate_overlap,
        min_new_fraction=min_new_fraction,
        min_new_coverage=min_new_coverage,
        fragment_ratio=fragment_ratio,
        wall_positions=wall_positions,
    )
    p1_clusters, p1_kicks, p1_csv = p1_result

    _log(fh, f"[{gene}] PASS1 clusters={len(p1_clusters)} kicks={len(p1_kicks)}")

    # Pass 2: alt-splice merge.
    node_to_rec = {r.node: r for r in ids}

    alt_clusters, alt_csv, merged_indices = _pass2(
        p1_clusters, p1_csv, node_to_rec, ref_coords_set,
        median_ref_length, max_id_distance, gene, fh)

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

    _log(fh, f"[{gene}] PASS2 alt_splice={len(alt_clusters)} "
              f"merged_out={len(merged_indices)}")
    _log(fh, f"[{gene}] FINAL clusters={len(all_clusters)} "
              f"kicks={len(p1_kicks)}")

    if fh:
        fh.close()

    if output_csv:
        return all_clusters, p1_kicks, all_csv
    return all_clusters, p1_kicks, None

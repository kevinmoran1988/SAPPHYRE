"""Two-pass alt-splice clustering.

Pass 1: directional_cluster.cluster_ids (unchanged, imported directly).
Pass 2: For each module-only cluster, find the closest same-strand
        donor cluster that has module + scaffolds. Pair the module
        with the donor's scaffolds to create a new alt-splice cluster.
"""

from __future__ import annotations

from collections import namedtuple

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

# Per-cluster info computed once and reused by donor/candidate logic.
ClusterInfo = namedtuple(
    "ClusterInfo", "members ids coords largest scaffolds is_module")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _make_synthetic_rec(members, largest):
    """Collapse *members* into one synthetic ClusterRec.

    The returned record has ``seq_data_coords`` equal to the union of
    all members, so that it represents the full module region as a
    single block.  ``genomic_start`` is chosen from the member closest
    to where scaffolds would sit (lowest gpos on minus strand, highest
    on plus strand) so that direction and monotonicity checks work.
    """
    union_coords = set().union(*(m.seq_data_coords for m in members))
    strand = largest.strand
    gpos_members = [m for m in members if m.genomic_start is not None]
    if gpos_members:
        pick = min if strand == "-" else max
        genomic_start = pick(m.genomic_start for m in gpos_members)
    else:
        genomic_start = largest.genomic_start

    start = min(union_coords) if union_coords else 0
    end = (max(union_coords) + 1) if union_coords else 0

    return ClusterRec(
        largest.header, largest.node, largest.seq, start, end,
        genomic_start, largest.parent, union_coords, strand,
    )


def _median_col(coords):
    """Return the median column index from a non-empty set of ints."""
    s = sorted(coords)
    return s[len(s) // 2]


def _format_csv_row(gene, index, count, cov, nodes, tag="", label=""):
    """
    Format a single CSV row."""
    node_str = "; ".join(sorted(n for n in nodes))
    return f"{gene},{index},{count},{cov},0,0.0,{node_str},{tag},{label}"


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
        return open(os.path.join(_alt_splice_log_dir,
                                 f"alt_splice_{gene}.log"), "w")
    return None


def _log(fh, msg):
    if fh is not None:
        fh.write(msg + "\n")


# Debug helper that writes to the same log file when debug is enabled.
_dbg_fh = None

def _dbg_ci(fmt, *args):
    """Cluster-info level debug. Written to alt-splice log."""
    if _dbg_fh is not None:
        _dbg_fh.write((fmt % args) + "\n")

def _dbg(fmt, *args):
    """General pass-2 debug. Written to alt-splice log."""
    if _dbg_fh is not None:
        _dbg_fh.write((fmt % args) + "\n")


# ---------------------------------------------------------------------------
# Pass 2 helpers
# ---------------------------------------------------------------------------

def _check_monotonicity(cand_rec, scaff_mems, module_strand):
    """Return the subset of *scaff_mems* whose genomic-to-MSA-column
    relationship is consistent with *module_strand*.

    On plus-strand genes, higher gpos must correspond to higher MSA
    columns.  On minus-strand genes the relationship is inverted.
    Each scaffold is checked pairwise against the candidate module.
    """
    if not scaff_mems or cand_rec.genomic_start is None:
        return list(scaff_mems)
    if not cand_rec.seq_data_coords:
        return list(scaff_mems)

    m_median = _median_col(cand_rec.seq_data_coords)
    sign = -1 if module_strand == "-" else 1

    kept = []
    for s in scaff_mems:
        if s.genomic_start is None or not s.seq_data_coords:
            kept.append(s)
            continue

        gpos_delta = s.genomic_start - cand_rec.genomic_start
        if gpos_delta == 0:
            d = determine_direction(
                s.start, s.end,
                cand_rec.start, cand_rec.end,
                "reverse" if module_strand == "-" else "forward",
            )
            if d is not None:
                kept.append(s)
            continue

        col_delta = _median_col(s.seq_data_coords) - m_median
        # After sign-flip, both deltas should agree in direction.
        if (sign * gpos_delta) * col_delta < 0:
            continue

        kept.append(s)

    return kept


def _no_wall(s, cand_gpos, cand_parent, strand_walls):
    """Return True if no wall intervenes between candidate and scaffold."""
    if s.genomic_start is None or s.parent != cand_parent:
        return True
    return not _dc._has_wall_between(
        strand_walls, cand_gpos, s.genomic_start)


def _find_best_donor(cand_rec, cand_ids, cand_cov, module_strand,
                     donors, info, ref_coords, median_ref_length,
                     max_id_distance, cand_parents, wall_positions=None,
                     is_kicked=False):
    """Find the closest same-strand donor for a candidate module.

    Returns (best_donor, best_scaff_nodes, best_scaff_members, best_cov)
    or (None, None, None, 0.0) if no suitable donor is found.

    When *is_kicked* is True, the candidate is restricted to its
    nearest eligible donor.  If that donor fails any downstream check,
    the search returns no match rather than falling through to a more
    distant donor.
    """
    best_dist = float("inf")
    best_donor = None
    best_scaff_nodes = None
    best_scaff_members = None
    best_cov = 0.0
    nearest_eligible_dist = float("inf") if is_kicked else None

    cand_coords = cand_rec.seq_data_coords
    cand_gpos = cand_rec.genomic_start

    for di in donors:
        ci = info[di]

        # Same strand.
        if not any(s.strand == module_strand for s in ci.scaffolds):
            _dbg("    donor[%d] SKIP wrong strand", di)
            continue

        # ID distance.
        dist = get_min_distance(cand_ids, ci.ids)
        if dist > max_id_distance:
            _dbg("    donor[%d] SKIP id_dist=%d > max=%d", di, dist,
                 max_id_distance)
            continue

        # Same parent.
        if not (cand_parents & {m.parent for m in ci.members}):
            _dbg("    donor[%d] SKIP no shared parent", di)
            continue

        # Track nearest eligible donor for kicked fragment guard.
        if nearest_eligible_dist is not None and dist < nearest_eligible_dist:
            nearest_eligible_dist = dist

        # Module overlap (only for donors that have a module).
        if ci.is_module:
            ov = len(cand_coords & ci.largest.seq_data_coords)
            denom = min(len(cand_coords), len(ci.largest.seq_data_coords))
            if ov / max(1, denom) < 0.50:
                _dbg("    donor[%d] SKIP module_overlap=%.3f < 0.50",
                     di, ov / max(1, denom))
                continue

        # Collect same-strand scaffolds, excluding any that overlap
        # significantly with the candidate module.
        scaff_mems = [
            s for s in ci.scaffolds
            if s.strand == module_strand
            and len(s.seq_data_coords & cand_coords)
                / max(1, len(s.seq_data_coords)) < 0.50
        ]
        if not scaff_mems:
            _dbg("    donor[%d] SKIP no non-overlapping scaffolds", di)
            continue

        # Wall enforcement (per-scaffold).
        if wall_positions and cand_gpos is not None:
            strand_walls = wall_positions.get(
                cand_rec.parent, {}).get(module_strand, [])
            if strand_walls:
                scaff_mems = [
                    s for s in scaff_mems
                    if _no_wall(s, cand_gpos, cand_rec.parent,
                                strand_walls)]
                if not scaff_mems:
                    _dbg("    donor[%d] SKIP wall enforcement", di)
                    continue

        # Monotonicity enforcement.
        pre_mono = len(scaff_mems)
        scaff_mems = _check_monotonicity(cand_rec, scaff_mems, module_strand)
        if not scaff_mems:
            _dbg("    donor[%d] SKIP monotonicity (%d -> 0)", di, pre_mono)
            continue

        # Protein-model progression guard.
        # If any scaffold fails, the donor is incompatible with this
        # candidate -- reject the whole donor rather than silently
        # dropping individual scaffolds.
        cand_min_col = min(cand_coords)
        cand_max_col = max(cand_coords)
        progr_failed = False
        for s in scaff_mems:
            if not s.seq_data_coords or s.genomic_start is None:
                continue
            if module_strand == "-":
                downstream = s.genomic_start < cand_gpos
            else:
                downstream = s.genomic_start > cand_gpos
            if downstream:
                violating = sum(1 for c in s.seq_data_coords
                                if c <= cand_max_col)
            else:
                violating = sum(1 for c in s.seq_data_coords
                                if c >= cand_min_col)
            if violating / len(s.seq_data_coords) >= 0.50:
                _dbg("    donor[%d] SKIP scaffold %s failed progression "
                     "(%.1f%% violating)",
                     di, s.node,
                     100 * violating / len(s.seq_data_coords))
                progr_failed = True
                break
        if progr_failed:
            continue

        scaff_coords = set().union(*(s.seq_data_coords for s in scaff_mems))

        # Genomic direction.
        if cand_gpos is not None:
            scaff_gpos = [s.genomic_start for s in scaff_mems
                          if s.genomic_start is not None]
            if scaff_gpos:
                avg_scaff_gpos = sum(scaff_gpos) / len(scaff_gpos)
                if module_strand == "-" and avg_scaff_gpos > cand_gpos:
                    _dbg("    donor[%d] SKIP genomic direction "
                         "(- strand, avg_scaff=%.0f > cand=%.0f)",
                         di, avg_scaff_gpos, cand_gpos)
                    continue
                if module_strand == "+" and avg_scaff_gpos < cand_gpos:
                    _dbg("    donor[%d] SKIP genomic direction "
                         "(+ strand, avg_scaff=%.0f < cand=%.0f)",
                         di, avg_scaff_gpos, cand_gpos)
                    continue

        # Module vs scaffolds complementary (low overlap).
        ms_ov = len(cand_coords & scaff_coords)
        if ms_ov / max(1, min(len(cand_coords), len(scaff_coords))) >= 0.50:
            _dbg("    donor[%d] SKIP module/scaffold overlap=%.3f >= 0.50",
                 di, ms_ov / max(1, min(len(cand_coords), len(scaff_coords))))
            continue

        # Coverage improvement.
        combined_cov = (
            len((cand_coords | scaff_coords) & ref_coords)
            / median_ref_length)
        if combined_cov <= cand_cov:
            _dbg("    donor[%d] SKIP no coverage improvement "
                 "(combined=%.3f <= cand=%.3f)", di, combined_cov, cand_cov)
            continue

        _dbg("    donor[%d] ACCEPT dist=%d cov=%.3f scaffolds=%s",
             di, dist, combined_cov,
             "; ".join(s.node for s in scaff_mems))

        if dist < best_dist:
            best_dist = dist
            best_donor = di
            best_scaff_nodes = {s.node for s in scaff_mems}
            best_scaff_members = scaff_mems
            best_cov = combined_cov

    # Kicked fragment guard: reject if the best match is further than
    # the nearest eligible donor.
    if (nearest_eligible_dist is not None
            and best_donor is not None
            and best_dist > nearest_eligible_dist):
        return None, None, None, 0.0

    return best_donor, best_scaff_nodes, best_scaff_members, best_cov


# ---------------------------------------------------------------------------
# Pass 2 - cluster info & candidate construction
# ---------------------------------------------------------------------------

def _build_cluster_info(p1_clusters, node_to_rec, large_thresh,
                        cassette_group_data=None):
    """Build a list of ClusterInfo for each Pass 1 cluster."""
    # Build a lookup of cassette node names per cluster node-set so
    # that non-representative cassette members are excluded from
    # scaffolds.  They are alternatives, not tiling pieces.  The
    # representative (the member that survived eviction and appears
    # in the base isoform row) IS kept as a scaffold so that
    # N-terminal isoforms inherit the base row's cassette choice.
    cassette_exclude_by_cluster = {}
    if cassette_group_data:
        for cluster_node_set, groups in cassette_group_data:
            exclude = set()
            for group_names in groups:
                # The representative is the group member that is in
                # the post-eviction cluster node set.
                rep = None
                for gn in group_names:
                    if gn in cluster_node_set:
                        rep = gn
                        break
                # Exclude all non-representative members.
                for gn in group_names:
                    if gn != rep:
                        exclude.add(gn)
            key = frozenset(cluster_node_set)
            cassette_exclude_by_cluster[key] = exclude

    info = []
    for nodes, id_range, cov in p1_clusters:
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

        # Non-rep cassette members for this cluster (if any).
        cassette_in_cluster = cassette_exclude_by_cluster.get(
            frozenset(nodes), set())

        # --- Virtual module detection ---
        # If two or more members overlap genomically, they are split
        # alignment hits covering the same coding region.  Together
        # they form the module even if individually neither is
        # module-sized.  Detect this before scaffold classification
        # so the combined module is used as the reference.
        virtual_module = None
        if len(members) > 1:
            # Find groups of members that overlap genomically.
            # Use pairwise check; clusters are small so this is cheap.
            module_parts = set()
            for i, ma in enumerate(members):
                if ma.genomic_start is None:
                    continue
                for mb in members[i + 1:]:
                    if mb.genomic_start is None:
                        continue
                    if ma.parent != mb.parent or ma.strand != mb.strand:
                        continue
                    span_a = len(ma.seq_data_coords) * 3
                    span_b = len(mb.seq_data_coords) * 3
                    if ma.strand == "+":
                        a_end = ma.genomic_start + span_a
                        b_end = mb.genomic_start + span_b
                    else:
                        a_end = ma.genomic_start - span_a
                        b_end = mb.genomic_start - span_b
                    a_lo, a_hi = sorted([ma.genomic_start, a_end])
                    b_lo, b_hi = sorted([mb.genomic_start, b_end])
                    if a_lo < b_hi and b_lo < a_hi:
                        # Only group sub-module-sized fragments.  A
                        # member that already exceeds large_thresh is
                        # a module or scaffold in its own right, not
                        # a fragment needing virtual-module rescue.
                        if (len(ma.seq_data_coords) < large_thresh
                                and len(mb.seq_data_coords) < large_thresh):
                            module_parts.add(id(ma))
                            module_parts.add(id(mb))

            if module_parts:
                vm_members = [m for m in members if id(m) in module_parts]
                vm_coords = set()
                for m in vm_members:
                    vm_coords.update(m.seq_data_coords)
                if len(vm_coords) >= large_thresh:
                    virtual_module = vm_members
                    # Treat the combined group as the module.
                    largest = max(vm_members,
                                  key=lambda m: len(m.seq_data_coords))
                    is_module = True
                    _dbg_ci("  VIRTUAL_MODULE %d members (%s), "
                            "union=%d cols, largest=%s (%d cols)",
                            len(vm_members),
                            "; ".join(m.node
                                      for m in vm_members),
                            len(vm_coords),
                            largest.node,
                            len(largest.seq_data_coords))

        scaffolds = []
        if len(members) > 1:
            vm_set = set(id(m) for m in virtual_module) if virtual_module else set()
            for m in members:
                # Virtual module members are part of the module.
                if id(m) in vm_set:
                    continue
                if m is largest and is_module:
                    continue
                # Cassette exon variants are mutually exclusive
                # alternatives, not scaffolds.
                if m.node in cassette_in_cluster:
                    continue
                if m is largest:
                    # Non-module largest: always a scaffold.
                    scaffolds.append(m)
                    continue
                ov = len(m.seq_data_coords & largest.seq_data_coords)
                if ov / max(1, len(m.seq_data_coords)) < 0.70:
                    scaffolds.append(m)

            if not is_module and not scaffolds:
                scaffolds = [m for m in members
                             if m.node not in cassette_in_cluster]

        ci_idx = len(info)
        member_names = "; ".join(
            sorted(m.node for m in members))
        scaff_names = "; ".join(
            sorted(s.node for s in scaffolds))
        _dbg_ci("cluster[%d] members=%d (%s) is_module=%s "
                "scaffolds=%d (%s) vm=%s",
                ci_idx, len(members), member_names, is_module,
                len(scaffolds), scaff_names or "none",
                virtual_module is not None)

        info.append(ClusterInfo(members, all_ids, all_coords,
                                largest, scaffolds, is_module))
    return info


def _build_candidate(source, ci, rec, ids, cov, parents,
                     exclude_donor, original_nodes=None):
    """Build a candidate dict with a consistent key set."""
    cand = {
        "source": source,
        "cluster_idx": ci,
        "rec": rec,
        "ids": ids,
        "cov": cov,
        "parents": parents,
        "exclude_donor": exclude_donor,
    }
    if original_nodes is not None:
        cand["original_nodes"] = original_nodes
    return cand


def _build_candidates(p1_clusters, info, p1_kicks,
                      node_to_rec, ref_coords, median_ref_length,
                      large_thresh):
    """Build the unified candidate list from Pass 1 clusters and kicks."""
    candidates = []

    for ci in range(len(p1_clusters)):
        if info[ci] is None:
            continue
        c = info[ci]
        parents = {m.parent for m in c.members}

        if c.is_module and not c.scaffolds:
            # Module with no scaffolds.  If multiple members remain
            # (e.g. genomically overlapping split hits), synthesize
            # them into a single candidate so all columns are used.
            if len(c.members) > 1:
                synth = _make_synthetic_rec(c.members, c.largest)
                cand = _build_candidate(
                    "cluster", ci, synth, c.ids, p1_clusters[ci][2],
                    parents, ci,
                    original_nodes={m.node for m in c.members})
                cand["is_virtual_module"] = True
                candidates.append(cand)
                _dbg("  CANDIDATE cluster[%d] virtual_module (%s) "
                     "synth=%d cols, cov=%.3f",
                     ci, "; ".join(
                         m.node for m in c.members),
                     len(synth.seq_data_coords), p1_clusters[ci][2])
            else:
                candidates.append(_build_candidate(
                    "cluster", ci, c.largest,
                    set(c.largest.ids), p1_clusters[ci][2], parents, ci))
                _dbg("  CANDIDATE cluster[%d] module %s (%d cols) cov=%.3f",
                     ci, c.largest.node,
                     len(c.largest.seq_data_coords), p1_clusters[ci][2])

        elif not c.is_module and len(c.members) > 1 \
                and len(c.coords) >= large_thresh:
            # Tiling exons: union of sub-module members reaches the
            # module threshold.
            synth = _make_synthetic_rec(c.members, c.largest)
            candidates.append(_build_candidate(
                "cluster", ci, synth, c.ids, p1_clusters[ci][2],
                parents, ci,
                original_nodes={m.node for m in c.members}))
            _dbg("  CANDIDATE cluster[%d] tiling (%s) "
                 "synth=%d cols, cov=%.3f",
                 ci, "; ".join(
                     m.node for m in c.members),
                 len(synth.seq_data_coords), p1_clusters[ci][2])

        else:
            if c.is_module and c.scaffolds:
                _dbg("  SKIP cluster[%d] module+scaffolds (complete gene)",
                     ci)
            elif not c.is_module and len(c.members) == 1:
                _dbg("  SKIP cluster[%d] singleton sub-module (%s, %d cols)",
                     ci, c.largest.node,
                     len(c.largest.seq_data_coords))
            elif not c.is_module and len(c.coords) < large_thresh:
                _dbg("  SKIP cluster[%d] tiling too small "
                     "(%d union cols < %.0f thresh)",
                     ci, len(c.coords), large_thresh)

    # Kicked singletons that are module-sized.
    # Sort for deterministic candidate order: p1_kicks is a set coming
    # from directional_cluster, and set iteration is hash-randomized
    # per Python process.  Order here drives donor_iso_count suffix
    # assignment downstream.
    for kicked_node in sorted(p1_kicks):
        rec = node_to_rec.get(kicked_node)
        if rec is None or len(rec.seq_data_coords) < large_thresh:
            continue
        cov = len(rec.seq_data_coords & ref_coords) / median_ref_length
        candidates.append(_build_candidate(
            "kicked", None, rec, set(rec.ids), cov, {rec.parent}, None))
        _dbg("  CANDIDATE kicked %s (%d cols) cov=%.3f",
             kicked_node,
             len(rec.seq_data_coords), cov)

    _dbg("  total candidates: %d", len(candidates))
    return candidates


# ---------------------------------------------------------------------------
# Pass 2 - main loop
# ---------------------------------------------------------------------------

def _pass2(p1_clusters, p1_csv, p1_kicks, node_to_rec, ref_coords,
           median_ref_length, max_id_distance, gene, fh,
           wall_positions=None, cassette_group_data=None):
    """Find alt-splice modules and pair them with donor scaffolds.

    Returns (alt_clusters, alt_csv, merged_indices, merged_to_donor).
    """
    global _dbg_fh
    _dbg_fh = fh
    large_thresh = median_ref_length * 0.40
    _dbg("[%s] large_thresh=%.1f (median_ref=%.1f)", gene, large_thresh,
         median_ref_length)
    alt_clusters = []
    alt_csv = []
    merged_indices = set()
    merged_to_donor = {}
    merged_scaffolds = {}

    info = _build_cluster_info(p1_clusters, node_to_rec, large_thresh,
                               cassette_group_data=cassette_group_data)

    donors = [ci for ci in range(len(p1_clusters))
              if info[ci] is not None and info[ci].scaffolds]

    _log(fh, f"[{gene}] PASS2 donors={len(donors)}")

    candidates = _build_candidates(
        p1_clusters, info, p1_kicks,
        node_to_rec, ref_coords, median_ref_length, large_thresh)

    # Seed isoform counters from Pass 1 CSV so that Pass 2
    # suffixes never collide with existing _N isoform rows
    # (e.g. from MXE expansion in the first pass).
    donor_iso_count = {}
    for line in (p1_csv or []):
        fields = line.split(",")
        parts = fields[1].split("_", 1)
        try:
            base = int(parts[0])
        except ValueError:
            continue
        if len(parts) > 1:
            try:
                suffix = int(parts[1])
            except ValueError:
                continue
            if suffix > donor_iso_count.get(base, 0):
                donor_iso_count[base] = suffix

    for cand in candidates:
        rec = cand["rec"]
        cand_label = rec.node
        if "original_nodes" in cand:
            cand_label = "+".join(sorted(
                n for n in cand["original_nodes"]))
        _dbg("  EVAL %s (source=%s, cluster=%s, strand=%s, "
             "cols=%d, cov=%.3f, gpos=%s)",
             cand_label, cand["source"], cand.get("cluster_idx"),
             rec.strand, len(rec.seq_data_coords), cand["cov"],
             rec.genomic_start)

        eligible_donors = [di for di in donors
                           if di != cand["exclude_donor"]]

        # Tiling-exon candidates must pair with their nearest
        # same-strand neighbor cluster.  They cannot skip over
        # intervening clusters to reach a distant donor.
        # Virtual modules are exempt: they are a single module
        # formed from genomically overlapping hits, not tiling pieces.
        if ("original_nodes" in cand and cand["source"] == "cluster"
                and not cand.get("is_virtual_module")):
            cand_ids_set = cand["ids"]
            cand_strand = rec.strand
            cand_parents = cand["parents"]
            nearest_ci = None
            nearest_dist = float("inf")
            for ci_other in range(len(p1_clusters)):
                if ci_other == cand["cluster_idx"]:
                    continue
                c_other = info[ci_other]
                if c_other is None:
                    continue
                if not (cand_parents & {m.parent for m in c_other.members}):
                    continue
                if not any(m.strand == cand_strand for m in c_other.members):
                    continue
                d = get_min_distance(cand_ids_set, c_other.ids)
                if d < nearest_dist:
                    nearest_dist = d
                    nearest_ci = ci_other
            if nearest_ci is not None and nearest_ci in eligible_donors:
                eligible_donors = [nearest_ci]
                _dbg("    tiling: nearest_ci=%d is donor, restricting",
                     nearest_ci)
            else:
                _dbg("    tiling: nearest_ci=%s not a donor -> SKIP",
                     nearest_ci)
                continue

        _dbg("    eligible_donors=%s", eligible_donors)
        best_donor, best_scaff_nodes, best_scaff_members, best_cov = (
            _find_best_donor(
                rec, cand["ids"], cand["cov"], rec.strand,
                eligible_donors, info, ref_coords, median_ref_length,
                max_id_distance, cand["parents"],
                wall_positions=wall_positions,
                is_kicked=(cand["source"] == "kicked"),
            )
        )

        if best_donor is None:
            _dbg("    -> NO DONOR FOUND")
            continue

        # Build merged cluster.
        cand_nodes = cand.get("original_nodes", {rec.node})
        new_nodes = cand_nodes | best_scaff_nodes
        new_ids = set()
        for n in cand_nodes:
            nr = node_to_rec.get(n)
            if nr is not None:
                new_ids.update(nr.ids)
        for s in best_scaff_members:
            new_ids.update(s.ids)

        alt_clusters.append((
            new_nodes,
            (min(new_ids), max(new_ids)),
            best_cov,
        ))

        if cand["source"] == "cluster":
            merged_indices.add(cand["cluster_idx"])
            merged_to_donor[cand["cluster_idx"]] = best_donor
            merged_scaffolds[cand["cluster_idx"]] = best_scaff_nodes

        # Isoform index: donor's cluster index + _N suffix.
        iso_num = donor_iso_count.get(best_donor, 0) + 1
        donor_iso_count[best_donor] = iso_num
        iso_index = f"{best_donor}_{iso_num}"

        alt_csv.append(_format_csv_row(
            gene, iso_index,
            len(cand_nodes) + len(best_scaff_members),
            best_cov, new_nodes, label="N-terminal"))

        if "original_nodes" in cand:
            label = "+".join(sorted(
                n for n in cand["original_nodes"]))
        else:
            label = rec.node
            if cand["source"] == "kicked":
                label += " (kicked)"
        _log(fh, f"[{gene}] ALT_SPLICE {label} + scaffolds "
                  f"from cluster[{best_donor}] cov={best_cov:.3f} "
                  f"iso={iso_index}")

    # Re-parent orphaned isoform rows whose base cluster was consumed.
    if merged_to_donor:
        reparent = {str(ci): int(di)
                    for ci, di in merged_to_donor.items()}
        fixed_csv = []
        for line in alt_csv:
            fields = line.split(",")
            parts = fields[1].split("_", 1)
            if len(parts) > 1 and parts[0] in reparent:
                old_base = int(parts[0])
                new_base = reparent[parts[0]]
                new_scaff = merged_scaffolds.get(old_base, set())
                if not new_scaff:
                    fixed_csv.append(line)
                    continue

                row_nodes = {n.strip()
                             for n in fields[6].split(";")}
                all_nodes = row_nodes | new_scaff
                all_coords = set().union(*(
                    node_to_rec[nd].seq_data_coords
                    for nd in all_nodes if nd in node_to_rec))
                combined_cov = len(
                    all_coords & ref_coords) / median_ref_length

                n_iso = donor_iso_count.get(new_base, 0) + 1
                donor_iso_count[new_base] = n_iso

                fixed_csv.append(_format_csv_row(
                    gene, f"{new_base}_{n_iso}",
                    len(all_nodes), combined_cov,
                    all_nodes, label="N-terminal"))
            else:
                fixed_csv.append(line)
        alt_csv = fixed_csv

    return alt_clusters, alt_csv, merged_indices, merged_to_donor


# ---------------------------------------------------------------------------
# CSV post-processing
# ---------------------------------------------------------------------------

def _renumber_csv(csv_lines):
    """Sort isoform rows under their base row and renumber sequentially."""
    def sort_key(line):
        parts = line.split(",")[1].split("_", 1)
        try:
            base = int(parts[0])
        except ValueError:
            base = 0
        return (base, int(parts[1]) if len(parts) > 1 else -1)

    csv_lines.sort(key=sort_key)

    old_to_new = {}
    new_base = 0
    result = []
    for line in csv_lines:
        fields = line.split(",")
        parts = fields[1].split("_", 1)
        old_base = parts[0]

        if old_base not in old_to_new:
            old_to_new[old_base] = str(new_base)
            new_base += 1

        if len(parts) > 1:
            fields[1] = f"{old_to_new[old_base]}_{parts[1]}"
        else:
            fields[1] = old_to_new[old_base]

        result.append(",".join(fields))
    return result


def _reparent_p1_csv(p1_csv, merged_to_donor):
    """Remove consumed base rows and re-parent their isoform children."""
    reparent = {str(ci): str(di) for ci, di in merged_to_donor.items()}
    kept = []
    for line in (p1_csv or []):
        fields = line.split(",")
        parts = fields[1].split("_", 1)
        base = parts[0]
        if base in reparent:
            if len(parts) > 1:
                fields[1] = f"{reparent[base]}_{parts[1]}"
                kept.append(",".join(fields))
        else:
            kept.append(line)
    return kept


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
                      if not isinstance(ref_coords, frozenset)
                      else ref_coords)

    _log(fh, f"[{gene}] records={len(ids)}")

    # Pass 1.
    p1_clusters, p1_kicks, p1_csv, p1_cassette_groups = (
        _original_cluster_ids(
            gene, ids, max_id_distance, max_gap, ref_coords,
            median_ref_length, output_csv=True, **kwargs))

    _log(fh, f"[{gene}] PASS1 clusters={len(p1_clusters)} "
              f"kicks={len(p1_kicks)}")

    # Pass 2.
    node_to_rec = {r.node: r for r in ids}

    alt_clusters, alt_csv, merged_indices, merged_to_donor = _pass2(
        p1_clusters, p1_csv, p1_kicks, node_to_rec, ref_coords_set,
        median_ref_length, max_id_distance, gene, fh,
        wall_positions=kwargs.get("wall_positions"),
        cassette_group_data=p1_cassette_groups)

    # Merge Pass 1 and Pass 2 results.
    if merged_indices:
        kept_clusters = [c for i, c in enumerate(p1_clusters)
                         if i not in merged_indices]
        kept_csv = _reparent_p1_csv(p1_csv, merged_to_donor)
    else:
        kept_clusters = p1_clusters
        kept_csv = p1_csv or []

    all_clusters = kept_clusters + alt_clusters
    all_csv = _renumber_csv(kept_csv + alt_csv)

    _log(fh, f"[{gene}] PASS2 alt_splice={len(alt_clusters)} "
              f"merged_out={len(merged_indices)}")
    _log(fh, f"[{gene}] FINAL clusters={len(all_clusters)} "
              f"kicks={len(p1_kicks)}")

    if fh:
        fh.close()

    if output_csv:
        return all_clusters, p1_kicks, all_csv, p1_cassette_groups
    return all_clusters, p1_kicks, None, p1_cassette_groups

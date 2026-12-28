"""Subset-fragment eviction, isoform-row emission, and cluster finalization."""

from collections import defaultdict
from typing import Dict, List, Set, Tuple

from .core import (
    _dbg, debug_enabled, _bare, IsoformRow, ClusterResult,
    _SUB_GENE_FRACTION, _FRAGMENT_SUBSET_THRESHOLD, _MIN_INTRON_BP,
    _MODULE_PSEUDOGENE_RATIO, _REP_MIN_LEN_GAIN, _INTERIOR_FLANK_COLS,
    _REP_MAX_FOREIGN_OVERHANG, _SPANNED_MIN_FRAC,
)
from .detection import (
    _classify_module_slots, _coalesce_split_fragments, _detect_paralog_lanes,
    _monotone_partners, _ordered_base, _build_module_slots, _flag_module_pseudogenes, _retained_intron,
)


def _claim_spanned_members(members_meta):
    """A long slot member paired with a shorter one stands in for the exons
    between them that it spans: those join the slot on the shorter one's side."""
    by_slot = defaultdict(list)
    for m in members_meta:
        if m.module_slot is not None:
            by_slot[m.module_slot].append(m)
    for slot_id, slot in by_slot.items():
        for big in slot:
            b = big.rec
            if b.genomic_start is None or not b.seq_data_coords:
                continue
            sgn = -1 if b.strand == "-" else 1
            for small in slot:
                s = small.rec
                if (small is big or s.genomic_start is None or s.parent != b.parent
                        or len(s.seq_data_coords) >= len(b.seq_data_coords)):
                    continue
                lo, hi = sorted((sgn * s.genomic_start, sgn * b.genomic_start))
                for m in members_meta:
                    r = m.rec
                    if (m.module_slot is not None or r.genomic_start is None or not r.seq_data_coords
                            or r.parent != b.parent or r.strand != b.strand
                            or not lo < sgn * r.genomic_start < hi):
                        continue
                    inside = sum(1 for c in r.seq_data_coords if b.min_data_col <= c <= b.max_data_col)
                    if inside >= _SPANNED_MIN_FRAC * len(r.seq_data_coords):
                        m.module_slot = slot_id
                        _dbg("  SPANNED %s joins slot %d beside %s (inside %s)",
                             _bare(r.node), slot_id, _bare(s.node), _bare(b.node))


# ==========================================================================
# Subset-fragment eviction (post-loop)
# ==========================================================================

def _evict_subset_fragments(members_meta, median_ref_length, ref_columns=None):
    """Drop members whose columns are subsets of larger members at distinct loci.

    Pseudogenic echoes (e.g., from local duplications) can enter as the
    seed before a larger module arrives; the pairwise gate's fragment
    guard protects them from rejection, so they need post-hoc removal.
    Members in the same module slot are protected, as is any member that
    sits deep in the container's interior (flanked on both sides by
    ``_INTERIOR_FLANK_COLS``): the container then spans a distinct exon
    rather than echoing this one, so it must not evict.

    Sorted+bucketed sweep replaces the previous K^2 over the full list:
    eviction is one-way (smaller-than-larger), so sorting by ascending
    column count and starting the inner loop at i+1 halves visits, and
    pre-bucketing by (parent, strand) skips cross-bucket pairs entirely.

    Returns ``(kept, released)``. ``released`` holds the recs of evicted
    fragments that fall OUTSIDE the surviving cluster's genomic span: those are
    a separate locus that was wrongly pulled in, so the caller re-seeds them
    instead of dropping them. A fragment inside the span is a true echo, dropped.
    """
    n = len(members_meta)
    if n < 2:
        return members_meta, []

    order = sorted(range(n), key=lambda k: len(members_meta[k].rec.seq_data_coords))
    sorted_meta = [members_meta[k] for k in order]

    buckets: Dict[Tuple, List[int]] = defaultdict(list)
    for idx, mem in enumerate(sorted_meta):
        rec = mem.rec
        if rec.parent is None or rec.genomic_start is None:
            continue
        buckets[(rec.parent, rec.strand)].append(idx)

    evict_sorted_idx: Set[int] = set()
    for idx_list in buckets.values():
        for pos_a, idx_a in enumerate(idx_list):
            if idx_a in evict_sorted_idx:
                continue
            mem_a = sorted_meta[idx_a]
            rec_a = mem_a.rec
            len_a = len(rec_a.seq_data_coords)
            if len_a == 0:
                continue
            if median_ref_length is not None and len_a >= median_ref_length * _SUB_GENE_FRACTION:
                continue
            for idx_b in idx_list[pos_a + 1:]:
                if idx_b in evict_sorted_idx:
                    continue
                mem_b = sorted_meta[idx_b]
                rec_b = mem_b.rec
                len_b = len(rec_b.seq_data_coords)
                if len_b <= len_a:
                    continue
                if abs(rec_a.genomic_start - rec_b.genomic_start) < _MIN_INTRON_BP:
                    continue
                if (mem_a.module_slot is not None
                        and mem_b.module_slot == mem_a.module_slot):
                    _dbg("  SKIP eviction of %s vs %s -- same module slot",
                         _bare(rec_a.node), _bare(rec_b.node))
                    continue
                shared = len(rec_a.seq_data_coords & rec_b.seq_data_coords)
                if shared / len_a >= _FRAGMENT_SUBSET_THRESHOLD and _retained_intron(
                        rec_b, rec_a, [m.rec for m in members_meta],
                        {id(m.rec): m.module_slot for m in members_meta}, ref_columns):
                    _dbg("  SKIP eviction of %s -- inside %s's retained intron", _bare(rec_a.node), _bare(rec_b.node))
                    continue
                # a module partner is what the container reads through: the slot stands together
                if (shared / len_a >= _FRAGMENT_SUBSET_THRESHOLD and mem_a.module_slot is not None
                        and any(m.module_slot == mem_a.module_slot and m is not mem_a and _retained_intron(
                            rec_b, m.rec, [x.rec for x in members_meta],
                            {id(x.rec): x.module_slot for x in members_meta}, ref_columns)
                            for m in members_meta)):
                    _dbg("  SKIP eviction of %s -- its slot sits in %s's retained intron", _bare(rec_a.node), _bare(rec_b.node))
                    continue
                if shared / len_a >= _FRAGMENT_SUBSET_THRESHOLD:
                    left_flank = min(rec_a.seq_data_coords) - min(rec_b.seq_data_coords)
                    right_flank = max(rec_b.seq_data_coords) - max(rec_a.seq_data_coords)
                    if min(left_flank, right_flank) >= _INTERIOR_FLANK_COLS:
                        # Evicted sits deep in the container's interior (flanked
                        # both sides): the container spans a distinct exon, not
                        # an echo of this one. Skip -- a cleaner container may
                        # still evict it below.
                        _dbg("  SKIP eviction of %s -- interior of %s "
                             "(flanks %d/%d cols)",
                             _bare(rec_a.node), _bare(rec_b.node),
                             left_flank, right_flank)
                        continue
                    evict_sorted_idx.add(idx_a)
                    _dbg("  EVICT subset fragment %s (%d cols, gstart=%s)"
                         " -- %.0f%% contained in %s (%d cols, gstart=%s)",
                         _bare(rec_a.node), len_a, rec_a.genomic_start,
                         (shared / len_a) * 100,
                         _bare(rec_b.node), len_b, rec_b.genomic_start)
                    break

    if not evict_sorted_idx:
        return members_meta, []
    evict_orig = {order[i] for i in evict_sorted_idx}
    kept = [m for i, m in enumerate(members_meta) if i not in evict_orig]

    # An evicted fragment is a true redundant echo only when it lies INSIDE the
    # surviving cluster's genomic span; one outside the span is a separate locus
    # wrongly pulled in -- release its rec (with the surviving span) so the loop
    # can re-seed it, but only on the side it came off (see break_and_seed).
    span = [m.rec.genomic_start for m in kept if m.rec.genomic_start is not None]
    released = []
    if span:
        lo, hi = min(span), max(span)
        for i, m in enumerate(members_meta):
            if i in evict_orig:
                g = m.rec.genomic_start
                if g is not None and not (lo <= g <= hi):
                    released.append((m.rec, lo, hi))
    return kept, released


# ==========================================================================
# Isoform-row emission & cluster finalization
# ==========================================================================

def _filter_monotonic_shared(focal_recs, shared_recs, strand):
    """Drop shared recs whose gpos breaks genomic<->MSA monotonicity
    against the isoform's focal (module) members. A constitutive member
    that is genomically out of order for a given variant's module choice
    belongs to a different isoform (its own copy is recovered downstream)."""
    usable_focal = [
        r for r in focal_recs
        if r.genomic_start is not None and r.seq_data_coords
    ]
    kept = []
    for s in shared_recs:
        if s.genomic_start is None or not s.seq_data_coords:
            kept.append(s)
            continue
        ok = True
        for f in usable_focal:
            # Order by both MSA endpoints, not strict disjointness: a flank
            # overlapping the slot band by a few cols slipped the old max<min
            # test, skipping the gpos check. Nested pairs stay ambiguous.
            if s.min_data_col < f.min_data_col and s.max_data_col < f.max_data_col:
                s_first = True
            elif s.min_data_col > f.min_data_col and s.max_data_col > f.max_data_col:
                s_first = False
            else:
                continue
            if strand == "-":
                gpos_ok = (s.genomic_start > f.genomic_start) == s_first
            else:
                gpos_ok = (s.genomic_start < f.genomic_start) == s_first
            if not gpos_ok:
                ok = False
                break
        if ok:
            kept.append(s)
    return kept


def _build_isoform_rows(gene, cluster_index, members_meta, module_slots,
                         cluster_coverage, ambiguous_positions,
                         ambiguous_fraction, module_pseudogenes=None,
                         ref_columns=None, trims=None):
    """Build (IsoformRow list, rep-node set) for one cluster.

    No module slots: emit one base row with every member.  Otherwise
    pick a base representative per module slot (the legacy reading-order
    pick unless another variant is longer by >= _REP_MIN_LEN_GAIN non-
    constitutive columns), then emit:
      - one base row (suffix=None) = shared + every slot's base rep,
      - one row per non-base variant = shared + base reps of all OTHER
        slots + that variant.
    Each non-base row substitutes exactly ONE position relative to the
    base; placeholders don't jitter slot-by-slot based on the focal's
    gpos.  Identical iso_nodes sets dedupe via ``emitted``.

    The returned rep-node set is the chosen rep per slot; the caller
    leads each module slot with it so the genome_resolve trim window
    matches the CSV representative.
    """
    all_node_names = sorted({_bare(m.rec.node) for m in members_meta})
    module_pseudogenes = module_pseudogenes or set()

    if not module_slots:
        # No module slots -> no trim reps to sync.
        return [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(members_meta),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=all_node_names,
            pseudo_tag="",
            label="",
        )], set()

    # Single-survivor slots (< 2 non-pseudogenic members) don't expand to
    # IMX: only one valid alternative, no real mutually-exclusive pair. The
    # valid survivor becomes constitutive; the pseudogenic gets a tagged
    # row of its own (label="" so isoform_type is blank, not IMX).
    expanded_slots = []
    dissolved_slots = []
    for slot in module_slots:
        valid_count = sum(
            1 for r in slot if _bare(r.node) not in module_pseudogenes
        )
        if valid_count >= 2:
            expanded_slots.append(slot)
        else:
            dissolved_slots.append(slot)

    expanded_module_names = {
        _bare(rec.node) for slot in expanded_slots for rec in slot
    }
    dissolved_pseudo_names = {
        _bare(rec.node)
        for slot in dissolved_slots for rec in slot
        if _bare(rec.node) in module_pseudogenes
    }
    excluded_from_shared = expanded_module_names | dissolved_pseudo_names

    shared_names = [
        n for n in all_node_names if n not in excluded_from_shared
    ]
    shared_recs = [
        m.rec for m in members_meta
        if _bare(m.rec.node) not in excluded_from_shared
    ]

    _strand = members_meta[0].rec.strand if members_meta else "+"
    _rec_by_name = {_bare(m.rec.node): m.rec for m in members_meta}

    def _shared_for(focal_names):
        """Shared names kept for an isoform with the given focal members,
        dropping any that break genomic monotonicity against them."""
        focal_recs = [_rec_by_name[n] for n in focal_names
                      if n in _rec_by_name]
        kept = _filter_monotonic_shared(focal_recs, shared_recs, _strand)
        return {_bare(r.node) for r in kept}

    terminal_slots, internal_slots = _classify_module_slots(
        expanded_slots, shared_recs,
    )

    # Each entry: (variant_units, label).  A variant-unit is one or more
    # recs that together form one biological variant.  Mutually-exclusive
    # alt-modules are single-rec units; intron-split fragments of one
    # ancestral exon coalesce into a multi-rec unit so the module is
    # treated as one variant for placeholder/row purposes.
    expand_slots = []
    for slot, label in terminal_slots:
        expand_slots.append((_coalesce_split_fragments(slot, ref_columns, trims), label))
    for slot in internal_slots:
        expand_slots.append((_coalesce_split_fragments(slot, ref_columns, trims), "IMX"))

    if debug_enabled():
        for slot_units, _label in expand_slots:
            for unit in slot_units:
                if len(unit) > 1:
                    _dbg("  COALESCED tile unit: %s",
                         " + ".join(_bare(r.node) for r in unit))

    def _unit_names(unit):
        return [_bare(r.node) for r in unit]

    def _unit_is_pseudogenic(unit):
        # A unit is fully pseudogenic only if every rec in it is flagged
        # (pooled-size flagging means split fragments stand or fall as
        # one).  We check 'all' for symmetry with that pooling.
        return all(_bare(r.node) in module_pseudogenes for r in unit)

    # Paralog-lane detection: if every module slot has the same
    # number of variant-units and the units pair up across slots into
    # gpos-disjoint lanes, the cluster contains multiple chromosomal
    # paralogs and isoforms must pick all positions from one lane.
    # Otherwise fall through to per-variant emission (alt-splice mode).
    _shared_cols = set()
    for _r in shared_recs:
        _shared_cols.update(_r.seq_data_coords)

    # Columns owned by nodes outside a slot: constitutive backbone plus
    # every other slot. A rep candidate is then scored only on columns
    # unique to its own locus, so a copy bleeding into a flanking exon
    # (a retained intron) isn't credited for the bleed while a genuinely
    # longer exon (novel columns) still is.
    _slot_cols = []
    for _slot_units, _lbl in expand_slots:
        _c = set()
        for _u in _slot_units:
            for _r in _u:
                _c.update(_r.seq_data_coords)
        _slot_cols.append(_c)

    def _foreign_cols(g):
        foreign = set(_shared_cols)
        for j, cols in enumerate(_slot_cols):
            if j != g:
                foreign |= cols
        return foreign

    def _unit_aligned_len(unit, foreign):
        cols = set()
        for r in unit:
            cols.update(r.seq_data_coords)
        return len(cols - foreign)

    def _unit_overhang(unit, foreign):
        # Columns of the unit in flanking (foreign) territory -- an overhang
        # past the slot's own band; a wide sequence's tell.
        cols = set()
        for r in unit:
            cols.update(r.seq_data_coords)
        return len(cols & foreign)

    def _legacy_base_units(detected_lanes):
        """Old per-slot pick: first lane if lanes, else earliest non-
        pseudogenic in reading order. One entry per slot."""
        if detected_lanes is not None:
            return list(detected_lanes[0])
        bu = []
        for slot_units, _label in expand_slots:
            if not slot_units:
                bu.append(None)
                continue
            valid = [u for u in slot_units if not _unit_is_pseudogenic(u)]
            pool = valid if valid else slot_units
            bu.append(pool[0])
        return bu

    # Keep the old pick unless another variant is longer by >=
    # _REP_MIN_LEN_GAIN, so the full-length exon displaces a short copy
    # but near-equal variants don't swap. Genuine lanes are left intact.
    lanes = _detect_paralog_lanes(expand_slots)
    legacy_lanes = _detect_paralog_lanes(expand_slots, _legacy=True)
    legacy_base = _legacy_base_units(legacy_lanes)

    if lanes is not None:
        base_units = list(lanes[0])
    else:
        base_units = []
        for g, (slot_units, _label) in enumerate(expand_slots):
            anchor = legacy_base[g] if g < len(legacy_base) else None
            if not slot_units:
                base_units.append(anchor)
                continue
            valid = [u for u in slot_units if not _unit_is_pseudogenic(u)]
            pool = valid if valid else slot_units
            foreign = _foreign_cols(g)
            # Drop candidates that overhang the slot into flanking exons (large
            # foreign overlap) -- a wide sequence that would be split-killed as
            # the rep. Both the reading-order anchor and the length-override
            # candidate come from the survivors, so normal slots (no overhang)
            # are unchanged; a genuinely longer in-band variant still wins.
            nonov = [u for u in pool
                     if _unit_overhang(u, foreign) <= _REP_MAX_FOREIGN_OVERHANG]
            cand_pool = nonov if nonov else pool
            base_anchor = cand_pool[0]
            cand = max(cand_pool, key=lambda u: _unit_aligned_len(u, foreign))
            rep_unit = cand if (
                _unit_aligned_len(cand, foreign)
                - _unit_aligned_len(base_anchor, foreign) >= _REP_MIN_LEN_GAIN
            ) else base_anchor
            if debug_enabled() and len(nonov) < len(pool):
                # A wide member was barred from the rep so it won't be
                # split-killed downstream. Grep "REP-OVERHANG" to find them.
                _dbg("  REP-OVERHANG slot#%d dropped %s (foreign overhang > %d)"
                     " -> rep=%s", g,
                     "; ".join("&&".join(_unit_names(u)) for u in pool
                               if _unit_overhang(u, foreign)
                               > _REP_MAX_FOREIGN_OVERHANG),
                     _REP_MAX_FOREIGN_OVERHANG,
                     "&&".join(_unit_names(rep_unit)))
            base_units.append(rep_unit)
        base_units = _ordered_base(expand_slots, base_units, _strand)

    # Rep node per slot (longest non-constitutive rec of the chosen unit;
    # dissolved slots -> their survivor). Drives the genome_resolve trim
    # window, kept in sync with the CSV base pick above.
    def _rec_extent(r):
        return len(set(r.seq_data_coords) - _shared_cols)
    slot_reps = set()
    for u in base_units:
        if u:
            slot_reps.add(max(u, key=_rec_extent).node)
    for slot in dissolved_slots:
        survivors = [r for r in slot
                     if _bare(r.node) not in module_pseudogenes]
        if survivors:
            slot_reps.add(max(survivors, key=_rec_extent).node)

    # Grep "REP-CHANGE" for affected taxa to reprocess (anchor guarantees
    # new == legacy except where a longer exon won).
    if debug_enabled():
        new_names = {n for u in base_units if u for n in _unit_names(u)}
        old_names = {n for u in legacy_base if u for n in _unit_names(u)}
        if new_names != old_names:
            def _units_len(units):
                cols = set()
                for u in units:
                    if u:
                        for r in u:
                            cols.update(r.seq_data_coords)
                return len(cols)
            old_len = _units_len(legacy_base)
            new_len = _units_len(base_units)
            _dbg(
                "REP-CHANGE gene=%s cluster=%s old=%s (len=%d) "
                "new=%s (len=%d) delta=%+d",
                gene, cluster_index,
                ";".join(sorted(old_names)) or "(none)", old_len,
                ";".join(sorted(new_names)) or "(none)", new_len,
                new_len - old_len,
            )

    base_unit_names = []
    for u in base_units:
        if u is not None:
            base_unit_names.extend(_unit_names(u))

    rows = []
    iso_counter = 0
    emitted = set()

    # Emit base row first: focal = base_units[0], placeholders = base_units[1..].
    # This guarantees suffix=None goes to the canonical "earliest
    # non-pseudogenic of each slot" combination regardless of where
    # pseudogenic variants happen to fall in iteration order.
    if expand_slots and any(u is not None for u in base_units):
        iso_nodes = sorted(
            _shared_for(base_unit_names) | set(base_unit_names))
        row_key = tuple(iso_nodes)
        emitted.add(row_key)
        rows.append(IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(iso_nodes),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=iso_nodes,
            pseudo_tag="",
            label=expand_slots[0][1],
        ))
        iso_counter = 1
    elif dissolved_slots and shared_names:
        # Dissolved-only: every slot collapsed to a single survivor. Emit
        # shared_names as constitutive base row (survivors in, pseudos out).
        iso_nodes = sorted(shared_names)
        emitted.add(tuple(iso_nodes))
        rows.append(IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(iso_nodes),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=iso_nodes,
            pseudo_tag="",
            label="",
        ))
        iso_counter = 1

    # Non-base rows. Paralog-lane mode emits one row per lane, substituting all
    # of a lane's units at once (paralog variants can't mix across positions);
    # per-variant mode emits one row per non-base variant, substituting one slot.
    if lanes is not None:
        n_slots = len(base_units)
        for lane in lanes[1:]:
            own_recs = [r for u in lane if u is not None for r in u]
            # A copy that skips a slot borrows that exon from the base lane,
            # but only if it stays genomically monotone with the copy's own
            # exons; otherwise the copy simply lacks it.
            filled_recs = [
                r for g in range(n_slots)
                if lane[g] is None and base_units[g] is not None
                for r in base_units[g]
            ]
            kept = _filter_monotonic_shared(own_recs, filled_recs, _strand)
            focal_names = [_bare(r.node) for r in own_recs + kept]
            iso_nodes = sorted(_shared_for(focal_names) | set(focal_names))
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag="",
                label=expand_slots[0][1] if expand_slots else "",
            ))
            iso_counter += 1
        expand_slots_for_substitution = []
    else:
        expand_slots_for_substitution = expand_slots

    for gi, (slot_units, label) in enumerate(expand_slots_for_substitution):
        if base_units[gi] is None:
            continue
        for unit in slot_units:
            if unit is base_units[gi]:
                continue  # already emitted as base
            # Partners re-picked per focal so the row stays a monotone gpos
            # path; identical to the old fixed base reps unless a duplication
            # makes them incompatible.
            partners = _monotone_partners(
                gi, unit, expand_slots_for_substitution, base_units, _strand)
            other_unit_names = []
            for j in range(len(expand_slots_for_substitution)):
                if j == gi or partners.get(j) is None:
                    continue
                other_unit_names.extend(_unit_names(partners[j]))
            focal_names = _unit_names(unit)
            combined_focal = set(other_unit_names) | set(focal_names)
            iso_nodes = sorted(
                _shared_for(combined_focal) | combined_focal
            )
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag="",
                label=label,
            ))
            iso_counter += 1

    # Fragment-row default focals = base unit names (flat).
    default_focal_names = base_unit_names

    for slot in dissolved_slots:
        # Tag the fragment by where its slot sits, using the same
        # classifier the expanded slots use (internal -> IMX). The
        # pseudogenic nature is carried by the pseudogenic column, not by
        # blanking the type -- an emitted isoform must always have a tag.
        _terminal, _ = _classify_module_slots([slot], shared_recs)
        slot_label = _terminal[0][1] if _terminal else "IMX"

        # Survivor names are members of this dissolved slot that aren't
        # flagged pseudogenic; the pseudogenic in this slot SUBSTITUTES
        # for the survivor in the fragment row, so we exclude the
        # survivor (which is in shared_names by default-focal logic) from
        # the row's nodes -- otherwise the row would have both.
        survivor_names = {
            _bare(r.node) for r in slot
            if _bare(r.node) not in module_pseudogenes
        }
        for rec in slot:
            if _bare(rec.node) not in module_pseudogenes:
                continue
            iso_node_set = set(shared_names) - survivor_names
            iso_node_set.update(default_focal_names)
            iso_node_set.add(_bare(rec.node))
            iso_nodes = sorted(iso_node_set)
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag="",
                label=slot_label,
            ))
            iso_counter += 1

    if not rows:
        return [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(all_node_names),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=all_node_names,
            pseudo_tag="",
            label="",
        )], slot_reps

    # Base row (suffix=None) is the anchor others diff against, not an
    # alternative; label it BASE rather than letting it inherit a slot
    # type. Only when alternatives exist -- a lone row stays constitutive.
    if len(rows) > 1:
        for row in rows:
            if row.isoform_suffix is None:
                row.label = "BASE"
                break

    return rows, slot_reps


def _compute_ambiguity(members_meta, cluster_data_cols):
    """Return (ambiguous_positions, ambiguous_fraction) for cluster_data_cols."""
    total = len(cluster_data_cols)
    if total == 0:
        return 0, 0.0
    ambig = 0
    seqs = [m.rec.seq for m in members_meta]
    if seqs and len(set(map(len, seqs))) == 1:
        # equal-length rows: read only the cluster's columns
        width = len(seqs[0])
        for col in cluster_data_cols:
            if col < width:
                chars = [s[col] for s in seqs]
                if len(chars) - chars.count("-") >= 2 and len(set(chars) - {"-"}) > 1:
                    ambig += 1
        return ambig, ambig / total
    for col in cluster_data_cols:
        residues = set()
        support = 0
        for seq in seqs:
            if col < len(seq):
                aa = seq[col]
                if aa != "-":
                    residues.add(aa)
                    support += 1
        if support >= 2 and len(residues) > 1:
            ambig += 1
    return ambig, ambig / total


def finalize_cluster(
    cluster_index, members_meta, ref_coords,
    cluster_results, kicks, req_seq_coverage, median_ref_length, gene,
    released_out=None, ref_columns=None,
):
    """Finalize the current cluster: evict fragments, score, emit rows.

    ``members_meta`` is the ClusterMember list accumulated by the main
    loop, with module annotations populated. Returns next cluster_index.
    When ``released_out`` is given, recs of evicted-but-outside-span fragments
    are appended to it for the caller to re-seed (see ``_evict_subset_fragments``).
    """
    if debug_enabled():
        all_node_names = sorted({_bare(m.rec.node) for m in members_meta})
        _dbg("finalize_cluster(index=%d, members=%d): %s",
             cluster_index, len(members_meta), "; ".join(all_node_names))

    if len(members_meta) >= 2:
        if debug_enabled():
            _dbg("  finalize_cluster entry: %d members (append order): %s",
                 len(members_meta),
                 "; ".join(
                     "%s[MSA %d-%d, %d cols, gstart=%s]" % (
                         _bare(m.rec.node),
                         m.rec.start, m.rec.end, len(m.rec.seq_data_coords),
                         m.rec.genomic_start,
                     )
                     for m in members_meta
                 ))

        _claim_spanned_members(members_meta)
        members_meta, released = _evict_subset_fragments(
            members_meta, median_ref_length, ref_columns)
        if released_out is not None:
            released_out.extend(released)

        if len(members_meta) < 2:
            if not members_meta:
                return cluster_index
            return finalize_cluster(
                cluster_index, members_meta,
                ref_coords, cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene, released_out=released_out,
            )

        # Re-derive coords from the surviving members; the loop's
        # incremental ``cluster_coords`` may include columns from
        # evicted records.
        cluster_data_cols = set()
        for m in members_meta:
            cluster_data_cols.update(m.rec.seq_data_coords)

        ambiguous_positions, ambiguous_fraction = _compute_ambiguity(
            members_meta, cluster_data_cols,
        )

        cluster_coverage = (
            len(cluster_data_cols.intersection(ref_coords)) / median_ref_length
        )

        module_slots = _build_module_slots(members_meta)

        module_pseudogenes = _flag_module_pseudogenes(module_slots, ref_columns)
        if module_pseudogenes:
            _dbg("  module pseudogenes (< %.2f * slot max): %s",
                 _MODULE_PSEUDOGENE_RATIO,
                 "; ".join(sorted(module_pseudogenes)))

        if module_slots:
            _dbg("  module slots: %d", len(module_slots))
            for gi, slot in enumerate(module_slots):
                _dbg("    slot %d: %s", gi,
                     "; ".join(_bare(r.node) for r in slot))

        trims = {}
        isoform_rows, slot_reps = _build_isoform_rows(
            gene, cluster_index, members_meta, module_slots,
            cluster_coverage, ambiguous_positions, ambiguous_fraction,
            module_pseudogenes=module_pseudogenes, ref_columns=ref_columns, trims=trims,
        )
        # Module slots carry full ``NODE_...`` names so consumers can
        # match against ``ClusterResult.node_set`` directly.  Bare names
        # are used only in IsoformRow CSV serialization. Lead each slot
        # with its chosen rep so the genome_resolve trim window matches the
        # CSV representative.
        module_slot_names = []
        for slot in module_slots:
            names = [r.node for r in slot]
            lead = next((n for n in names if n in slot_reps), None)
            if lead is not None and names and names[0] != lead:
                names = [lead] + [n for n in names if n != lead]
            module_slot_names.append(names)

        cluster_results.append(ClusterResult(
            members=members_meta,
            coverage=cluster_coverage,
            module_slots=module_slot_names,
            read_through=trims,
            isoform_rows=isoform_rows,
        ))
        return cluster_index + 1

    # Singleton.
    only = members_meta[0]
    only_rec = only.rec
    only_name = _bare(only_rec.node)
    cluster_coverage = (
        len(only_rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
    )
    if cluster_coverage > req_seq_coverage:
        _dbg("  singleton %s: coverage=%.4f > %.2f -> KEEP",
             only_name, cluster_coverage, req_seq_coverage)
        isoform_rows = [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=1,
            coverage=cluster_coverage,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=[only_name],
        )]
        cluster_results.append(ClusterResult(
            members=members_meta,
            coverage=cluster_coverage,
            module_slots=[],
            isoform_rows=isoform_rows,
        ))
        return cluster_index + 1

    _dbg("  singleton %s: coverage=%.4f <= %.2f -> KICKED",
         only_name, cluster_coverage, req_seq_coverage)
    kicks.add(only_rec.node)
    return cluster_index

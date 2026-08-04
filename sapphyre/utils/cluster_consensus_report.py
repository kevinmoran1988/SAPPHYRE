from collections import defaultdict


def classify_cluster_events(coverage_events, compare_events, ref_events):
    """Classify cluster-consensus kick events as paralogs or noise."""
    paralogs = []
    noise = []

    for event in coverage_events:
        is_paralog = event["ratio"] > 0.5 and event["coverage"] > 0.15
        (paralogs if is_paralog else noise).append(event)

    for event in compare_events:
        zero_match = event["match_pct"] <= 0.05
        both_covered = event["kicked_cov"] > 0.15 and event["kicker_cov"] > 0.15
        good_kicked_ref = event["kicked_ref"] > 0.7
        is_paralog = zero_match or (both_covered and good_kicked_ref)
        (paralogs if is_paralog else noise).append(event)

    for event in ref_events:
        is_paralog = event["ref_drop"] > 0.2
        (paralogs if is_paralog else noise).append(event)

    return paralogs, noise


def _write_event_lines(lines: list[str], grouped_events: dict[str, list[dict]]) -> None:
    for gene in sorted(grouped_events):
        events = grouped_events[gene]
        lines.append(f"  {gene}  ({len(events)} event{'s' if len(events) > 1 else ''})")
        for event in events:
            if event["kind"] == "coverage":
                lines.append(
                    f"    [coverage] range={event['range']}  "
                    f"kicked_cov={event['coverage']:.2f}  highest={event['highest']:.2f}  "
                    f"ratio={event['ratio']:.2f}"
                )
            elif event["kind"] == "compare":
                lines.append(
                    f"    [compare]  kicked={event['kicked_range']} (cov={event['kicked_cov']:.2f} ref={event['kicked_ref']:.2f})  "
                    f"kicker={event['kicker_range']} (cov={event['kicker_cov']:.2f} ref={event['kicker_ref']:.2f})  "
                    f"match={event['match_pct']:.2f}"
                )
            elif event["kind"] == "ref_match":
                lines.append(
                    f"    [ref_match] range={event['range']}  "
                    f"cov={event['coverage']:.2f}  this_ref={event['this_ref']:.2f}  "
                    f"best_ref={event['max_ref']:.2f}  drop={event['ref_drop']:.2f}"
                )
        lines.append("")


def render_cluster_analysis_report(
    events: list[dict], recovered_genes: int | None = None
) -> str:
    """Render the analyzer-style cluster-consensus report.

    ``recovered_genes`` is the total number of genes cluster-consensus ran on;
    it is the denominator for the "genes with a paralog" fraction. If omitted,
    the report falls back to the genes that had any kick event.
    """
    coverage_events = [event for event in events if event["kind"] == "coverage"]
    compare_events = [event for event in events if event["kind"] == "compare"]
    ref_events = [event for event in events if event["kind"] == "ref_match"]

    paralogs, noise = classify_cluster_events(
        coverage_events, compare_events, ref_events
    )

    paralog_by_gene = defaultdict(list)
    for event in paralogs:
        paralog_by_gene[event["gene"]].append(event)

    noise_by_gene = defaultdict(list)
    for event in noise:
        noise_by_gene[event["gene"]].append(event)

    total = len(coverage_events) + len(compare_events) + len(ref_events)
    n_paralogs = len(paralogs)
    n_noise = len(noise)
    # Report per-GENE, not per-event: the paralog/noise split of events is a
    # pointless denominator. What matters is, of the RECOVERED genes, how many
    # showed a paralog signal. Fall back to genes-with-a-kick if the caller
    # didn't pass the recovered count.
    n_paralog_genes = len(paralog_by_gene)
    n_genes = (recovered_genes if recovered_genes is not None
               else len(set(paralog_by_gene) | set(noise_by_gene)))
    denom_label = "recovered genes" if recovered_genes is not None else "kicked genes"
    paralog_gene_pct = 0 if n_genes == 0 else 100 * n_paralog_genes / n_genes

    lines = []
    lines.append("=" * 72)
    lines.append("CLUSTER CONSENSUS LOG ANALYSIS")
    lines.append("=" * 72)
    lines.append("")
    lines.append(f"Total kick events parsed : {total}")
    lines.append(f"  Coverage kicks         : {len(coverage_events)}")
    lines.append(f"  Cluster compare kicks  : {len(compare_events)}")
    lines.append(f"  Ref match kicks        : {len(ref_events)}")
    lines.append("")
    lines.append(f"Likely PARALOGS          : {n_paralogs} events across {n_paralog_genes} genes")
    lines.append(f"Low-level NOISE          : {n_noise} events across {len(noise_by_gene)} genes")
    lines.append("")
    lines.append(f"Genes with a paralog     : {n_paralog_genes} of {n_genes} {denom_label}  ({paralog_gene_pct:.1f}%)")
    lines.append("")
    lines.append("-" * 72)
    lines.append("CLASSIFICATION CRITERIA")
    lines.append("-" * 72)
    lines.append("")
    lines.append("Likely paralog if ANY of:")
    lines.append("  Coverage kick  : ratio (kicked/highest) > 0.50 AND kicked_cov > 0.15")
    lines.append("                   (kicked cluster nearly matched winner in coverage)")
    lines.append("  Compare kick   : match_pct <= 0.05 (clusters share <5% sequence)")
    lines.append("                OR both clusters covered >0.15 AND kicked ref_match > 0.70")
    lines.append("  Ref match kick : ref match drop > 0.20 from best cluster")
    lines.append("")
    lines.append("Low-level noise otherwise (small singleton clusters, stray reads, etc.)")
    lines.append("")
    lines.append("=" * 72)
    lines.append(
        f"LIKELY PARALOGS BY GENE  ({n_paralogs} events across {len(paralog_by_gene)} genes)"
    )
    lines.append("=" * 72)
    lines.append("")
    _write_event_lines(lines, paralog_by_gene)
    lines.append("=" * 72)
    lines.append(
        f"LOW-LEVEL NOISE BY GENE  ({n_noise} events across {len(noise_by_gene)} genes)"
    )
    lines.append("=" * 72)
    lines.append("")
    _write_event_lines(lines, noise_by_gene)

    both = set(paralog_by_gene) & set(noise_by_gene)
    if both:
        lines.append("=" * 72)
        lines.append(
            f"GENES WITH MIXED SIGNALS  ({len(both)} genes - recommend manual review)"
        )
        lines.append("=" * 72)
        lines.append("")
        for gene in sorted(both):
            n_paralog = len(paralog_by_gene[gene])
            n_noise_gene = len(noise_by_gene[gene])
            lines.append(
                f"  {gene}  ({n_paralog} paralog signal{'s' if n_paralog > 1 else ''}, "
                f"{n_noise_gene} noise event{'s' if n_noise_gene > 1 else ''})"
            )
        lines.append("")

    return "\n".join(lines)

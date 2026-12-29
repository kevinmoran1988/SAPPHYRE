"""An alternative row's shape against its cluster's BASE row, in genome order.

One tag cannot say both where a row starts and which exons it takes inside that start: an alternative first exon may
carry its own mutually exclusive exons (nested). The tag gives the outermost difference; start_block and nested_imx
give the rest."""


def shape(rows, pos):
    """rows: [(key, nodes, label)] of one cluster, its BASE first. pos(node): (scaffold, coordinate, strand), or None
    for a node with no place. Returns {key: (label, start_block, nested_imx)} for the rows after the BASE:

    label: the row's outermost difference from the BASE in genome order: own records before every shared one
    N-terminal, else after every shared one C-terminal, else IMX; the label as it was when the row has no own or no
    shared record with a place.
    start_block: of a row that begins on records of its own, the first of them (the alternative start it uses).
    nested_imx: of such a row, its own records that not every row of the same start block holds ("; ")."""
    out = {}
    if not rows:
        return out
    base = set(rows[0][1])
    blocks = {}
    for key, nodes, label in rows[1:]:
        placed = [(n, p) for n, p in ((n, pos(n)) for n in nodes) if p is not None]
        own = [(n, p) for n, p in placed if n not in base]
        shared = [(n, p) for n, p in placed if n in base]
        if not own or not shared:
            out[key] = (label, "", "")
            continue
        sg = -1 if shared[0][1][2] == "-" else 1
        lo = min(sg * p[1] for _, p in shared)
        hi = max(sg * p[1] for _, p in shared)
        up = sorted((sg * p[1], n) for n, p in own if sg * p[1] < lo)
        down = [n for n, p in own if sg * p[1] > hi]
        # the block is named by its first record from the input, not by an exon exon fill added before it
        found = [n for _, n in up if not n.startswith(("GAP_", "FLANK_"))]
        block = (found or [n for _, n in up] or [""])[0]
        out[key] = ("N-terminal" if up else "C-terminal" if down else "IMX", block, "")
        if block:
            blocks.setdefault(block, []).append((key, {n for n, _ in own}))
    for members in blocks.values():
        if len(members) < 2:
            continue
        common = set.intersection(*(o for _, o in members))
        for key, own in members:
            out[key] = (out[key][0], out[key][1], "; ".join(sorted(own - common)))
    return out
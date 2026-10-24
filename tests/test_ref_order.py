from sapphyre.utils.ref_order import cut_order, leaf_order


def test_cut_keeps_the_order_and_balances_the_groups():
    order = [f"r{i}" for i in range(10)]
    present = ["r9", "r0", "r5", "r2", "r7"]
    assert cut_order(order, present, cap=2) == [["r0", "r2"], ["r5", "r7"], ["r9"]]
    # ceil(10 / 4) = 3 groups of at most ceil(10 / 3) = 4
    assert cut_order(order, [f"r{i}" for i in range(10)], cap=4) == [
        ["r0", "r1", "r2", "r3"], ["r4", "r5", "r6", "r7"], ["r8", "r9"],
    ]


def test_references_missing_from_the_order_go_last():
    assert cut_order(["a", "b"], ["c", "b", "a"], cap=5) == [["a", "b", "c"]]
    assert cut_order(["a"], [], cap=5) == []


def test_leaf_order_keeps_similar_references_together():
    fam_a = "MKVLAAGIRSTWQPLLKKVAEGHRT" * 2
    fam_b = "PWDDCYYNNHQEFFRMMTTSAPLIW" * 2
    aln = {
        "a1": fam_a,
        "b1": fam_b,
        "a2": fam_a[:-1] + "L",
        "b2": fam_b[:-1] + "V",
        "a3": "R" + fam_a[1:],
    }
    order = leaf_order(aln, list(aln))
    assert order == leaf_order(aln, list(aln))  # deterministic
    a_pos = sorted(order.index(h) for h in ("a1", "a2", "a3"))
    assert a_pos in ([0, 1, 2], [2, 3, 4])

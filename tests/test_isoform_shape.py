from sapphyre.utils.isoform_shape import shape

# Rori sdscam cluster 12 (minus strand), cut down: BASE = 29449, 29448_1, 29448
POS = {"29449": 2838995, "29448_1": 2837839, "29448": 2837600, "29488": 2887723, "29457": 2849034, "29457_1": 2849236,
       "29457_2": 2849670, "29458_1": 2850329, "29490": 2890032, "29451": 2841218, "29449_1": 2839312}
pos = lambda n: ("s", POS[n], "-") if n in POS else None
SHARED = ["29448_1", "29448"]


def test_alternative_start_with_nested_exons():
    rows = [("12", ["29449"] + SHARED, ""),
            ("12_4", ["29488", "29457"] + SHARED, "IMX"),
            ("12_5", ["29488", "29457_1"] + SHARED, "IMX"),
            ("12_6", ["29488", "29457_2"] + SHARED, "N-terminal"),
            ("12_7", ["29488", "29458_1"] + SHARED, "N-terminal"),
            ("12_8", ["29490"] + SHARED, "N-terminal"),
            ("12_1", ["29451", "29449_1"] + SHARED, "N-terminal")]
    got = shape(rows, pos)
    assert got["12_4"] == ("N-terminal", "29488", "29457")
    assert got["12_7"] == ("N-terminal", "29488", "29458_1")
    assert got["12_8"] == ("N-terminal", "29490", "")
    assert got["12_1"] == ("N-terminal", "29451", "")


def test_internal_and_end_alternatives_plus_strand():
    p = {"a": 100, "b": 200, "c": 300, "m": 250, "z": 400}
    pos2 = lambda n: ("s", p[n], "+") if n in p else None
    rows = [("1", ["a", "b", "c"], ""), ("1_1", ["a", "m", "c"], "C-terminal"), ("1_2", ["a", "b", "z"], "IMX"),
            ("1_3", ["FLANK_x"], "IMX"), ("1_4", ["m"], "IMX")]
    got = shape(rows, pos2)
    assert got["1_1"] == ("IMX", "", "")
    assert got["1_2"] == ("C-terminal", "", "")
    assert got["1_3"] == ("IMX", "", "")      # no record with a place: label kept
    assert got["1_4"] == ("IMX", "", "")      # nothing shared with the BASE: label kept
"""Select the best simulation round from a list of round records."""

import math
import unittest


def choose_round(records):
    """Return the index of the best round in ``records``.

    A round is eligible when its ``r_work`` is a finite number in [0, 1],
    its ``severe_clashes`` is not greater than the first round's, and its
    ``assigned`` count is not smaller than the first round's. Among eligible
    rounds the one with the lowest ``r_work`` wins; ties go to the earliest
    index. Returns ``None`` when no round qualifies. All other keys ignored.
    """
    if not records:
        return None

    first = records[0]
    try:
        max_clashes = first["severe_clashes"]
        min_assigned = first["assigned"]
    except (KeyError, TypeError):
        return None

    best_index = None
    best_r = None

    for index, record in enumerate(records):
        try:
            r_work = float(record["r_work"])
            clashes = record["severe_clashes"]
            assigned = record["assigned"]
        except (KeyError, TypeError, ValueError):
            continue

        if not math.isfinite(r_work) or not 0.0 <= r_work <= 1.0:
            continue
        if clashes > max_clashes or assigned < min_assigned:
            continue

        if best_r is None or r_work < best_r:
            best_index = index
            best_r = r_work

    return best_index


class ChooseRoundTests(unittest.TestCase):
    def test_picks_lowest_valid_r_work_skipping_bad_rounds(self):
        records = [
            {"r_work": 0.80, "severe_clashes": 2, "assigned": 10, "note": "first"},
            {"r_work": 0.40, "severe_clashes": 2, "assigned": 10, "note": "best"},
            {"r_work": 0.20, "severe_clashes": 5, "assigned": 10, "note": "too many clashes"},
            {"r_work": 0.10, "severe_clashes": 1, "assigned": 4, "note": "too few assigned"},
            {"r_work": float("nan"), "severe_clashes": 0, "assigned": 20, "note": "not finite"},
            {"r_work": 1.50, "severe_clashes": 0, "assigned": 20, "note": "out of range"},
            {"r_work": 0.60, "severe_clashes": 1, "assigned": 12, "note": "valid, higher"},
        ]
        self.assertEqual(choose_round(records), 1)

    def test_returns_none_and_breaks_ties_by_index(self):
        self.assertIsNone(choose_round([]))
        self.assertEqual(choose_round([
            {"r_work": 0.90, "severe_clashes": 1, "assigned": 8},
            {"r_work": 0.10, "severe_clashes": 9, "assigned": 8},
        ]), 0)
        tie_records = [
            {"r_work": 0.75, "severe_clashes": 3, "assigned": 6},
            {"r_work": 0.25, "severe_clashes": 3, "assigned": 6},
            {"r_work": 0.25, "severe_clashes": 1, "assigned": 9},
        ]
        self.assertEqual(choose_round(tie_records), 1)


if __name__ == "__main__":
    unittest.main()

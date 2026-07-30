"""E16-M3: the cheap prioritary refuter agrees with the expensive primitive --
and v_107 is why that is not a theorem.

CORRECTIONS Sec. 25.1 records a perfectly diagonal contingency table over the
166 F_3 mutation-orbit twist classes measured there (ranks 2-104):

    rho_gen == 1  <=>  stability_interval(...).empty        43 / 123 / 0 off-diagonal

The two are the same obstruction expressed twice, which is why reordering them
buys ~1.03x rather than the ~1.4x a class-count pruning rate suggests.  The
temptation this guards against is the obvious one: seeing that table and
replacing the O(r^3.5) interval with the 0.02 ms rho_gen inside
``certified_bundle``.  That substitution is UNSOUND, and ``v_107`` is the
counterexample -- rho_gen = 2 with an EMPTY interval.  The correlation is an
empirical regularity of the orbit's low-rank classes, not a theorem, and if a
future change makes these two verdicts disagree anywhere else the sample below
should say so loudly.

Sample provenance: the rank <= 14 rows of the Sec. 25.1 census, i.e. genuine
twist classes ``(r, c1 mod r)`` of the positive-rank mutation orbit of the
standard collection on F_3 (``scripts/e16_m3_census.py``, which replays the
walk of ``scripts/e16_m1_orbit.py``).  The rank cutoff keeps this affordable
(~4 s): the measured cost of a passing class grows as ``r^3.47``.
"""

from fractions import Fraction as F

from bridgeland_stability.prioritary import generic_prioritary_index
from bridgeland_stability.stability_interval import stability_interval
from bridgeland_stability.varieties import hirzebruch

F3 = hirzebruch(3)

#: (rank, c1, rho_gen, interval-empty) -- the rank <= 14 census rows, values as
#: measured.  Five refuted, fourteen carrying a bundle.
CENSUS_ROWS = (
    (2, (0, 1), 1, True),
    (4, (1, 3), 2, False),
    (4, (3, 1), 2, False),
    (5, (1, 3), 1, True),
    (5, (4, 2), 1, True),
    (6, (2, 5), 3, False),
    (6, (4, 1), 3, False),
    (8, (3, 7), 4, False),
    (8, (5, 1), 4, False),
    (10, (4, 9), 5, False),
    (10, (6, 1), 5, False),
    (11, (3, 8), 2, False),
    (11, (8, 3), 2, False),
    (12, (5, 11), 6, False),
    (12, (7, 1), 6, False),
    (13, (3, 8), 1, True),
    (13, (10, 5), 1, True),
    (14, (6, 13), 7, False),
    (14, (8, 1), 7, False),
)


def _rho(r, c1):
    nu = (F(c1[0], r), F(c1[1], r))
    delta = F(1, 2) * (1 - F(1, r * r))          # forced by chi(v,v) = 1
    return generic_prioritary_index(nu, delta, F3)


def test_recorded_rho_gen_and_emptiness_values_still_hold():
    for r, c1, rho, empty in CENSUS_ROWS:
        assert _rho(r, c1) == rho, f"rho_gen moved for ({r}, {c1})"
        assert stability_interval(r, c1, F3).empty is empty, \
            f"interval verdict moved for ({r}, {c1})"


def test_the_contingency_table_is_diagonal_on_the_sample():
    # The Sec. 25.1 observation itself, recomputed rather than transcribed.
    off = [(r, c1) for r, c1, _, _ in CENSUS_ROWS
           if (_rho(r, c1) == 1) is not stability_interval(r, c1, F3).empty]
    assert off == [], f"off-diagonal classes appeared: {off}"
    empties = [row for row in CENSUS_ROWS if row[3]]
    assert len(empties) == 5 and len(CENSUS_ROWS) - len(empties) == 14


def test_v107_breaks_the_correlation_so_it_is_not_a_theorem():
    # THE load-bearing case.  rho_gen >= 2 does NOT imply a bundle exists:
    # v_107 = (107, (76,25)) on F_3 passes the cheap refuter (rho_gen = 2,
    # E15-M1 / Sec. 21) and still has an EMPTY interval (Sec. 19 / Sec. 24).
    # Anyone substituting rho_gen for stability_interval in certified_bundle
    # would wrongly admit this character.  (The interval is memoized across the
    # session -- test_stability_interval.py computes it too -- so this is
    # ~free in a full run and ~34 s standalone.)
    assert _rho(107, (76, 25)) == 2
    assert stability_interval(107, (76, 25), F3).empty is True


def test_the_dead_path_nodes_are_exactly_the_refuted_low_rank_classes():
    # Cross-check against Sec. 25's M1 ledger: the all-positive 5-step path to
    # v_107 is dead because its rank-2 and rank-5 nodes carry no bundle.  Those
    # nodes are (up to twist) (2,(2,1)) -> (0,1) mod 2 and (5,(4,2)), and both
    # must appear in the refuted half of the sample above.
    assert (2, (2 % 2, 1 % 2)) == (2, (0, 1))
    refuted = {(r, c1) for r, c1, _, empty in CENSUS_ROWS if empty}
    assert (2, (0, 1)) in refuted
    assert (5, (4, 2)) in refuted

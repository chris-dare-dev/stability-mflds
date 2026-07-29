"""E16-M3: the measured cost model of the certification primitive on F_3.

E16-M1 left the certified-path search open at low coverage and recorded that
its bottleneck is the certification primitive, ``stability_interval``, rather
than search breadth.  This script turns that statement from an extrapolation
into a measurement, and it is retained because every figure in CORRECTIONS
Sec. 25.1 comes out of it.

What it does:

1. replay the positive-mode mutation walk of ``scripts/e16_m1_orbit.py`` to
   exhaustion and collect the distinct TWIST CLASSES ``(r, c1 mod r)`` of
   rank >= 2 -- ``certified_bundle`` caches on exactly that key, so the class
   set is the true unit of work (28,993 collections -> 501 classes);
2. time both arms on each class in rank order: the cheap prioritary refuter
   ``generic_prioritary_index`` (~0.02 ms) and ``stability_interval``;
3. fit a power law to the PASSING classes and extrapolate the cost of
   certifying the whole class set.

The three findings it is retained to reproduce:

* **Cost splits by VERDICT, not by rank.**  ``stability_interval`` early-exits
  when the character is not ``is_stable_exceptional`` at the anticanonical
  ``m_0`` and returns EMPTY at once, so refuted classes are much cheaper than
  passing ones (means 12.75 s vs 115.28 s over ranks 2-102).  The gap is a
  narrowing ratio, not a constant -- the EMPTY mean itself rose 3.45 -> 12.75 s
  from rank 71 to 102.
* **``rho_gen = 1``  <=>  interval EMPTY**, perfectly diagonal over every class
  measured (43 / 122, zero off-diagonal).  The cheap battery and the expensive
  primitive are the same obstruction expressed twice, which is why no
  reordering of them can help -- and why the recorded battery-first speed-up is
  worth ~1.04x by wall time, not the ~1.4x that a class-count pruning rate
  suggests.  ``v_107`` is the ONE known off-diagonal entry (rho_gen = 2 with an
  EMPTY interval), and no second one exists below rank 103.
* **Certifying all 501 classes costs ~419 h ~ 17.5 days** single-threaded on the
  fitted curve ``t ~ 5.48e-05 * r^3.44`` (R^2 = 0.965) applied to the real rank
  profile (median 149, max 300).

Budgets are MECHANISMS: ``--wall-cap`` stops the timing phase and writes what it
has; ``--out`` is checkpointed continuously and ``--resume`` picks a partial run
back up, so a long census survives interruption.  Nothing here is a proof --
this is a performance ledger, and the extrapolation beyond the measured rank
range is labelled as such in the output.

Usage:  python scripts/e16_m3_census.py [--wall-cap 14400] [--resume]

Record: CORRECTIONS Sec. 25.1 (this script's numbers), Sec. 25 (the E16-M1/M2
ledger it corrects).
"""

import argparse
import json
import math
import os
import sys
import time
from collections import deque

sys.path.insert(0, __file__.rsplit("scripts", 1)[0])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import e16_m1_orbit as orb                                                # noqa: E402
from fractions import Fraction                                           # noqa: E402
from bridgeland_stability.stability_interval import stability_interval   # noqa: E402
from bridgeland_stability.prioritary import generic_prioritary_index     # noqa: E402

DEFAULT_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "e16_m3_census.json")


def twist_classes(rank_cap: int, coord_cap: int, node_cap: int):
    """The positive-mode orbit walk of E16-M1, collecting twist classes.

    Same filters as ``e16_m1_orbit.main`` in ``--mode positive`` (positive rank,
    integral c2, twist-normalized, coordinate-capped).  The walk EXHAUSTS -- it
    is not budget-truncated -- so the class set is complete for these caps.
    """
    start = orb.standard_collection()
    parent = {start: None}
    queue = deque([start])
    classes, nodes, t0 = set(), 0, time.time()
    while queue and nodes < node_cap:
        coll = queue.popleft()
        nodes += 1
        if nodes % 5000 == 0:
            print(f"  [{nodes} nodes, {len(parent)} seen, {len(classes)} classes, "
                  f"{time.time() - t0:.0f}s]", flush=True)
        for nc, _move in orb.moves(coll):
            if any(abs(w[0]) > rank_cap or not orb.integral_c2(w) or w[0] < 1
                   for w in nc):
                continue
            nc = orb.normalize(nc)
            if any(abs(w[1][0]) > coord_cap or abs(w[1][1]) > coord_cap for w in nc):
                continue
            if nc in parent:
                continue
            parent[nc] = coll
            for w in nc:
                r = w[0]
                if r >= 2:
                    classes.add((r, (w[1][0] % r, w[1][1] % r)))
            queue.append(nc)
    if queue:
        print(f"  WARNING: walk hit the {node_cap} node cap -- class set may be "
              f"incomplete", flush=True)
    print(f"  walk: {nodes} collections expanded, {len(classes)} twist classes "
          f"of rank >= 2, {time.time() - t0:.0f}s", flush=True)
    return sorted(classes)


def measure(classes, wall_cap, out_path, done_rows):
    """Time both arms on each class in rank order, checkpointing as we go."""
    seen = {(x["r"], tuple(x["c1"])) for x in done_rows}
    rows = list(done_rows)
    # monotonic for the budget (immune to wall-clock steps) and perf_counter for
    # the per-class timings: time.time() is ~15.6 ms coarse on Windows, which
    # quantizes the sub-millisecond rho_gen arm to zero and -- with a strict
    # ">" -- lets --wall-cap 0 slip through and start a multi-minute class.
    t_start = time.monotonic()
    for i, (r, c1) in enumerate(classes):
        if (r, c1) in seen:
            continue
        if time.monotonic() - t_start >= wall_cap:
            print(f"  BUDGET EXHAUSTED after {len(rows)}/{len(classes)} classes",
                  flush=True)
            break
        nu = (Fraction(c1[0], r), Fraction(c1[1], r))
        delta = Fraction(1, 2) * (1 - Fraction(1, r * r))
        t0 = time.perf_counter()
        try:
            rho = generic_prioritary_index(nu, delta, orb.S)
        except Exception:                      # outside the Cor 4.17 domain
            rho = None
        t_rho = time.perf_counter() - t0

        t0 = time.perf_counter()
        try:
            empty, err = stability_interval(r, c1, orb.S).empty, None
        except ValueError as exc:              # not potentially exceptional
            empty, err = None, str(exc)[:80]
        t_iv = time.perf_counter() - t0

        rows.append({"r": r, "c1": list(c1), "rho_gen": rho, "t_rho": t_rho,
                     "empty": empty, "t_interval": t_iv, "err": err})
        if t_iv > 5.0 or i % 25 == 0:
            print(f"  [{len(rows)}/{len(classes)}] r={r} c1={c1} rho={rho} "
                  f"empty={empty} interval={t_iv:.2f}s "
                  f"(elapsed {time.monotonic() - t_start:.0f}s)", flush=True)
            _checkpoint(rows, out_path)
    _checkpoint(rows, out_path)
    return rows


def _checkpoint(rows, path):
    with open(path, "w") as fh:
        json.dump(rows, fh)


def _fit(passing):
    """Least-squares power law t = a * r^b on log-log; returns (a, b, R^2)."""
    n = len(passing)
    xs = [math.log(x["r"]) for x in passing]
    ys = [math.log(x["t_interval"]) for x in passing]
    mx, my = sum(xs) / n, sum(ys) / n
    b = (sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
         / sum((xs[i] - mx) ** 2 for i in range(n)))
    a = math.exp(my - b * mx)
    ss_res = sum((ys[i] - (math.log(a) + b * xs[i])) ** 2 for i in range(n))
    ss_tot = sum((y - my) ** 2 for y in ys)
    return a, b, 1 - ss_res / ss_tot


def report(rows, classes):
    ok = [x for x in rows if x["err"] is None]
    if not ok:
        print("\nno classes measured")
        return
    empt = [x for x in ok if x["empty"]]
    pas = [x for x in ok if not x["empty"]]
    tot = sum(x["t_interval"] for x in rows)
    ranks = [r for r, _ in classes]
    print(f"\n=== CENSUS: {len(rows)}/{len(classes)} classes, "
          f"ranks {min(x['r'] for x in rows)}-{max(x['r'] for x in rows)} ===")
    print(f"stability_interval total {tot:.0f}s ({tot / 3600:.2f} h); "
          f"generic_prioritary_index total {sum(x['t_rho'] for x in rows):.3f}s")

    # the contingency table -- the load-bearing observation
    diag_ref = sum(1 for x in ok if x["rho_gen"] == 1 and x["empty"])
    diag_pas = sum(1 for x in ok if x["rho_gen"] != 1 and not x["empty"])
    off = len(ok) - diag_ref - diag_pas
    print(f"\n(rho_gen == 1) x (interval EMPTY): "
          f"{diag_ref} refuted-by-both, {diag_pas} passed-by-both, "
          f"{off} OFF-DIAGONAL")
    if off:
        for x in ok:
            if (x["rho_gen"] == 1) != bool(x["empty"]):
                print(f"  OFF-DIAGONAL r={x['r']} c1={tuple(x['c1'])} "
                      f"rho_gen={x['rho_gen']} empty={x['empty']}  <-- a v_107-like "
                      f"candidate", flush=True)
    else:
        print("  perfectly diagonal: the cheap battery and the interval are the "
              "same obstruction on this range (v_107 is the known exception)")

    for label, grp in (("EMPTY (refuted)", empt), ("PASS  (bundle) ", pas)):
        if grp:
            t = sum(x["t_interval"] for x in grp)
            print(f"{label}: n={len(grp):>4}  total {t:>8.0f}s  "
                  f"mean {t / len(grp):>7.2f}s  max {max(x['t_interval'] for x in grp):>7.1f}s")

    saved = sum(x["t_interval"] for x in ok if x["rho_gen"] == 1)
    print(f"\nbattery-first would skip {saved:.0f}s of {tot:.0f}s = "
          f"{100 * saved / tot:.1f}% -> {tot / max(tot - saved, 1e-9):.2f}x "
          f"(a CLASS-COUNT pruning rate overstates this: the pruned classes are "
          f"the cheap ones)")

    fit_set = [x for x in pas if x["r"] >= 10 and x["t_interval"] > 0]
    if len(fit_set) >= 4:
        a, b, r2 = _fit(fit_set)
        print(f"\nfit on {len(fit_set)} passing classes (rank >= 10): "
              f"t ~ {a:.3e} * r^{b:.2f}  (R^2 = {r2:.3f})")
        frac = len(pas) / len(ok)
        mean_e = (sum(x["t_interval"] for x in empt) / len(empt)) if empt else 0.0
        total = sum(frac * a * r ** b + (1 - frac) * mean_e for r in ranks)
        measured = sum(x["t_interval"] for x in rows)
        print(f"EXTRAPOLATED (not measured) cost of certifying all "
              f"{len(classes)} classes -- ranks to {max(ranks)}, median "
              f"{sorted(ranks)[len(ranks) // 2]}:")
        print(f"  {total:.0f}s = {total / 3600:.0f} h = {total / 86400:.1f} DAYS "
              f"single-threaded ({measured / 3600:.1f} h of it measured)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wall-cap", type=float, default=14400.0,
                    help="seconds for the timing phase; the walk is never capped")
    ap.add_argument("--rank-cap", type=int, default=300)
    ap.add_argument("--coord-cap", type=int, default=4000)
    ap.add_argument("--node-cap", type=int, default=2_000_000)
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--resume", action="store_true",
                    help="reuse the classes already timed in --out")
    args = ap.parse_args()

    print("PHASE 1 - positive-mode orbit walk", flush=True)
    classes = twist_classes(args.rank_cap, args.coord_cap, args.node_cap)

    done = []
    if args.resume and os.path.exists(args.out):
        with open(args.out) as fh:
            done = json.load(fh)
        print(f"resuming: {len(done)} classes already timed", flush=True)

    print(f"\nPHASE 2 - timing {len(classes)} classes "
          f"(wall cap {args.wall_cap:.0f}s)", flush=True)
    rows = measure(classes, args.wall_cap, args.out, done)
    report(rows, classes)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()

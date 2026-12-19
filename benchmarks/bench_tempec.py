"""Benchmarks for tempec-lab: 15 tables, pure Python, seeded.

Run:  python3 benchmarks/bench_tempec.py
"""

import itertools
import random
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tempec_lab.core import *  # noqa: F401,F403


def mean(xs):
    return statistics.mean(xs) if xs else float("nan")


def table(title):
    print(f"\n=== {title} ===")


def main():
    t_start = time.time()
    rng = random.Random(20261219)

    # 1. Oracle agreement + normalisation saving
    table("1. Two oracles agree; normalisation (Lemma 1) saving")
    agree = total = 0
    savings = []
    for und in ["path", "cycle", "tree", "star", "grid", "general"]:
        for _ in range(25):
            g = random_temporal(8, 5, und, 0.6, rng)
            opt, _, _ = oracle_periods(g)
            agree += opt == oracle_snapshots(g)
            total += 1
            seq = maximal_matching_sequence(g)
            norm, _used = g.normalise(seq)
            savings.append(g.sequence_cost(seq) - g.sequence_cost(norm))
    print(f"oracle agreement {agree}/{total}; normalisation saves "
          f"mean {mean(savings):.2f} insertions, max {max(savings)}, "
          f"strictly positive in {sum(s > 0 for s in savings)}/{total}")

    # 2. Path/cycle exact algorithm scaling
    table("2. Path/cycle exact via J (Theorem 3): scaling + check vs oracle")
    for und in ["path", "cycle"]:
        for n, T in [(12, 8), (30, 20), (80, 40), (200, 80)]:
            times, ratios, exact = [], [], 0
            reps = 8 if n <= 30 else 3
            for _ in range(reps):
                g = random_temporal(n, T, und, 0.6, rng)
                t0 = time.time()
                chosen = path_cycle_exact(g)
                times.append(time.time() - t0)
                assert g.is_period_cover(chosen)
                if n <= 12:
                    opt, _, _ = oracle_periods(g)
                    exact += len(chosen) == opt
                _f, unforced, adj = auxiliary_graph_J(g)
                ratios.append(len(unforced) / max(1, len(g.periods())))
            print(f"{und} n={n} T={T}: time {mean(times)*1000:.1f} ms, "
                  f"unforced/periods {mean(ratios):.2f}"
                  + (f", exact {exact}/{reps}" if n <= 12 else ""))

    # 3. Union of local covers by family
    table("3. Union of minimum local covers (Theorem 7, bound 2)")
    for und in ["path", "cycle", "tree", "star", "grid", "general"]:
        ratios = []
        for _ in range(40):
            g = random_temporal(10, 7, und, 0.55, rng)
            opt, _, _ = oracle_periods(g)
            if opt:
                ratios.append(len(union_local_cover(g)) / opt)
        print(f"{und:8s} ratio mean {mean(ratios):.3f} max {max(ratios):.3f}")

    # 4. Local-exchange family (Theorem 13)
    table("4. Local-exchange family: ratio -> 2, exchange barrier")
    for r in range(1, 11):
        g, info = local_exchange_family(r)
        u = len(union_local_cover(g))
        print(f"K_{{r+1,r+1}} r={r}: n_ord={info['n_ordinary']} "
              f"union={u} B={info['B']} OPT={info['opt_formula']} "
              f"ratio={u/info['opt_formula']:.4f}")
    # best cost when h matching periods are forced in (circulant J)
    for shifts, m in [([0, 1, 3], 7), ([0, 1, 3, 7], 9)]:
        r = len(shifts) - 1
        matchings = circulant_bipartite_matchings(m, shifts)
        g, info = local_exchange_family(r, matchings=matchings)
        matching_periods = [p for p in g.periods()
                            if max(p.edge) < info["n_ordinary"]]
        print(f"circulant shifts={shifts} m={m}: B={info['B']} "
              f"OPT={info['opt_formula']}")
        for h in range(0, 4):
            best = None
            for combo in itertools.combinations(matching_periods, h):
                cost, _, _ = oracle_periods(
                    g, forced_in=combo,
                    forbidden=set(matching_periods) - set(combo))
                best = cost if best is None else min(best, cost)
            print(f"  best cost using exactly h={h} matching periods: {best} "
                  f"(B={info['B']}, diff {best - info['B']:+d})")

    # 5. LP rounding
    table("5. LP rounding (Theorem 8): ratio, integrality gap, ell")
    for und in ["tree", "grid", "general"]:
        ratios, gaps, bounds, ells = [], [], [], []
        for _ in range(30):
            g = random_temporal(10, 7, und, 0.55, rng)
            opt, _, _ = oracle_periods(g)
            chosen, Z, bound = lp_rounding(g)
            if opt:
                ratios.append(len(chosen) / opt)
                gaps.append(opt / Z if Z else 1.0)
                bounds.append(bound / opt)
                ells.append(g.ell())
        print(f"{und:8s} ratio mean {mean(ratios):.3f} max {max(ratios):.3f}; "
              f"OPT/Z mean {mean(gaps):.3f} max {max(gaps):.3f}; "
              f"bound/OPT mean {mean(bounds):.3f}; ell mean {mean(ells):.1f}")
    for p_active in [0.3, 0.5, 0.7, 0.9]:
        ratios, gaps, ells = [], [], []
        for _ in range(25):
            g = random_temporal(10, 10, "general", p_active, rng)
            opt, _, _ = oracle_periods(g)
            chosen, Z, _b = lp_rounding(g)
            if opt:
                ratios.append(len(chosen) / opt)
                gaps.append(opt / Z if Z else 1.0)
                ells.append(g.ell())
        print(f"p_active={p_active}: ell mean {mean(ells):.1f} "
              f"2-1/(2ell)={2 - 1/(2*max(mean(ells),1)):.3f} "
              f"ratio mean {mean(ratios):.3f} max {max(ratios):.3f} "
              f"OPT/Z mean {mean(gaps):.3f}")

    # 6. Edge-colouring approximation
    table("6. Edge-colouring approx (Proposition 12)")
    for und in ["tree", "grid", "general"]:
        ratios, colours, deltas = [], [], []
        for _ in range(30):
            g = random_temporal(10, 7, und, 0.55, rng)
            opt, _, _ = oracle_periods(g)
            chosen, nc = edge_colour_approx(g)
            if opt:
                ratios.append(len(chosen) / opt)
                colours.append(nc)
                deltas.append(g.delta_underlying())
        print(f"{und:8s} ratio mean {mean(ratios):.3f} max {max(ratios):.3f}; "
              f"colours mean {mean(colours):.1f} Delta_U mean "
              f"{mean(deltas):.1f} bound 2-1/(Delta_U+1)="
              f"{2 - 1/(mean(deltas)+1):.3f}")

    # 7. Tree star approximation + Lemma 9 slack
    table("7. Tree 55/28 approx (Theorem 10, truncated Lemma 9 lists)")
    print(f"55/28 = {55/28:.4f}")
    for rounds in [5, 20, 60]:
        ratios = []
        for _ in range(15):
            g = random_temporal(10, 6, "tree", 0.6, rng)
            opt, _, _ = oracle_periods(g)
            if opt:
                ratios.append(len(tree_star_approx(g, rounds=rounds)) / opt)
        print(f"rounds={rounds}: ratio mean {mean(ratios):.3f} "
              f"max {max(ratios):.3f}")
    for rounds in [5, 20, 60, 200]:
        slacks = []
        for _ in range(8):
            g = random_temporal(9, 7, "tree", 0.65, rng)
            v = max(range(g.n), key=lambda w: len(g.incident_periods(w)))
            if not g.incident_periods(v):
                continue
            parent_edge = g.incident_periods(v)[0].edge
            lst = lemma9_list(g, v, parent_edge, rounds=rounds)
            slacks.append(lemma9_slack(g, v, parent_edge, lst))
        print(f"Lemma 9 slack rounds={rounds}: mean {mean(slacks):+.3f} "
              f"max {max(slacks):+.3f} (<=0 satisfies the lemma)")

    # 8. Max-3SAT reduction identity
    table("8. Radius-3 tree reduction (Theorem 4): OPT = 9q + 3M - s*")
    for q in range(3, 7):
        reps = 5
        nodes_list, times, ok = [], [], 0
        for _ in range(reps):
            clauses = random_3sat(q, 5, rng)
            g, info = max3sat_tree_reduction(clauses, 5)
            t0 = time.time()
            opt, _, nodes = oracle_periods(g)
            times.append(time.time() - t0)
            nodes_list.append(nodes)
            ok += opt == info["opt_formula"]
        print(f"q={q}: identity holds {ok}/{reps}, oracle nodes mean "
              f"{mean(nodes_list):.0f} max {max(nodes_list)}, "
              f"time mean {mean(times):.2f}s")

    # 9. Baselines
    table("9. Baselines vs OPT (general underlying, n=10 T=8)")
    names = ["snapshot-opt", "keep-repair", "matching", "greedy-period",
             "union-local", "union+1exch", "lp-round", "edge-colour"]
    ratios = {name: [] for name in names}
    for _ in range(25):
        g = random_temporal(10, 8, "general", 0.55, rng)
        opt, _, _ = oracle_periods(g)
        if not opt:
            continue
        ratios["snapshot-opt"].append(
            g.sequence_cost(snapshot_optimal_sequence(g)) / opt)
        ratios["keep-repair"].append(
            g.sequence_cost(keep_and_repair_sequence(g)) / opt)
        ratios["matching"].append(
            g.sequence_cost(maximal_matching_sequence(g)) / opt)
        ratios["greedy-period"].append(len(greedy_period_cover(g)) / opt)
        u = union_local_cover(g)
        ratios["union-local"].append(len(u) / opt)
        ratios["union+1exch"].append(
            len(local_search_exchange(g, u)) / opt)
        ratios["lp-round"].append(len(lp_rounding(g)[0]) / opt)
        ratios["edge-colour"].append(len(edge_colour_approx(g)[0]) / opt)
    for name in names:
        print(f"{name:14s} ratio mean {mean(ratios[name]):.3f} "
              f"max {max(ratios[name]):.3f}")

    # 10. Adversarial hill climbing
    table("10. Adversarial hill-climb (flip activity, maximise ratio)")
    for und in ["tree", "general"]:
        bests = []
        for _ in range(3):
            best, _g = hill_climb_ratio(8, 6, und, 0.55, rng, steps=80)
            bests.append(best)
        print(f"union-local/{und}: best ratios "
              f"{[round(b, 3) for b in bests]}")
    def snap_scorer(g):
        opt, _, _ = oracle_periods(g)
        if not opt:
            return 0.0
        return g.sequence_cost(snapshot_optimal_sequence(g)) / opt
    bests = []
    for _ in range(3):
        best, _g = hill_climb_ratio(8, 6, "general", 0.55, rng,
                                    steps=80, scorer=snap_scorer)
        bests.append(best)
    print(f"snapshot-opt/general: best ratios {[round(b, 3) for b in bests]}")

    # 11. Parameters vs hardness
    table("11. Parameters k (branching), ell, Delta vs gap / oracle nodes")
    for und in ["path", "tree", "general"]:
        ks, gaps, nodes_list = [], [], []
        for _ in range(25):
            g = random_temporal(11, 7, und, 0.55, rng)
            opt, _, nodes = oracle_periods(g)
            Z, _x = solve_covering_lp(g)
            ks.append(len(g.branching_vertices()))
            gaps.append(opt / Z if Z else 1.0)
            nodes_list.append(nodes)
        print(f"{und:8s} k mean {mean(ks):.1f} OPT/Z mean {mean(gaps):.3f} "
              f"oracle nodes mean {mean(nodes_list):.0f} "
              f"max {max(nodes_list)}")

    # 12. Oracle scaling
    table("12. Oracle branch-and-bound scaling")
    for n, T in [(8, 5), (10, 7), (12, 8), (14, 10)]:
        nodes_list, times, periods = [], [], []
        for _ in range(12):
            g = random_temporal(n, T, "general", 0.5, rng)
            t0 = time.time()
            _opt, _c, nodes = oracle_periods(g)
            times.append(time.time() - t0)
            nodes_list.append(nodes)
            periods.append(len(g.periods()))
        print(f"n={n} T={T}: periods mean {mean(periods):.0f} nodes mean "
              f"{mean(nodes_list):.0f} max {max(nodes_list)} time mean "
              f"{mean(times)*1000:.0f} ms max {max(times)*1000:.0f} ms")

    # 13. Forced periods
    table("13. Forced periods: share of periods and of OPT")
    for und in ["path", "tree", "grid", "general"]:
        share_p, share_opt = [], []
        for _ in range(30):
            g = random_temporal(10, 7, und, 0.55, rng)
            opt, _, _ = oracle_periods(g)
            if g.periods() and opt:
                share_p.append(len(g.forced_periods()) / len(g.periods()))
                share_opt.append(len(g.forced_periods()) / opt)
        print(f"{und:8s} forced/periods {mean(share_p):.2f} "
              f"forced/OPT {mean(share_opt):.2f}")

    # 14. Temporal saving vs static, period lengths
    table("14. OPT vs sum of static minima; period-length structure")
    for p_active in [0.3, 0.5, 0.7, 0.9]:
        saving, lens, opts = [], [], []
        for _ in range(25):
            g = random_temporal(10, 10, "general", p_active, rng)
            opt, _, _ = oracle_periods(g)
            static_sum = sum(min_static_cover_size(g.n, snap)
                             for snap in g.snapshots)
            if static_sum:
                saving.append(opt / static_sum)
            lens.extend(p.length for p in g.periods())
            opts.append(opt)
        print(f"p_active={p_active}: OPT/sum-static mean {mean(saving):.3f} "
              f"period length mean {mean(lens):.2f} OPT mean {mean(opts):.1f}")

    # 15. Multiplicity of minimum local covers
    table("15. Minimum local covers: multiplicity and union variance")
    mult, union_spread = [], []
    for _ in range(20):
        g = random_temporal(8, 5, "general", 0.55, rng)
        per_vertex = []
        for v in range(g.n):
            minima = min_local_covers(g, v)
            per_vertex.append(minima)
            mult.append(len(minima))
        costs = []
        for _ in range(30):
            chosen = set()
            for minima in per_vertex:
                chosen |= minima[rng.randrange(len(minima))]
            costs.append(len(chosen))
        union_spread.append(max(costs) - min(costs))
    print(f"min local covers per vertex: mean {mean(mult):.1f} "
          f"max {max(mult)}; union cost spread over random choices: "
          f"mean {mean(union_spread):.1f} max {max(union_spread)}")

    print(f"\ntotal benchmark time {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()

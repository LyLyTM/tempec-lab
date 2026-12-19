import itertools
import random
import unittest

from tempec_lab.core import (
    TemporalGraph, Period, oracle_periods, oracle_snapshots,
    greedy_local_cover, weighted_local_cover, enumerate_local_covers,
    min_local_covers, union_local_cover, local_minima,
    solve_covering_lp, lp_rounding, path_cycle_exact,
    auxiliary_graph_J, greedy_edge_colouring, edge_colour_approx,
    lemma9_list, lemma9_slack, tree_star_approx,
    snapshot_optimal_sequence, keep_and_repair_sequence,
    maximal_matching_sequence, greedy_period_cover,
    local_search_exchange, prune_redundant, lower_bounds,
    random_temporal, temporal_from_periods, local_exchange_family,
    circulant_bipartite_matchings, max3sat_tree_reduction, random_3sat,
    min_static_cover_size,
)


def small_graph():
    # triangle edges rotating: each snapshot one edge
    return TemporalGraph(3, [{(0, 1)}, {(1, 2)}, {(0, 2)}])


class TestBasics(unittest.TestCase):
    def test_periods_merge_and_split(self):
        g = TemporalGraph(2, [{(0, 1)}, {(0, 1)}, set(), {(0, 1)}])
        ps = g.periods()
        self.assertEqual([(p.s, p.z) for p in ps], [(0, 1), (3, 3)])
        self.assertEqual(g.ell(), 2)

    def test_demands_skip_isolated(self):
        g = small_graph()
        self.assertEqual(len(g.demands()), 6)
        self.assertEqual(g.demand_times(0), [0, 2])

    def test_sequence_cost(self):
        seq = [frozenset({(0, 1)}), frozenset({(0, 1), (1, 2)}),
               frozenset({(1, 2)})]
        self.assertEqual(TemporalGraph.sequence_cost(seq), 2)

    def test_normalisation_never_hurts(self):
        rng = random.Random(7)
        for _ in range(30):
            g = random_temporal(7, 6, "general", 0.5, rng)
            seq = keep_and_repair_sequence(g)
            norm, used = g.normalise(seq)
            self.assertTrue(g.is_sequence_cover(norm))
            self.assertLessEqual(g.sequence_cost(norm),
                                 g.sequence_cost(seq))
            self.assertEqual(g.sequence_cost(norm), len(used))

    def test_forced_periods_in_every_optimum(self):
        rng = random.Random(3)
        for _ in range(30):
            g = random_temporal(8, 5, "tree", 0.6, rng)
            opt, chosen, _ = oracle_periods(g)
            self.assertTrue(set(g.forced_periods()) <= chosen)


class TestOracles(unittest.TestCase):
    def test_oracles_agree(self):
        rng = random.Random(11)
        for und in ["path", "cycle", "tree", "star", "grid", "general"]:
            for _ in range(15):
                g = random_temporal(8, 5, und, 0.6, rng)
                opt, chosen, _ = oracle_periods(g)
                self.assertEqual(opt, oracle_snapshots(g))
                self.assertTrue(g.is_period_cover(chosen))
                self.assertEqual(len(chosen), opt)

    def test_empty_and_single(self):
        g = TemporalGraph(3, [set(), set()])
        self.assertEqual(oracle_periods(g)[0], 0)
        g = TemporalGraph(2, [{(0, 1)}])
        self.assertEqual(oracle_periods(g)[0], 1)

    def test_static_cover(self):
        self.assertEqual(min_static_cover_size(4, {(0, 1), (2, 3)}), 2)
        self.assertEqual(min_static_cover_size(3, {(0, 1), (1, 2)}), 2)


class TestLocalCovers(unittest.TestCase):
    def test_greedy_local_is_minimum(self):
        rng = random.Random(5)
        for _ in range(40):
            g = random_temporal(8, 6, "general", 0.55, rng)
            for v in range(g.n):
                greedy = greedy_local_cover(g, v)
                minima = min_local_covers(g, v)
                self.assertEqual(len(greedy), len(minima[0]))

    def test_weighted_local_matches_brute(self):
        rng = random.Random(6)
        for _ in range(25):
            g = random_temporal(7, 5, "tree", 0.6, rng)
            v = rng.randrange(g.n)
            weights = {p: rng.random() * 2 for p in g.incident_periods(v)}
            cover, value = weighted_local_cover(g, v, weights)
            brute = min(sum(weights[p] for p in c)
                        for c in enumerate_local_covers(g, v))
            self.assertAlmostEqual(value, brute, places=9)

    def test_union_local_two_approx(self):
        rng = random.Random(9)
        for und in ["path", "tree", "grid", "general"]:
            for _ in range(20):
                g = random_temporal(9, 6, und, 0.55, rng)
                opt, _, _ = oracle_periods(g)
                u = union_local_cover(g)
                self.assertTrue(g.is_period_cover(u))
                self.assertLessEqual(len(u), 2 * opt)
                self.assertLessEqual(sum(local_minima(g)), 2 * opt)


class TestLP(unittest.TestCase):
    def test_lp_feasible_and_bounded(self):
        rng = random.Random(13)
        for _ in range(30):
            g = random_temporal(8, 5, "general", 0.55, rng)
            Z, x = solve_covering_lp(g)
            opt, _, _ = oracle_periods(g)
            self.assertLessEqual(Z, opt + 1e-6)
            self.assertAlmostEqual(Z, sum(x.values()), places=6)
            for (v, t) in g.demands():
                cover = sum(val for p, val in x.items()
                            if v in p.edge and p.covers_time(t))
                self.assertGreaterEqual(cover, 1 - 1e-6)

    def test_lp_rounding_bound(self):
        rng = random.Random(17)
        for und in ["path", "tree", "grid", "general"]:
            for _ in range(15):
                g = random_temporal(9, 6, und, 0.55, rng)
                chosen, Z, bound = lp_rounding(g)
                opt, _, _ = oracle_periods(g)
                self.assertTrue(g.is_period_cover(chosen))
                self.assertLessEqual(len(chosen), bound + 1e-6)
                ell = max(g.ell(), 1)
                self.assertLessEqual(len(chosen),
                                     (2 - 1 / (2 * ell)) * opt + 1e-6)

    def test_lp_rounding_any_order(self):
        rng = random.Random(19)
        g = random_temporal(9, 6, "general", 0.5, rng)
        _Z, x = solve_covering_lp(g)
        for _ in range(10):
            order = list(range(g.n))
            rng.shuffle(order)
            chosen, Z, bound = lp_rounding(g, order=order, x=x)
            self.assertTrue(g.is_period_cover(chosen))
            self.assertLessEqual(len(chosen), bound + 1e-6)


class TestPathCycle(unittest.TestCase):
    def test_exact_on_path_cycle(self):
        rng = random.Random(23)
        for und in ["path", "cycle"]:
            for n in (5, 8, 12):
                for _ in range(15):
                    g = random_temporal(n, 7, und, 0.6, rng)
                    opt, _, _ = oracle_periods(g)
                    chosen = path_cycle_exact(g)
                    self.assertTrue(g.is_period_cover(chosen))
                    self.assertEqual(len(chosen), opt)

    def test_J_components_are_paths_or_cycles(self):
        rng = random.Random(29)
        for und in ["path", "cycle"]:
            for _ in range(20):
                g = random_temporal(10, 6, und, 0.6, rng)
                _f, _u, adj = auxiliary_graph_J(g)
                self.assertTrue(all(len(nb) <= 2 for nb in adj.values()))


class TestEdgeColour(unittest.TestCase):
    def test_colouring_proper(self):
        rng = random.Random(31)
        g = random_temporal(10, 4, "general", 0.7, rng)
        colour = greedy_edge_colouring(g.underlying_edges())
        for e1, e2 in itertools.combinations(colour, 2):
            if set(e1) & set(e2):
                self.assertNotEqual(colour[e1], colour[e2])

    def test_edge_colour_bound(self):
        rng = random.Random(37)
        for und in ["tree", "grid", "general"]:
            for _ in range(15):
                g = random_temporal(8, 5, und, 0.6, rng)
                opt, _, _ = oracle_periods(g)
                chosen, nc = edge_colour_approx(g)
                self.assertTrue(g.is_period_cover(chosen))
                if opt:
                    self.assertLessEqual(len(chosen),
                                         (2 - 1 / nc) * opt + 1e-6)


class TestTreeStar(unittest.TestCase):
    def test_feasible_and_beats_two(self):
        rng = random.Random(41)
        for _ in range(12):
            g = random_temporal(9, 5, "tree", 0.6, rng)
            opt, _, _ = oracle_periods(g)
            chosen = tree_star_approx(g, rounds=40)
            self.assertTrue(g.is_period_cover(chosen))
            self.assertLessEqual(len(chosen), 2 * opt)

    def test_lemma9_list_slack_shrinks(self):
        rng = random.Random(43)
        g = random_temporal(8, 6, "tree", 0.65, rng)
        # pick a vertex with a parent edge in some rooting: use any
        # incident edge as the designated parent edge
        v = max(range(g.n), key=lambda w: len(g.incident_periods(w)))
        parent_edge = g.incident_periods(v)[0].edge
        short = lemma9_list(g, v, parent_edge, rounds=5)
        long = lemma9_list(g, v, parent_edge, rounds=200)
        self.assertLessEqual(lemma9_slack(g, v, parent_edge, long),
                             lemma9_slack(g, v, parent_edge, short) + 1e-9)


class TestFamilies(unittest.TestCase):
    def test_local_exchange_identity(self):
        for r in range(1, 6):
            g, info = local_exchange_family(r)
            u = union_local_cover(g)
            self.assertEqual(len(u), info["B"])
            self.assertTrue(g.is_period_cover(u))
            if r <= 3:
                opt, _, _ = oracle_periods(g)
                self.assertEqual(opt, info["opt_formula"])

    def test_local_exchange_circulant(self):
        matchings = circulant_bipartite_matchings(7, [0, 1, 3])
        g, info = local_exchange_family(2, matchings=matchings)
        self.assertEqual(len(union_local_cover(g)), info["B"])
        opt, _, _ = oracle_periods(g)
        self.assertEqual(opt, info["opt_formula"])

    def test_local_exchange_barrier(self):
        # Theorem 13: introducing 1..b matching periods strictly
        # increases cost over the union of minimum local covers.
        matchings = circulant_bipartite_matchings(7, [0, 1, 3])
        g, info = local_exchange_family(2, matchings=matchings)
        mp = [p for p in g.periods() if max(p.edge) < info["n_ordinary"]]
        for h in (1, 2):
            best = min(
                oracle_periods(g, forced_in=c,
                               forbidden=set(mp) - set(c))[0]
                for c in itertools.combinations(mp, h))
            self.assertGreater(best, info["B"])

    def test_max3sat_reduction_identity(self):
        rng = random.Random(47)
        for q in range(3, 7):
            clauses = random_3sat(q, 5, rng)
            g, info = max3sat_tree_reduction(clauses, 5)
            opt, _, _ = oracle_periods(g)
            self.assertEqual(opt, info["opt_formula"])
            # underlying graph is a tree of radius 3
            self.assertEqual(len(g.underlying_edges()), g.n - 1)


class TestBaselines(unittest.TestCase):
    def test_baselines_feasible(self):
        rng = random.Random(53)
        for _ in range(20):
            g = random_temporal(8, 6, "general", 0.55, rng)
            opt, _, _ = oracle_periods(g)
            for seq in (snapshot_optimal_sequence(g),
                        keep_and_repair_sequence(g),
                        maximal_matching_sequence(g)):
                self.assertTrue(g.is_sequence_cover(seq))
                self.assertGreaterEqual(g.sequence_cost(seq), opt)
            greedy = greedy_period_cover(g)
            self.assertTrue(g.is_period_cover(greedy))
            improved = local_search_exchange(g, union_local_cover(g))
            self.assertTrue(g.is_period_cover(improved))
            self.assertLessEqual(len(improved),
                                 len(union_local_cover(g)))
            self.assertGreaterEqual(len(improved), opt)

    def test_prune_and_lower_bounds(self):
        rng = random.Random(59)
        for _ in range(15):
            g = random_temporal(8, 5, "tree", 0.6, rng)
            opt, _, _ = oracle_periods(g)
            pruned = prune_redundant(g, set(g.periods()))
            self.assertTrue(g.is_period_cover(pruned))
            for name, val in lower_bounds(g).items():
                self.assertLessEqual(val, opt + 1e-6, name)


if __name__ == "__main__":
    unittest.main()

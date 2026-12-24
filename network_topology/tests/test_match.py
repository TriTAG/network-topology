import importlib.metadata
import unittest
from dataclasses import FrozenInstanceError

import networkx as nx
import numpy as np
from shapely.geometry import LineString, Point

from network_topology import (
    MatchedRoute,
    SampleMatch,
    getMatchedRoutes,
    getNetworkTopology,
    match_routes_detailed,
)
from network_topology.match import (
    Candidate,
    GraphRouter,
    _build_trellis,
    _prune_short_bounces,
    _sample_polyline,
    _viterbi_search,
)


def _line_graph(coords, bidirectional=False):
    dg = nx.MultiDiGraph()
    for idx, (x, y) in enumerate(coords):
        dg.add_node(idx, x=x, y=y)
    for u, v in zip(range(len(coords) - 1), range(1, len(coords))):
        geom = LineString([coords[u], coords[v]])
        dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)
        if bidirectional:
            rev = LineString([coords[v], coords[u]])
            dg.add_edge(v, u, geom=rev, length=rev.length, terminal=False)
    return dg


class MatchTestCase(unittest.TestCase):

    def test_package_exposes_metadata_version(self):
        import network_topology

        self.assertEqual(
            network_topology.__version__,
            importlib.metadata.version('network-topology'),
        )
        self.assertTrue(network_topology.__version__)

    def test_match_routes_detailed_returns_provenance_and_matches_wrapper(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0)])
        routes = {
            'multi': LineString([[0.0, 5.0], [300.0, 5.0]]),
            'single': LineString([[20.0, 2.0], [80.0, 2.0]]),
        }

        detailed = match_routes_detailed(routes, dg, increment=60.0, scope=30.0)
        legacy = getMatchedRoutes(routes, dg, increment=60.0, scope=30.0)

        self.assertEqual({k: mr.path for k, mr in detailed.items()}, legacy)

        multi = detailed['multi']
        self.assertIsInstance(multi, MatchedRoute)
        self.assertEqual(multi.path, [(0, 1, 0), (1, 2, 0), (2, 3, 0)])
        self.assertGreaterEqual(len(multi.sample_matches), 2)
        self.assertEqual(multi.sample_matches[0].sample_distance, 0.0)
        self.assertEqual(multi.sample_matches[-1].sample_distance, 300.0)

        dists = [sm.sample_distance for sm in multi.sample_matches]
        self.assertEqual(dists, sorted(dists))
        for sm in multi.sample_matches:
            self.assertIsInstance(sm, SampleMatch)
            self.assertAlmostEqual(sm.distance, 5.0)
            self.assertAlmostEqual(sm.point.x, sm.sample_distance)
            self.assertAlmostEqual(sm.point.y, 5.0)
            self.assertIsNotNone(sm.path_index)
            self.assertEqual(multi.path[sm.path_index], sm.segment)
            expected_offset = sm.sample_distance - sm.segment[0] * 100.0
            self.assertAlmostEqual(sm.offset, expected_offset)

        single = detailed['single']
        self.assertEqual(single.path, [(0, 1, 0)])
        self.assertEqual(len(single.sample_matches), 2)
        self.assertEqual(single.sample_matches[0].sample_distance, 0.0)
        self.assertEqual(single.sample_matches[-1].sample_distance, 60.0)
        for sm in single.sample_matches:
            self.assertEqual(sm.segment, (0, 1, 0))
            self.assertEqual(sm.path_index, 0)
            self.assertAlmostEqual(sm.distance, 2.0)

        with self.assertRaises(FrozenInstanceError):
            single.sample_matches[0].path_index = 1
        with self.assertRaises(FrozenInstanceError):
            single.path = []

    def test_match_routes_detailed_terminal_stripping_sets_none_and_shifts_indices(self):
        dg = nx.MultiDiGraph()
        coords = [(0.0, 0.0), (50.0, 0.0), (150.0, 0.0), (250.0, 0.0), (300.0, 0.0)]
        for idx, (x, y) in enumerate(coords):
            dg.add_node(idx, x=x, y=y)
        for u, v, is_term in [
            (0, 1, True),
            (1, 2, False),
            (2, 3, False),
            (3, 4, True),
        ]:
            geom = LineString([coords[u], coords[v]])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=is_term)

        only_term = nx.MultiDiGraph()
        only_term.add_node(0, x=0.0, y=0.0)
        only_term.add_node(1, x=50.0, y=0.0)
        tgeom = LineString([(0.0, 0.0), (50.0, 0.0)])
        only_term.add_edge(0, 1, geom=tgeom, length=tgeom.length, terminal=True)

        route = LineString([(0.0, 0.0), (300.0, 0.0)])
        mr = match_routes_detailed({'r': route}, dg, increment=60.0, scope=30.0)['r']
        legacy = getMatchedRoutes({'r': route}, dg, increment=60.0, scope=30.0)['r']

        self.assertEqual(mr.path, legacy)
        self.assertEqual(mr.path, [(1, 2, 0), (2, 3, 0)])
        self.assertEqual(mr.sample_matches[0].segment, (0, 1, 0))
        self.assertIsNone(mr.sample_matches[0].path_index)
        self.assertEqual(mr.sample_matches[-1].segment, (3, 4, 0))
        self.assertIsNone(mr.sample_matches[-1].path_index)

        kept = [sm for sm in mr.sample_matches if sm.path_index is not None]
        self.assertGreaterEqual(len(kept), 1)
        for sm in kept:
            self.assertEqual(mr.path[sm.path_index], sm.segment)
        self.assertIn(0, {sm.path_index for sm in kept})
        self.assertIn(1, {sm.path_index for sm in kept})

        empty_mr = match_routes_detailed(
            {'t': LineString([(0.0, 0.0), (50.0, 0.0)])},
            only_term,
            increment=60.0,
            scope=30.0,
        )['t']
        self.assertEqual(empty_mr.path, [])
        self.assertEqual(len(empty_mr.sample_matches), 2)
        self.assertTrue(all(sm.path_index is None for sm in empty_mr.sample_matches))

    def test_match_routes_detailed_short_bounce_pruning_sets_none_and_shifts_indices(self):
        dg = _line_graph(
            [(0.0, 0.0), (100.0, 0.0), (160.0, 0.0), (260.0, 0.0)],
            bidirectional=True,
        )
        route = LineString([
            (0.0, 0.0),
            (100.0, 0.0),
            (160.0, 0.0),
            (100.0, 0.0),
            (160.0, 0.0),
            (260.0, 0.0),
        ])
        mr = match_routes_detailed({'b': route}, dg, increment=25.0, scope=15.0)['b']
        legacy = getMatchedRoutes({'b': route}, dg, increment=25.0, scope=15.0)['b']

        self.assertEqual(mr.path, legacy)
        self.assertEqual(mr.path, [(0, 1, 0), (1, 2, 0), (2, 3, 0)])

        pruned = [sm for sm in mr.sample_matches if sm.path_index is None]
        self.assertGreaterEqual(len(pruned), 2)
        self.assertEqual(
            {(sm.segment) for sm in pruned},
            {(1, 2, 0), (2, 1, 0)},
        )
        for sm in mr.sample_matches:
            if sm.path_index is not None:
                self.assertEqual(mr.path[sm.path_index], sm.segment)
        self.assertEqual(mr.sample_matches[0].path_index, 0)
        self.assertEqual(mr.sample_matches[-1].path_index, 2)
        kept_mid = [
            sm for sm in mr.sample_matches
            if sm.segment == (1, 2, 0) and sm.path_index is not None
        ]
        self.assertGreaterEqual(len(kept_mid), 1)
        self.assertTrue(all(sm.path_index == 1 for sm in kept_mid))

        bounce_only_dg = _line_graph([(0.0, 0.0), (60.0, 0.0)], bidirectional=True)
        bounce_only = LineString([(0.0, 0.0), (60.0, 0.0), (0.0, 0.0)])
        empty_mr = match_routes_detailed(
            {'bb': bounce_only}, bounce_only_dg, increment=20.0, scope=5.0
        )['bb']
        self.assertEqual(empty_mr.path, [])
        self.assertGreaterEqual(len(empty_mr.sample_matches), 2)
        self.assertTrue(all(sm.path_index is None for sm in empty_mr.sample_matches))

    def test_match_routes_detailed_empty_and_unmatched_inputs(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0)])
        self.assertEqual(match_routes_detailed({}, dg), {})

        empty_graph = nx.MultiDiGraph()
        res_empty = match_routes_detailed(
            {'r': LineString([(0.0, 0.0), (100.0, 0.0)])},
            empty_graph,
            increment=50.0,
            scope=30.0,
        )
        self.assertEqual(res_empty['r'], MatchedRoute(path=[], sample_matches=[]))

        res_far = match_routes_detailed(
            {'far': LineString([(0.0, 500.0), (100.0, 500.0)])},
            dg,
            increment=50.0,
            scope=30.0,
        )
        self.assertEqual(res_far['far'], MatchedRoute(path=[], sample_matches=[]))
        self.assertEqual(
            getMatchedRoutes(
                {'far': LineString([(0.0, 500.0), (100.0, 500.0)])},
                dg,
                increment=50.0,
                scope=30.0,
            ),
            {'far': []},
        )

    def test_match_routes_detailed_topology_invariants(self):
        lines = [
            LineString([[0, 0], [0, 300]]),
            LineString([[0, 150], [250, 150]]),
        ]
        dg = getNetworkTopology(lines, turnThreshold=30, thickness=10)
        routes = {
            'branch': LineString([[0, 0], [0, 150], [250, 150]]),
        }
        detailed = match_routes_detailed(routes, dg, increment=50.0, scope=30.0)
        legacy = getMatchedRoutes(routes, dg, increment=50.0, scope=30.0)
        mr = detailed['branch']
        self.assertEqual(mr.path, legacy['branch'])
        self.assertGreaterEqual(len(mr.sample_matches), 2)
        dists = [sm.sample_distance for sm in mr.sample_matches]
        self.assertEqual(dists, sorted(dists))
        self.assertEqual(dists[0], 0.0)
        self.assertAlmostEqual(dists[-1], routes['branch'].length)
        for sm in mr.sample_matches:
            if sm.path_index is not None:
                self.assertEqual(mr.path[sm.path_index], sm.segment)

    def test_get_matched_routes_topology(self):
        lines = [
            LineString([[0, 0], [0, 300]]),
            LineString([[0, 150], [250, 150]]),
        ]
        dg = getNetworkTopology(lines, turnThreshold=30, thickness=10)
        routes = {
            'branch': LineString([[0, 0], [0, 150], [250, 150]]),
        }
        matched = getMatchedRoutes(routes, dg, increment=50.0, scope=30.0)
        path = matched['branch']
        self.assertGreaterEqual(len(path), 2)
        for u, v, key in path:
            self.assertTrue(dg.has_edge(u, v, key))
        for (_, v1, _), (u2, _, _) in zip(path[:-1], path[1:]):
            self.assertEqual(v1, u2)

    def test_get_matched_routes_deterministic_without_global_rng(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0)])
        routes = {'line': LineString([[0.0, 0.0], [300.0, 0.0]])}

        np.random.seed(12345)
        before_val = np.random.random()
        np.random.seed(12345)

        first = getMatchedRoutes(routes, dg, increment=60.0, scope=30.0)
        after_val = np.random.random()
        # Global NumPy RNG state was not touched by getMatchedRoutes
        self.assertEqual(before_val, after_val)

        np.random.seed(99999)
        second = getMatchedRoutes(routes, dg, increment=60.0, scope=30.0)
        self.assertEqual(first, second)

    def test_get_matched_routes_multi_hop_astar(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0)])

        matched = getMatchedRoutes(
            {'line': LineString([[0.0, 0.0], [300.0, 0.0]])},
            dg,
            increment=250.0,
            scope=30.0,
        )
        self.assertEqual(matched['line'], [(0, 1, 0), (1, 2, 0), (2, 3, 0)])

    def test_graph_router_symmetric_vs_directed_routing(self):
        coords = [(0.0, 0.0), (10.0, 0.0), (20.0, 0.0)]

        bidir = _line_graph(coords, bidirectional=True)
        sym_router = GraphRouter(bidir)
        self.assertTrue(sym_router.is_symmetric)
        self.assertEqual(sym_router.route(0, 2), (20.0, [(0, 1, 0), (1, 2, 0)]))
        self.assertEqual(sym_router.route(2, 0), (20.0, [(2, 1, 0), (1, 0, 0)]))
        self.assertEqual(sym_router.distance_and_hops(2, 0), (20.0, 2))

        one_way = _line_graph(coords, bidirectional=False)
        dir_router = GraphRouter(one_way)
        self.assertFalse(dir_router.is_symmetric)
        self.assertEqual(dir_router.route(0, 2), (20.0, [(0, 1, 0), (1, 2, 0)]))
        self.assertEqual(dir_router.route(2, 0), (float('inf'), []))
        self.assertEqual(dir_router.distance_and_hops(2, 0), (float('inf'), 0))

    def test_graph_router_candidate_route_distance_and_unreachable(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0), (400.0, 0.0)])
        dg.add_node(5, x=0.0, y=500.0)
        dg.add_node(6, x=100.0, y=500.0)
        geom56 = LineString([(0.0, 500.0), (100.0, 500.0)])
        dg.add_edge(5, 6, geom=geom56, length=geom56.length, terminal=False)

        router = GraphRouter(dg)
        c0 = Candidate(segment=(0, 1, 0), measurement=Point(50.0, 0.0), offset=50.0, remaining=50.0)
        c2 = Candidate(segment=(2, 3, 0), measurement=Point(250.0, 0.0), offset=50.0, remaining=50.0)
        dist, hops = router.candidate_route_distance(c0, c2)
        self.assertAlmostEqual(dist, 200.0)
        self.assertEqual(hops, 2)

        c_iso = Candidate(segment=(5, 6, 0), measurement=Point(50.0, 500.0), offset=50.0, remaining=50.0)
        dist_inf, _ = router.candidate_route_distance(c0, c_iso)
        self.assertEqual(dist_inf, float('inf'))

    def test_graph_router_cache_bounds_and_no_graph_mutation(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0)])
        dg.add_node(10, x=0.0, y=500.0)
        dg.add_node(20, x=100.0, y=500.0)

        router = GraphRouter(dg, cache_maxsize=2)
        self.assertEqual(router.distance_and_hops(0, 3), (300.0, 3))
        self.assertEqual(router.distance_and_hops(10, 20), (float('inf'), 0))
        self.assertEqual(len(router._cache), 2)

        self.assertEqual(router.distance_and_hops(0, 2), (200.0, 2))
        self.assertEqual(len(router._cache), 2)

        getMatchedRoutes({'r': LineString([(0.0, 0.0), (200.0, 0.0)])}, dg, increment=150.0, scope=30.0)
        self.assertNotIn('path_cache', dg.graph)

    def test_terminal_edges_allowed_only_at_endpoints(self):
        dg = nx.MultiDiGraph()
        coords = [(0.0, 0.0), (50.0, 0.0), (250.0, 0.0), (300.0, 0.0)]
        for idx, (x, y) in enumerate(coords):
            dg.add_node(idx, x=x, y=y)
        dg.add_node(4, x=140.0, y=0.0)
        dg.add_node(5, x=160.0, y=0.0)
        for u, v, is_term in [
            (0, 1, True),
            (1, 2, False),
            (2, 3, True),
            (4, 5, True),
        ]:
            geom = LineString([
                (dg.nodes[u]['x'], dg.nodes[u]['y']),
                (dg.nodes[v]['x'], dg.nodes[v]['y']),
            ])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=is_term)

        router = GraphRouter(dg)
        ls = LineString([(0.0, 0.0), (300.0, 0.0)])
        samples = _sample_polyline(ls, increment=70.0, scope=30.0, rng=np.random.default_rng(0))
        adj, s, t = _build_trellis(router, samples, scope=30.0)

        start_segments = {c.segment for c in adj[s]}
        self.assertIn((0, 1, 0), start_segments)

        end_segments = {c.segment for c, nxt in adj.items() if t in nxt}
        self.assertIn((2, 3, 0), end_segments)

        all_segments = {c.segment for c in adj if c.segment is not None}
        self.assertNotIn((4, 5, 0), all_segments)

    def test_prune_short_bounces(self):
        dg = _line_graph([(0.0, 0.0), (100.0, 0.0), (150.0, 0.0), (250.0, 0.0)], bidirectional=True)
        router = GraphRouter(dg)
        seq = [(0, 1, 0), (1, 2, 0), (2, 1, 0), (1, 2, 0), (2, 3, 0)]
        self.assertEqual(
            _prune_short_bounces(seq, router, max_bounce_length=100.0),
            [(0, 1, 0), (1, 2, 0), (2, 3, 0)],
        )
        # Longer bounce above threshold is preserved
        self.assertEqual(
            _prune_short_bounces(seq, router, max_bounce_length=40.0),
            seq,
        )

    def test_viterbi_does_not_reexpand_settled_candidates(self):
        dg = nx.MultiDiGraph()
        for idx, (x, y) in enumerate([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (0.0, 50.0), (100.0, 50.0)]):
            dg.add_node(idx, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (3, 4), (4, 1)]:
            geom = LineString([
                (dg.nodes[u]['x'], dg.nodes[u]['y']),
                (dg.nodes[v]['x'], dg.nodes[v]['y']),
            ])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)

        class CountingRouter(GraphRouter):
            def __init__(self, graph):
                super().__init__(graph)
                self.calls = []

            def transition_cost(self, prev_cand, next_cand):
                self.calls.append((prev_cand.segment, next_cand.segment))
                return super().transition_cost(prev_cand, next_cand)

        router = CountingRouter(dg)
        s = Candidate(start=True)
        t = Candidate(end=True)
        c0_good = Candidate(segment=(0, 1, 0), measurement=Point(10.0, 0.0), offset=10.0, distance=0.0, remaining=90.0)
        c0_bad = Candidate(segment=(3, 4, 0), measurement=Point(10.0, 10.0), offset=10.0, distance=40.0, remaining=90.0)
        c1 = Candidate(segment=(0, 1, 0), measurement=Point(90.0, 0.0), offset=90.0, distance=0.0, remaining=10.0)
        c2 = Candidate(segment=(1, 2, 0), measurement=Point(190.0, 0.0), offset=90.0, distance=0.0, remaining=10.0)

        adj = {
            s: [c0_good, c0_bad],
            c0_good: [c1],
            c0_bad: [c1],
            c1: [c2],
            c2: [t],
            t: [],
        }
        path = _viterbi_search(adj, s, t, router, 50.0)
        self.assertEqual(path, [(0, 1, 0), (1, 2, 0)])
        self.assertEqual(router.calls.count(((0, 1, 0), (1, 2, 0))), 1)

    def test_sample_polyline_emits_fallback_in_dense_corner_loop(self):
        # 200 m approach, 60x70 m tight loop (260 m total, every leg < 2 * scope), 270 m exit
        ls = LineString([
            (0.0, 0.0),
            (200.0, 0.0),
            (200.0, 60.0),
            (270.0, 60.0),
            (270.0, 0.0),
            (200.0, 0.0),
            (470.0, 0.0),
        ])
        increment = 50.0
        scope = 35.0
        samples = _sample_polyline(ls, increment=increment, scope=scope, rng=np.random.default_rng(0))
        dists = [d for _, _, d in samples]
        self.assertTrue(
            any(200.0 < d < 460.0 for d in dists),
            f'Expected at least one sample inside the tight loop (200..460 m), got {dists}',
        )
        max_gap = max(b - a for a, b in zip(dists[:-1], dists[1:]))
        self.assertLessEqual(max_gap, 3.0 * increment, f'Sample gap too large: {dists}')

    def test_get_matched_routes_follows_tight_off_street_loop_detour(self):
        dg = nx.MultiDiGraph()
        coords = {
            0: (0.0, 0.0),
            1: (200.0, 0.0),
            2: (400.0, 0.0),
            3: (200.0, 60.0),
            4: (270.0, 60.0),
            5: (270.0, 0.0),
        }
        for nid, (x, y) in coords.items():
            dg.add_node(nid, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (1, 3), (3, 4), (4, 5), (5, 1)]:
            geom = LineString([coords[u], coords[v]])
            rev = LineString([coords[v], coords[u]])
            dg.add_edge(u, v, key=0, geom=geom, length=geom.length, terminal=False)
            dg.add_edge(v, u, key=0, geom=rev, length=rev.length, terminal=False)

        loop_edges = [(1, 3, 0), (3, 4, 0), (4, 5, 0), (5, 1, 0)]
        for shift in (0.0, 10.0, 20.0, 30.0, 40.0):
            route = LineString([
                (shift, 0.0),
                (200.0, 0.0),
                (200.0, 60.0),
                (270.0, 60.0),
                (270.0, 0.0),
                (200.0, 0.0),
                (400.0, 0.0),
            ])
            path = getMatchedRoutes({'r': route}, dg, increment=50.0, scope=35.0)['r']
            self.assertEqual(
                path,
                [(0, 1, 0), *loop_edges, (1, 2, 0)],
                f'Shift {shift}m skipped or mis-matched tight loop: {path}',
            )

    def test_transition_cost_uses_sample_distance_and_falls_back_to_euclidean(self):
        dg = nx.MultiDiGraph()
        coords = {
            0: (0.0, 0.0),
            1: (200.0, 0.0),
            2: (400.0, 0.0),
            3: (200.0, 60.0),
            4: (270.0, 60.0),
            5: (270.0, 0.0),
        }
        for nid, (x, y) in coords.items():
            dg.add_node(nid, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (1, 3), (3, 4), (4, 5), (5, 1)]:
            geom = LineString([coords[u], coords[v]])
            rev = LineString([coords[v], coords[u]])
            dg.add_edge(u, v, key=0, geom=geom, length=geom.length, terminal=False)
            dg.add_edge(v, u, key=0, geom=rev, length=rev.length, terminal=False)

        router = GraphRouter(dg)
        # With sample_distance set, arc-length matches the 260 m loop detour
        c_in = Candidate(
            segment=(0, 1, 0),
            measurement=Point(195.0, 0.0),
            offset=195.0,
            remaining=5.0,
            sample_distance=195.0,
        )
        c_loop = Candidate(
            segment=(3, 4, 0),
            measurement=Point(235.0, 60.0),
            offset=35.0,
            remaining=35.0,
            sample_distance=295.0,
        )
        c_out = Candidate(
            segment=(1, 2, 0),
            measurement=Point(205.0, 0.0),
            offset=5.0,
            remaining=195.0,
            sample_distance=465.0,
        )
        cost_via_loop = router.transition_cost(c_in, c_loop) + router.transition_cost(c_loop, c_out)
        cost_skip = router.transition_cost(c_in, c_out)
        self.assertLess(cost_via_loop, cost_skip)

        # With default sample_distance=None, falls back to Euclidean chord distance
        c_in_none = Candidate(
            segment=(0, 1, 0),
            measurement=Point(195.0, 0.0),
            offset=195.0,
            remaining=5.0,
        )
        c_loop_none = Candidate(
            segment=(3, 4, 0),
            measurement=Point(235.0, 60.0),
            offset=35.0,
            remaining=35.0,
        )
        c_out_none = Candidate(
            segment=(1, 2, 0),
            measurement=Point(205.0, 0.0),
            offset=5.0,
            remaining=195.0,
        )
        self.assertIsNone(c_in_none.sample_distance)
        cost_via_loop_none = router.transition_cost(c_in_none, c_loop_none) + router.transition_cost(
            c_loop_none, c_out_none
        )
        cost_skip_none = router.transition_cost(c_in_none, c_out_none)
        self.assertLess(cost_skip_none, cost_via_loop_none)


if __name__ == '__main__':
    unittest.main()

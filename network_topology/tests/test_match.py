import unittest
import networkx as nx
import numpy as np
from shapely.geometry import LineString, Point

from network_topology import getMatchedRoutes, getNetworkTopology
from network_topology.match import (
    Candidate,
    PriorityQueue,
    SequenceCache,
    _astar_path,
    _buildIndex,
    _findCandidatePoints,
)


class MatchTestCase(unittest.TestCase):

    def test_get_matched_routes_topology(self):
        np.random.seed(0)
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

    def test_get_matched_routes_multi_hop_astar(self):
        np.random.seed(0)
        dg = nx.MultiDiGraph()
        coords = [(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0)]
        for idx, (x, y) in enumerate(coords):
            dg.add_node(idx, x=x, y=y)
        for u, v in zip(range(3), range(1, 4)):
            geom = LineString([coords[u], coords[v]])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)

        matched = getMatchedRoutes(
            {'line': LineString([[0.0, 0.0], [300.0, 0.0]])},
            dg,
            increment=250.0,
            scope=30.0,
        )
        self.assertEqual(matched['line'], [(0, 1, 0), (1, 2, 0), (2, 3, 0)])

    def test_astar_path(self):
        dg = nx.MultiDiGraph()
        dg.add_node(0, x=0.0, y=0.0)
        dg.add_node(1, x=10.0, y=0.0)
        dg.add_node(2, x=20.0, y=0.0)
        dg.add_edge(0, 1, length=10.0)
        dg.add_edge(1, 2, length=10.0)
        self.assertEqual(_astar_path(dg, 0, 2, weight='length'), [(0, 1, 0), (1, 2, 0)])

    def test_sequence_cache_update_and_reverse(self):
        cache = SequenceCache({(0, 1): (5.0, [(0, 1, 0)])})
        self.assertIn((0, 1), cache)
        self.assertIn((1, 0), cache)
        self.assertEqual(cache[(1, 0)], (5.0, [(1, 0, 0)]))

        cache.add([5.0, 7.0], [(1, 2, 0), (2, 3, 0)])
        self.assertEqual(cache[(1, 3)], (12.0, [(1, 2, 0), (2, 3, 0)]))
        self.assertEqual(cache[(3, 1)], (12.0, [(3, 2, 0), (2, 1, 0)]))

    def test_priority_queue(self):
        pq = PriorityQueue()
        self.assertTrue(pq.empty())
        pq.add_or_update('a', 5)
        pq.add_or_update('b', 10)
        pq.add_or_update('b', 1)
        self.assertEqual(pq.pop(), 'b')
        self.assertEqual(pq.pop(), 'a')
        self.assertTrue(pq.empty())

    def test_route_distance_to_uncached_multi_hop_and_unreachable(self):
        dg = nx.MultiDiGraph()
        coords = [(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (300.0, 0.0), (400.0, 0.0)]
        for idx, (x, y) in enumerate(coords):
            dg.add_node(idx, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (2, 3)]:
            geom = LineString([coords[u], coords[v]])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)
        # Disconnected edge (3, 4) vs (0, 1) -> (2, 3)
        geom34 = LineString([coords[3], coords[4]])
        dg.add_edge(3, 4, geom=geom34, length=geom34.length, terminal=False)
        dg.add_node(5, x=0.0, y=500.0)
        dg.add_node(6, x=100.0, y=500.0)
        geom56 = LineString([(0.0, 500.0), (100.0, 500.0)])
        dg.add_edge(5, 6, geom=geom56, length=geom56.length, terminal=False)

        cache = SequenceCache()
        c0 = Candidate(dg, segment=(0, 1, 0), measurement=Point(50.0, 0.0))
        c2 = Candidate(dg, segment=(2, 3, 0), measurement=Point(250.0, 0.0))
        dist, hops = c0._route_distance_to(c2, cache)
        self.assertAlmostEqual(dist, 200.0)
        self.assertEqual(hops, 2)

        c_iso = Candidate(dg, segment=(5, 6, 0), measurement=Point(50.0, 500.0))
        dist_inf, _ = c0._route_distance_to(c_iso, cache)
        self.assertEqual(dist_inf, float('inf'))

    def test_terminal_edges_allowed_only_at_endpoints(self):
        np.random.seed(0)
        dg = nx.MultiDiGraph()
        coords = [(0.0, 0.0), (50.0, 0.0), (250.0, 0.0), (300.0, 0.0)]
        for idx, (x, y) in enumerate(coords):
            dg.add_node(idx, x=x, y=y)
        # Terminal spur at start (0->1), road in middle (1->2), terminal spur at end (2->3),
        # plus an interior terminal spur at midpoint (4->5)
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

        idx = _buildIndex(dg)
        ls = LineString([(0.0, 0.0), (300.0, 0.0)])
        adj, s, t = _findCandidatePoints(dg, idx, ls, increment=70.0, scope=30.0)

        start_segments = {c.segment for c in adj[s]}
        self.assertIn((0, 1, 0), start_segments)

        end_segments = {
            c.segment for c, nxt in adj.items() if t in nxt
        }
        self.assertIn((2, 3, 0), end_segments)

        all_segments = {c.segment for c in adj if c.segment is not None}
        self.assertNotIn((4, 5, 0), all_segments)

    def test_viterbi_does_not_reexpand_settled_candidates(self):
        # Layered HMM where a high-cost branch at layer 0 connects to an
        # already-settled low-cost node at layer 1; settling must happen once.
        dg = nx.MultiDiGraph()
        for idx, (x, y) in enumerate([(0.0, 0.0), (100.0, 0.0), (200.0, 0.0), (0.0, 50.0), (100.0, 50.0)]):
            dg.add_node(idx, x=x, y=y)
        for u, v in [(0, 1), (1, 2), (3, 4), (4, 1)]:
            geom = LineString([
                (dg.nodes[u]['x'], dg.nodes[u]['y']),
                (dg.nodes[v]['x'], dg.nodes[v]['y']),
            ])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)

        s = Candidate(dg, start=True)
        t = Candidate(dg, end=True)
        c0_good = Candidate(dg, segment=(0, 1, 0), measurement=Point(10.0, 0.0))
        c0_bad = Candidate(dg, segment=(3, 4, 0), measurement=Point(10.0, 10.0))
        c1 = Candidate(dg, segment=(0, 1, 0), measurement=Point(90.0, 0.0))
        c2 = Candidate(dg, segment=(1, 2, 0), measurement=Point(190.0, 0.0))

        calls = []
        orig_tc = Candidate.transition_cost

        def counting_tc(self_c, nxt, cache):
            calls.append((self_c.segment, nxt.segment))
            return orig_tc(self_c, nxt, cache)

        adj = {
            s: [c0_good, c0_bad],
            c0_good: [c1],
            c0_bad: [c1],
            c1: [c2],
            c2: [t],
            t: [],
        }
        from network_topology import match as match_mod
        orig = Candidate.transition_cost
        Candidate.transition_cost = counting_tc
        try:
            path = match_mod._viterbi_search(adj, s, t, dg, 50.0)
        finally:
            Candidate.transition_cost = orig
        self.assertEqual(path, [(0, 1, 0), (1, 2, 0)])
        # c1 -> c2 should only be evaluated once (never re-expanded via c0_bad)
        self.assertEqual(calls.count(((0, 1, 0), (1, 2, 0))), 1)

    def test_sequence_cache_bounds_unreachable_and_no_graph_mutation(self):
        cache = SequenceCache(maxsize=2)
        cache.add([1.0, 2.0, 3.0], [(0, 1, 0), (1, 2, 0), (2, 3, 0)])
        # Only stores the queried (0, 3) entry, not O(L^2) subpaths
        self.assertEqual(len(cache), 1)
        self.assertEqual(cache.distance_and_hops((0, 3)), (6.0, 3))
        self.assertEqual(cache.distance_and_hops((3, 0)), (6.0, 3))

        cache.add_unreachable(10, 20)
        self.assertEqual(cache.distance_and_hops((10, 20)), (float('inf'), 0))
        self.assertEqual(len(cache), 2)

        # Adding a third entry evicts the oldest to respect maxsize
        cache.add([5.0], [(4, 5, 0)])
        self.assertEqual(len(cache), 2)
        self.assertNotIn((0, 3), cache)

        # getMatchedRoutes must not attach path_cache onto DG.graph
        np.random.seed(0)
        dg = nx.MultiDiGraph()
        for idx, x in enumerate([0.0, 100.0, 200.0]):
            dg.add_node(idx, x=x, y=0.0)
        for u, v in [(0, 1), (1, 2)]:
            geom = LineString([(u * 100.0, 0.0), (v * 100.0, 0.0)])
            dg.add_edge(u, v, geom=geom, length=geom.length, terminal=False)
        getMatchedRoutes({'r': LineString([(0.0, 0.0), (200.0, 0.0)])}, dg, increment=150.0, scope=30.0)
        self.assertNotIn('path_cache', dg.graph)


if __name__ == '__main__':
    unittest.main()

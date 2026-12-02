import json
import os
import tempfile
import unittest
from network_topology import getNetworkTopology
from shapely.geometry import LineString, Point

class FullTestCase(unittest.TestCase):

    def test_X(self):
        ntX = getNetworkTopology(self.X, turnThreshold=90)
        self.assertEqual(len(ntX), 5, 'incorrect number of nodes')
        self.assertEqual(len(ntX.edges()), 8, 'incorrect number of edges')

    def test_T(self):
        ntT = getNetworkTopology(self.T, turnThreshold=90)
        self.assertEqual(len(ntT), 4, 'incorrect number of nodes')
        self.assertEqual(len(ntT.edges()), 6, 'incorrect number of edges')

    def test_I(self):
        ntI = getNetworkTopology(self.I, turnThreshold=90)
        self.assertEqual(len(ntI), 2, 'incorrect number of nodes')
        self.assertEqual(len(ntI.edges()), 2, 'incorrect number of edges')

    def test_P(self):
        ntP = getNetworkTopology(self.P, turnThreshold=30, thickness=10, minInnerPerimeter=1)
        self.assertEqual(len(ntP), 5, 'incorrect number of nodes')
        self.assertEqual(len(ntP.edges()), 10, 'incorrect number of edges')

    def test_generator_input(self):
        ntX = getNetworkTopology((ls for ls in self.X), turnThreshold=90)
        self.assertEqual(len(ntX), 5, 'incorrect number of nodes')
        self.assertEqual(len(ntX.edges()), 8, 'incorrect number of edges')

    def test_debug_folder_geojson(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            getNetworkTopology(self.X, turnThreshold=90, debugFolder=tmpdir)
            for filename in ('bigshape.geojson', 'triangles.geojson', 'polygons.geojson'):
                path = os.path.join(tmpdir, filename)
                self.assertTrue(os.path.isfile(path))
                with open(path) as fp:
                    data = json.load(fp)
                self.assertIn('type', data)

    def test_split_at_terminals(self):
        terminals = [Point(0, 0), Point(100, 100)]
        ntI = getNetworkTopology(self.I, turnThreshold=90, splitAtTeriminals=terminals)
        terminal_nodes = [n for n, d in ntI.nodes(data=True) if d.get('terminal')]
        self.assertGreaterEqual(len(terminal_nodes), 1)

    def test_wide_parallel_corridor_perpendicular_crossing(self):
        # Two closely spaced parallel east-west lines form a wide merged ribbon
        # west of x=0, crossed perpendicularly at x=0 by a north-south line.
        lines = [
            LineString([[-250, 0], [150, 0]]),
            LineString([[-250, -7], [0, -7], [0, -150]]),
            LineString([[0, -150], [0, 150]]),
        ]
        G = getNetworkTopology(lines, thickness=8.0, minInnerPerimeter=150, turnThreshold=10.0)
        junctions = [
            (d['x'], d['y'])
            for n, d in G.nodes(data=True)
            if G.degree(n) >= 6
        ]
        self.assertTrue(junctions, 'expected a crossing junction node')
        min_dist = min((x * x + y * y) ** 0.5 for x, y in junctions)
        self.assertLess(min_dist, 15.0, f'crossing node drifted away from intersection: {junctions}')

    def setUp(self):
        self.P = [LineString([[0, 0], [0, 100]]),
                  LineString([[0, 50], [25, 75], [0, 100]])]
        self.I = [LineString([[0, 0], [100, 100]]),
                  LineString([[20, 20], [70, 70]])]
        self.X = [LineString([[0, 0], [100, 100]]),
                  LineString([[100, 0], [0, 100]])]
        self.T = [LineString([[0, 0], [100, 100]]),
                  LineString([[100, 0], [60, 50], [100, 100]])]

if __name__ == '__main__':
    unittest.main()

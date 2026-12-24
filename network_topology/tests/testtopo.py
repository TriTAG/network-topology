import json
import logging
import os
import tempfile
import unittest

import networkx as nx
from shapely.geometry import LineString, Point, Polygon
from triangle import triangulate

from network_topology import getNetworkTopology
from network_topology.topo import GeoJSONDebugSink, MemoryDebugSink, PolygonMesh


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
            # Planar coordinates are preserved verbatim (not mangled by UTM heuristics)
            with open(os.path.join(tmpdir, 'bigshape.geojson')) as fp:
                big = json.load(fp)
            xs = [pt[0] for pt in big['coordinates'][0]]
            self.assertGreater(max(xs), 90.0)
            self.assertLess(min(xs), 10.0)

    def test_debug_sink_memory_and_projected_geojson(self):
        sink = MemoryDebugSink()
        getNetworkTopology(self.X, turnThreshold=90, debugSink=sink)
        self.assertEqual(set(sink.stages.keys()), {'bigshape', 'triangles', 'polygons'})
        self.assertGreater(len(sink.stages['triangles']), 0)
        self.assertGreater(len(sink.stages['polygons']), 0)

        with tempfile.TemporaryDirectory() as tmpdir:
            def projector(x, y):
                return (x + 1000.0, y + 2000.0)

            geo_sink = GeoJSONDebugSink(tmpdir, projector=projector)
            getNetworkTopology(self.X, turnThreshold=90, debugSink=geo_sink)
            with open(os.path.join(tmpdir, 'bigshape.geojson')) as fp:
                big = json.load(fp)
            xs = [pt[0] for pt in big['coordinates'][0]]
            ys = [pt[1] for pt in big['coordinates'][0]]
            self.assertGreater(min(xs), 950.0)
            self.assertGreater(min(ys), 1950.0)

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

    def test_merge_gap_joins_parallel_corridors(self):
        # Two 300 m parallel corridors 12 m apart: with thickness=8.0 their
        # 4 m buffers leave a 4 m gap, so they stay separate unless mergeGap
        # bridges the narrow sliver between them.
        lines = [
            LineString([[0, 0], [300, 0]]),
            LineString([[0, 12], [300, 12]]),
        ]
        G_sep = getNetworkTopology(lines, thickness=8.0, turnThreshold=90, mergeGap=0.0)
        long_sep = [d for _, _, d in G_sep.edges(data=True) if d['length'] > 200]
        self.assertEqual(len(long_sep), 4)  # 2 separate bidirectional corridors

        G_merged = getNetworkTopology(lines, thickness=8.0, turnThreshold=90, mergeGap=24.0)
        long_merged = [d for _, _, d in G_merged.edges(data=True) if d['length'] > 200]
        self.assertEqual(len(long_merged), 2)  # 1 merged bidirectional corridor

    def test_merge_gap_preserves_distinct_corridors(self):
        # Parallel corridors 40 m apart exceed mergeGap=24.0 and stay separate.
        lines = [
            LineString([[0, 0], [300, 0]]),
            LineString([[0, 40], [300, 40]]),
        ]
        G = getNetworkTopology(lines, thickness=8.0, turnThreshold=90, mergeGap=24.0)
        self.assertEqual(len(G.edges()), 4)

    def test_polygon_mesh_merge_and_clean_skeleton_ids(self):
        # Three triangles forming a T-junction (central triangle + 3 arms) plus a small ear
        vertices = [
            [0.0, 0.0],   # 0
            [10.0, 0.0],  # 1
            [5.0, 10.0],  # 2
            [5.0, -2.0],  # 3 (small ear off edge 0-1)
            [15.0, 10.0], # 4 (arm off edge 1-2)
            [-5.0, 10.0], # 5 (arm off edge 2-0)
        ]
        polygons = [
            [0, 1, 2],  # central (degree 3)
            [0, 3, 1],  # small ear (area 10)
            [1, 4, 2],  # arm (area 50)
            [2, 5, 0],  # arm (area 50)
        ]
        mesh = PolygonMesh(vertices, polygons)
        self.assertEqual(len(mesh.polygon_rings()), 4)

        mesh.prune_ears(thickness=4.0)  # max_ear_area = 19.2 -> prunes ear (area 10)
        self.assertEqual(len(mesh.polygon_rings()), 3)

        skeleton = mesh.build_skeleton(terminals=[Point(15.0, 10.0)])
        self.assertNotIn('index', skeleton.graph)
        for node in skeleton.nodes():
            self.assertIsInstance(node, int)
            self.assertGreaterEqual(node, 0)

    def test_mesh_stays_connected_around_hole_in_wide_area(self):
        """Interior vertices that surround a hole must not cut off the outer boundary."""
        hole = [[12, 12], [18, 12], [18, 18], [12, 18]]
        # A wide square with one narrow corridor leaving on each side.
        outer = [
            [0, 0], [30, 0], [30, 14], [60, 14], [60, 16], [30, 16],
            [30, 30], [0, 30], [0, 16], [-30, 16], [-30, 14], [0, 14],
        ]
        for rings in ([hole, outer], [outer, hole]):
            vertices, segments = [], []
            for ring in rings:
                start = len(vertices)
                vertices.extend(ring)
                segments.extend(
                    [start + i, start + (i + 1) % len(ring)] for i in range(len(ring))
                )
            triangles = triangulate(
                {'vertices': vertices, 'segments': segments, 'holes': [[15, 15]]}, 'pq0Da4i'
            )
            self.assertIn(0, triangles['vertex_markers'])

            mesh = PolygonMesh.from_triangulation(triangles, thickness=2.0)

            area = sum(
                Polygon([triangles['vertices'][v] for v in ring]).area
                for ring in mesh.polygon_rings()
            )
            self.assertAlmostEqual(area, 30 * 30 - 6 * 6 + 2 * 30 * 2)
            skeleton = mesh.build_skeleton()
            self.assertTrue(nx.is_connected(skeleton))
            self.assertEqual(len(nx.cycle_basis(skeleton)), 1, 'hole should stay one loop')

    def test_logger_does_not_attach_stream_handler(self):
        logger = logging.getLogger('network-topology')
        stream_handlers = [
            h for h in logger.handlers
            if type(h) is logging.StreamHandler
        ]
        self.assertEqual(stream_handlers, [])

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

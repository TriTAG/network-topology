import json
import logging
import os
import tempfile
import unittest

import networkx as nx
from shapely.geometry import LineString, MultiLineString, Point, Polygon, box
from shapely.ops import unary_union
from triangle import triangulate

from network_topology import getNetworkTopology
from network_topology.topo import (
    GeoJSONDebugSink,
    MemoryDebugSink,
    PolygonMesh,
    _carriagewayStrips,
    _fillNarrowGaps,
)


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

    @staticmethod
    def _longEdges(G, minLength=200):
        """Undirected edges longer than *minLength*, as geometries."""
        return [d['geom'] for u, v, d in G.edges(data=True)
                if u < v and d['length'] > minLength]

    def test_carriageway_gap_joins_opposing_directions(self):
        lines = [
            LineString([[0, 0], [2000, 0]]),
            LineString([[2000, 40], [0, 40]]),
        ]
        split = getNetworkTopology(lines, thickness=8.0, turnThreshold=90)
        self.assertEqual(len(self._longEdges(split)), 2)

        joined = getNetworkTopology(lines, thickness=8.0, turnThreshold=90,
                                    carriagewayGap=60.0)
        edges = self._longEdges(joined)
        self.assertEqual(len(edges), 1)
        midpoint = edges[0].interpolate(0.5, normalized=True)
        self.assertAlmostEqual(midpoint.y, 20.0, delta=1.0)

        too_far = getNetworkTopology(lines, thickness=8.0, turnThreshold=90,
                                     carriagewayGap=30.0)
        self.assertEqual(len(self._longEdges(too_far)), 2)

    def test_carriageway_gap_ignores_lines_heading_the_same_way(self):
        lines = [
            LineString([[0, 0], [2000, 0]]),
            LineString([[0, 40], [2000, 40]]),
        ]
        self.assertEqual(_carriagewayStrips(lines, 60.0, 8.0), [])

    def test_carriageway_gap_leaves_two_way_street_beside_highway(self):
        # Highway at y=0 and y=30, two-way frontage street at y=70.
        lines = [
            LineString([[0, 0], [2000, 0]]),
            LineString([[2000, 30], [0, 30]]),
            LineString([[0, 70], [2000, 70]]),
            LineString([[2000, 73], [0, 73]]),
        ]
        G = getNetworkTopology(lines, thickness=8.0, turnThreshold=90,
                               carriagewayGap=60.0)
        ys = sorted(e.interpolate(0.5, normalized=True).y for e in self._longEdges(G))
        self.assertEqual(len(ys), 2)
        self.assertAlmostEqual(ys[0], 15.0, delta=1.0)
        self.assertAlmostEqual(ys[1], 71.5, delta=1.0)

    def test_carriageway_gap_spans_wide_median_between_joined_stretches(self):
        def lens(width):
            return [
                LineString([[0, 0], [3000, 0]]),
                LineString([[3000, 40], [2000, 40], [1700, width], [1300, width],
                            [1000, 40], [0, 40]]),
            ]
        # Up to twice the gap stays one path; any wider splits and rejoins.
        strips = unary_union(_carriagewayStrips(lens(100), 60.0, 8.0))
        self.assertEqual(strips.geom_type, 'Polygon')
        self.assertTrue(strips.contains(Point(1500, 50)))
        strips = unary_union(_carriagewayStrips(lens(150), 60.0, 8.0))
        self.assertEqual(strips.geom_type, 'MultiPolygon')

        # The same wide median with no narrower stretch is a pair of streets.
        couplet = [
            LineString([[0, 0], [2000, 0]]),
            LineString([[2000, 100], [0, 100]]),
        ]
        self.assertEqual(_carriagewayStrips(couplet, 60.0, 8.0), [])

    def test_carriageway_gap_tapers_where_highway_splits(self):
        # The median jumps from 40 m to 200 m, too wide to join, over 100 m.
        lines = [
            LineString([[0, 0], [2000, 0]]),
            LineString([[2000, 200], [1100, 200], [1000, 40], [0, 40]]),
        ]
        strip = unary_union(_carriagewayStrips(lines, 60.0, 8.0))
        self.assertTrue(strip.contains(Point(500, 20)))
        tip = strip.bounds[2]
        # Near its end the median is open in the middle but not at the sides.
        self.assertFalse(strip.contains(Point(tip - 20, 20)))
        self.assertTrue(strip.contains(Point(tip - 20, 2)))

    def test_carriageway_gap_leaves_loops_open(self):
        roundabout = LineString(Point(0, 0).buffer(25).exterior.coords)
        terminal = LineString([[500, 0], [620, 0], [620, 50], [500, 50], [500, 0]])
        self.assertEqual(_carriagewayStrips([roundabout, terminal], 60.0, 8.0), [])

    def test_carriageway_gap_handles_empty_and_degenerate_lines(self):
        self.assertEqual(_carriagewayStrips([], 60.0, 8.0), [])
        self.assertEqual(
            _carriagewayStrips([LineString([[1, 1], [1, 1]])], 60.0, 8.0), [])

    def test_merge_gap_ignores_boundary_hair_slivers_on_wide_gap(self):
        """Distant touching arcs must not cause GEOS hair slivers to fill a wide gap."""
        mill_x, mill_y = 542217.8, 4809100.4
        s_30071 = LineString([
            (541981.4386351523, 4808700.410731195),
            (541988.9373612907, 4808713.932304619),
            (542103.2314427752, 4808842.698388345),
            (542116.8775522407, 4808860.8865725035),
            (542118.3149813529, 4808864.0052643875),
            (542123.103858916, 4808874.80811527),
            (542130.9009864852, 4808896.402705944),
            (542158.3797292529, 4809019.408222648),
            (542177.6897712755, 4809102.491772904),
            (542186.7421280838, 4809143.307906698),
            (542156.9900318627, 4809176.995586913),
            (542127.8905409308, 4809209.910043138),
            (541997.9930881766, 4809235.42143801),
            (541835.6787460075, 4809268.064203133),
            (541818.0946831815, 4809271.509110419),
            (541817.8471455657, 4809271.5577985365),
        ])
        s_301_rail = MultiLineString([
            [
                (542098.813559993, 4809500.410731195),
                (542015.0112730835, 4809400.786730585),
                (542012.6117562645, 4809396.21826582),
                (542011.8301349415, 4809391.770941927),
                (542011.5417001656, 4809386.105015432),
                (542012.626993598, 4809380.780830809),
                (542018.3654155206, 4809369.0440768935),
                (542191.1027492929, 4809170.767340753),
                (542214.2564067031, 4809143.924310134),
                (542229.3617370016, 4809122.806151196),
                (542269.8360048012, 4809076.602721793),
            ],
            [
                (542269.8360048012, 4809076.602721793),
                (542262.1001616638, 4809072.200083419),
            ],
            [
                (542269.8360048012, 4809076.602721793),
                (542368.5171712806, 4808963.972609491),
                (542493.43523566, 4808830.596299254),
                (542565.797592781, 4808766.081650927),
                (542617.8471455657, 4808704.908552636),
            ],
        ])
        rbt_17 = LineString([
            (536558.7069571285, 4813930.890893275),
            (536556.1424565975, 4813934.530093861),
            (536553.0915560109, 4813936.849694202),
            (536548.127555098, 4813938.74929443),
            (536543.7407543331, 4813938.499294291),
            (536539.1148535542, 4813936.929693911),
        ])
        rbt_18 = LineString([
            (536539.1148535542, 4813936.929693911),
            (536536.7977531767, 4813935.609893628),
            (536534.6538528416, 4813933.710293247),
            (536532.5016525311, 4813930.650892661),
            (536531.4296524253, 4813926.841691966),
            (536531.2565524956, 4813922.212591146),
            (536532.3559528013, 4813917.028390257),
        ])
        thickness = 7.9744617123077015
        merge_gap = 20.10951214408029
        mill_box = box(mill_x - 150, mill_y - 150, mill_x + 150, mill_y + 150)

        local_only = unary_union([
            g.buffer(thickness / 2.0, quad_segs=2, join_style=3)
            for g in (s_30071, s_301_rail)
        ])
        with_distant = unary_union([
            g.buffer(thickness / 2.0, quad_segs=2, join_style=3)
            for g in (s_30071, s_301_rail, rbt_17, rbt_18)
        ])
        area_local = _fillNarrowGaps(local_only, merge_gap).intersection(mill_box).area
        area_distant = _fillNarrowGaps(with_distant, merge_gap).intersection(mill_box).area
        self.assertAlmostEqual(area_local, area_distant, delta=1.0)

        G = getNetworkTopology(
            [s_30071, s_301_rail, rbt_17, rbt_18],
            thickness=thickness,
            minInnerPerimeter=149.08776244749183,
            turnThreshold=10.0,
            mergeGap=merge_gap,
        )
        merged_junctions = [
            (n, d['x'] - mill_x, d['y'] - mill_y)
            for n, d in G.nodes(data=True)
            if G.degree(n) // 2 >= 3
            and ((d['x'] - mill_x - (-61.9)) ** 2 + (d['y'] - mill_y - 94.0) ** 2) ** 0.5 < 15.0
        ]
        self.assertEqual(merged_junctions, [])

    def test_merge_gap_still_fills_submillimetre_real_gap(self):
        # 8.001 m apart with thickness=8.0 leaves a genuine 1 mm slit between buffered edges.
        lines = [
            LineString([[0, 0], [300, 0]]),
            LineString([[0, 8.001], [300, 8.001]]),
        ]
        G = getNetworkTopology(lines, thickness=8.0, turnThreshold=90, mergeGap=24.0)
        long_edges = [d for _, _, d in G.edges(data=True) if d['length'] > 200]
        self.assertEqual(len(long_edges), 2)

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

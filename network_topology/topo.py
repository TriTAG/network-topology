"""Module for creating a simplified graph from a set of linestrings."""

import json
import logging
import os
from itertools import combinations

import networkx as nx
import numpy as np
import shapely
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, mapping
from shapely.ops import unary_union
from shapely.strtree import STRtree
from triangle import triangulate

logger = logging.getLogger('network-topology')
logger.addHandler(logging.NullHandler())


def getNetworkTopology(lineStrings, thickness=14.0, splitAtTeriminals=None,
                       turnThreshold=20.0, minInnerPerimeter=200,
                       debugFolder=None, mergeGap=0.0, debugSink=None,
                       carriagewayGap=0.0):
    """Generate a bidirectional graph of the topology created by the lines.

    ``mergeGap`` (metres, 0 disables) joins corridors that run side by side
    with a narrow gap between them -- e.g. a rail line beside a road -- so they
    become a single edge instead of two parallel ones.  See
    ``_fillNarrowGaps``.

    ``carriagewayGap`` (metres, 0 disables) joins the two carriageways of a
    divided highway up to this far apart into a single edge.  Unlike
    ``mergeGap`` it relies on the direction the lines are drawn in, so nearby
    streets that carry both directions stay separate.  See
    ``_carriagewayStrips``.

    ``debugSink`` is an optional callable ``(stage, geometry)`` notified with
    planar Shapely geometries at ``'bigshape'``, ``'triangles'``, and
    ``'polygons'``.  ``debugFolder`` is a convenience shortcut that installs a
    :class:`GeoJSONDebugSink` writing planar GeoJSON files to that directory.
    """
    if debugSink is None and debugFolder is not None:
        debugSink = GeoJSONDebugSink(debugFolder)

    lineStrings = list(lineStrings)
    big_shape = _makeBufferedShape(lineStrings, thickness, minInnerPerimeter,
                                   mergeGap=mergeGap,
                                   carriagewayGap=carriagewayGap)
    if debugSink is not None:
        debugSink('bigshape', big_shape)

    triangles = _triangulate(big_shape, lineStrings, thickness)
    if debugSink is not None:
        tri_polys = [Polygon(triangles['vertices'][tri]) for tri in triangles['triangles']]
        debugSink('triangles', tri_polys)

    mesh = PolygonMesh.from_triangulation(triangles, thickness=thickness)
    if debugSink is not None:
        mesh_polys = [Polygon(triangles['vertices'][ring]) for ring in mesh.polygon_rings()]
        debugSink('polygons', mesh_polys)

    mesh.prune_ears(thickness=thickness)
    mesh.collapse_central_clusters()
    mesh.tidy_intersections()

    skel_graph = mesh.build_skeleton(terminals=splitAtTeriminals)
    return _simplifyGraph(skel_graph, turnThreshold, thickness / 100.0)


# Morphological opening radius as a fraction of mergeGap (~2 mm at mergeGap=20 m)
# used to strip sub-millimetre GEOS difference() boundary hair slivers before
# measuring gap mean width.
_SLIVER_OPEN_FRAC = 1e-4
# Mean-width floor (as a fraction of mergeGap) separating genuine ultra-thin
# corridor slits from zero-area floating-point overlay noise.
_MIN_TRUE_GAP_WIDTH_FRAC = 1e-6
# Small outward growth applied to accepted gap strips so they fuse cleanly with
# adjacent corridors during unary_union.
_FILL_FUSE_BUFFER = 0.01


def _fillNarrowGaps(shape, mergeGap):
    """Fill long, narrow slivers between corridors that run side by side.

    A morphological closing of radius ``mergeGap / 2`` finds every gap
    narrower than ``mergeGap``.  Only the gap pieces that are thin strips
    (mean width at most ``mergeGap / 4``) are filled; compact gaps such as the
    space inside terminal loops or between the arms of an intersection are
    left open so that their topology is preserved.
    """
    r = mergeGap / 2.0
    closed = shape.buffer(r, quad_segs=2, join_style=2).buffer(
        -r, quad_segs=2, join_style=2)
    gaps = closed.difference(shape)
    if gaps.is_empty:
        return shape
    maxWidth = mergeGap / 4.0
    sliver_eps = mergeGap * _SLIVER_OPEN_FRAC
    min_gap_width = mergeGap * _MIN_TRUE_GAP_WIDTH_FRAC
    fill = []
    for g in getattr(gaps, 'geoms', [gaps]):
        if g.geom_type != 'Polygon' or g.area <= 0:
            continue
        # GEOS difference() can attach zero-width snap-rounding hair slivers to
        # wide gaps, inflating exterior.length and deflating 2*area/perimeter.
        opened = g.buffer(-sliver_eps, join_style=2).buffer(
            sliver_eps, join_style=2)
        if opened.is_empty:
            if 2.0 * g.area / g.exterior.length >= min_gap_width:
                fill.append(g.buffer(_FILL_FUSE_BUFFER, join_style=2))
            continue
        for part in getattr(opened, 'geoms', [opened]):
            if part.geom_type != 'Polygon' or part.area <= 0:
                continue
            meanWidth = 2.0 * part.area / part.exterior.length
            if meanWidth <= maxWidth:
                # grow slightly so the filled strip fuses with both corridors
                fill.append(part.buffer(_FILL_FUSE_BUFFER, join_style=2))
    if not fill:
        return shape
    logger.info('Merging %d narrow corridor gaps', len(fill))
    return unary_union([shape] + fill)


# Sampling interval along each line, as a fraction of carriagewayGap.
_CARRIAGEWAY_STEP_FRAC = 0.25
# Heading sectors used to thin out samples of lines that repeat each other.
_CARRIAGEWAY_HEADING_BINS = 16
# Opposing headings must be within 20 degrees of exactly antiparallel.
_CARRIAGEWAY_MAX_COS = -np.cos(np.radians(20.0))
# Thinning can leave neighbouring samples up to two steps apart, so look this
# many steps ahead and behind for the opposite carriageway, and make each strip
# piece reach the same distance along the road so that pieces overlap.
_CARRIAGEWAY_REACH_STEPS = 1.5
# A carriageway is straight enough when the chord across the widest median
# considered, ahead and behind, is at least this fraction of the distance along
# the line.  Loop ramps and roundabouts double back on themselves and are not.
_CARRIAGEWAY_MIN_STRAIGHTNESS = 0.9
# A strip must be this many times longer than its median is wide; shorter pairs
# of opposing lines are roundabouts, terminal loops or intersection arms.
_CARRIAGEWAY_MIN_ELONGATION = 5.0
# A median may widen to this multiple of carriagewayGap between two stretches
# that are already joined (e.g. around an interchange) without splitting them.
_CARRIAGEWAY_WIDE_FACTOR = 2.0
# Where a joined stretch ends, a wedge this many times longer than the median is
# wide is cut back into it so that the path forks gradually.
_CARRIAGEWAY_TAPER_LENGTH = 2.0


def _sampleHeadings(lineStrings, step, window):
    """Sample *lineStrings* every *step*, thinning lines that repeat each other.

    Returns points, unit headings and whether the line is close to straight for
    *window* on either side of each point.
    """
    points, headings, straight = [], [], []
    for ls in lineStrings:
        for part in getattr(ls, 'geoms', [ls]):
            coords = shapely.get_coordinates(part)
            dist = np.concatenate(
                [[0.0], np.cumsum(np.hypot(*np.diff(coords, axis=0).T))])
            total = dist[-1]
            if total <= 0:
                continue

            def at(s, coords=coords, dist=dist):
                return np.column_stack([np.interp(s, dist, coords[:, 0]),
                                        np.interp(s, dist, coords[:, 1])])

            n = int(np.ceil(total / step))
            s = (np.arange(n) + 0.5) * total / n
            lo = np.maximum(s - step / 2.0, 0.0)
            hi = np.minimum(s + step / 2.0, total)
            chord = at(hi) - at(lo)
            length = np.hypot(*chord.T)
            # A chord much shorter than its arc doubles back and has no heading.
            ok = length > (hi - lo) / 2.0
            points.append(at(s)[ok])
            headings.append(chord[ok] / length[ok, None])
            lo = np.maximum(s - window, 0.0)
            hi = np.minimum(s + window, total)
            span = np.hypot(*(at(hi) - at(lo)).T)
            straight.append(
                (span >= _CARRIAGEWAY_MIN_STRAIGHTNESS * (hi - lo))[ok])
    if not points:
        return np.empty((0, 2)), np.empty((0, 2)), np.empty(0, dtype=bool)
    points = np.concatenate(points)
    headings = np.concatenate(headings)
    straight = np.concatenate(straight)
    turn = np.arctan2(headings[:, 1], headings[:, 0]) / (2.0 * np.pi) + 0.5
    key = np.column_stack([
        np.floor(points / step),
        np.floor(turn * _CARRIAGEWAY_HEADING_BINS) % _CARRIAGEWAY_HEADING_BINS,
        straight,
    ]).astype(np.int64)
    _, keep = np.unique(key, axis=0, return_index=True)
    return points[keep], headings[keep], straight[keep]


def _carriagewayStrips(lineStrings, carriagewayGap, thickness):
    """Return polygons spanning the median between opposing carriageways.

    A sampled point belongs to a carriageway when the nearest line heading the
    opposite way is more than ``thickness`` away: on an ordinary street the two
    directions lie on top of each other, so streets and railways beside a
    highway never pair with it.  Tight curves such as loop ramps are not
    carriageways either.  Each carriageway point is joined to its nearest
    opposing carriageway when that is within ``carriagewayGap``, and the joined
    area is kept where it forms a long strip.  Wider stretches, up to
    ``_CARRIAGEWAY_WIDE_FACTOR`` times the gap, are kept only where they link
    two such strips.
    """
    step = carriagewayGap * _CARRIAGEWAY_STEP_FRAC
    reach = step * _CARRIAGEWAY_REACH_STEPS
    widest = carriagewayGap * _CARRIAGEWAY_WIDE_FACTOR
    points, headings, straight = _sampleHeadings(lineStrings, step, widest)
    if not len(points):
        return []

    geoms = shapely.points(points)
    i, j = STRtree(geoms).query(geoms, predicate='dwithin',
                                distance=float(np.hypot(widest, reach)))
    opposing = np.einsum('ij,ij->i', headings[i], headings[j]) < _CARRIAGEWAY_MAX_COS
    i, j = i[opposing], j[opposing]
    delta = points[j] - points[i]
    normals = np.column_stack([-headings[:, 1], headings[:, 0]])
    along = np.abs(np.einsum('ij,ij->i', delta, headings[i]))
    across = np.einsum('ij,ij->i', delta, normals[i])
    beside = (along <= reach) & (np.abs(across) <= widest)
    i, j, across = i[beside], j[beside], across[beside]

    gap = np.full(len(points), np.inf)
    np.minimum.at(gap, i, np.abs(across))
    carriageway = (gap > thickness) & straight
    paired = (np.abs(across) <= gap[i]) & carriageway[i] & carriageway[j]
    i, across = i[paired], across[paired]
    if not len(i):
        return []

    side = headings[i] * reach
    foot = points[i] + normals[i] * across[:, None]
    pieces = shapely.polygons(np.stack(
        [points[i] - side, points[i] + side, foot + side, foot - side], axis=1))
    narrow = np.abs(across) <= carriagewayGap

    centres = points[i] + normals[i] * across[:, None] / 2.0
    middles = shapely.points(centres)

    def is_strip(poly):
        shapely.prepare(poly)
        width = np.abs(across[narrow][shapely.intersects(poly, middles[narrow])]).mean()
        return poly.area >= _CARRIAGEWAY_MIN_ELONGATION * width * width

    def parts(shapes):
        merged = unary_union(shapes)
        return [g for g in getattr(merged, 'geoms', [merged])
                if g.geom_type == 'Polygon' and not g.is_empty]

    strips = [g for g in parts(pieces[narrow]) if is_strip(g)]
    if not strips:
        return []
    tree = STRtree(strips)
    links = [g for g in parts(pieces[~narrow])
             if len(tree.query(g, predicate='intersects')) > 1]
    logger.info('Joining %d carriageway strips and %d wide medians',
                len(strips), len(links))
    joined = unary_union(strips + links)

    # A piece is at an end when the joined area stops just ahead of it.
    shapely.prepare(joined)
    beyond = shapely.points(centres + 2.0 * side)
    ends = shapely.intersects(joined, middles) & ~shapely.intersects(joined, beyond)
    half_width = normals[i][ends] * across[ends, None] / 2.0
    mouth = centres[ends] + 2.0 * side[ends]
    apex = centres[ends] - (headings[i][ends] * np.abs(across[ends, None])
                            * _CARRIAGEWAY_TAPER_LENGTH)
    wedges = shapely.polygons(
        np.stack([mouth - half_width, mouth + half_width, apex], axis=1))
    tapered = joined.difference(unary_union(wedges))
    return [g for g in getattr(tapered, 'geoms', [tapered])
            if g.geom_type == 'Polygon' and not g.is_empty]


def _makeBufferedShape(lineStrings, thickness=14.0, minInnerPerimeter=200,
                       mergeGap=0.0, carriagewayGap=0.0):
    logger.info('Creating buffered shape')
    buf = thickness / 2.0
    bufferedShapes = [ls.buffer(buf, quad_segs=2, join_style=3) for ls in lineStrings]
    if carriagewayGap and carriagewayGap > 0:
        bufferedShapes += _carriagewayStrips(lineStrings, carriagewayGap, thickness)
    big_shape = unary_union(bufferedShapes)
    if mergeGap and mergeGap > 0:
        big_shape = _fillNarrowGaps(big_shape, mergeGap)
    if big_shape.geom_type == 'MultiPolygon':
        filled_shape = MultiPolygon([
            Polygon(
                g.exterior.coords,
                [ring.coords for ring in g.interiors if ring.length > minInnerPerimeter],
            )
            for g in big_shape.geoms
        ])
    else:
        filled_shape = Polygon(
            big_shape.exterior.coords,
            [ring.coords for ring in big_shape.interiors if ring.length > minInnerPerimeter],
        )
    bs = filled_shape.simplify(thickness / 10.0)
    logger.info('Completed buffered shape')
    return bs


def _triangulate(big_shape, lineStrings, thickness=14.0):
    logger.info('Reticulating shape')
    vertices = []
    vertex_index = {}
    segments = []
    holes = []

    def intern_vertex(x, y):
        key = (x, y)
        idx = vertex_index.get(key)
        if idx is None:
            idx = len(vertices)
            vertex_index[key] = idx
            vertices.append([x, y])
        return idx

    def add_ring(coords):
        last_idx = intern_vertex(coords[0][0], coords[0][1])
        for x, y in coords[1:]:
            cur_idx = intern_vertex(x, y)
            segments.append([last_idx, cur_idx])
            last_idx = cur_idx

    geoms = big_shape.geoms if big_shape.geom_type == 'MultiPolygon' else [big_shape]
    for shape in geoms:
        add_ring(shape.exterior.coords)
        for ring in shape.interiors:
            rep = Polygon(ring).representative_point()
            holes.append([rep.x, rep.y])
            add_ring(ring.coords)

    for ls in lineStrings:
        parts = [ls] if ls.geom_type == 'LineString' else ls.geoms
        for geom in parts:
            for i in (0, -1):
                x, y = geom.coords[i]
                intern_vertex(x, y)

    tri = {'vertices': vertices, 'segments': segments}
    if holes:
        tri['holes'] = holes
    tri = triangulate(tri, 'pq0Da{}i'.format(thickness ** 2.0))
    logger.info('Reticulating complete')
    return tri


def _extract_ring(edge_graph, skip_degree_one=False):
    """Walk a boundary cycle in an undirected vertex graph into an ordered ring."""
    ring = []
    pt = next(iter(edge_graph.nodes()))
    while pt not in ring:
        ring.append(pt)
        for neighbour in edge_graph.neighbors(pt):
            if neighbour in ring:
                continue
            if skip_degree_one and len(edge_graph[neighbour]) == 1:
                continue
            pt = neighbour
            break
    return ring


def _undirected_edges(ring):
    """Return the vertex-index edges of a closed ring as a set of sorted pairs."""
    return {(a, b) if a < b else (b, a) for a, b in zip(ring, ring[1:] + ring[:1])}


def _boundary_edges(triangles):
    """Return the edges that belong to exactly one of the triangles."""
    boundary = set()
    for tri in triangles:
        boundary ^= _undirected_edges([int(v) for v in tri])
    return boundary


def _retriangulate_with_holes(vertices, boundary):
    """Triangulate a region bounded by several rings using only its boundary vertices.

    A single polygon ring cannot represent a region with holes, so such regions
    are split into triangles that keep every boundary edge.  Returns ``None``
    when the boundary is not a set of disjoint simple rings.
    """
    boundary_graph = nx.Graph(sorted(boundary))
    if any(degree != 2 for _, degree in boundary_graph.degree()):
        return None
    rings = [
        _extract_ring(boundary_graph.subgraph(component))
        for component in nx.connected_components(boundary_graph)
    ]
    ring_polys = [Polygon([vertices[v] for v in ring]) for ring in rings]
    outer = max(range(len(rings)), key=lambda i: ring_polys[i].area)

    global_ids = [v for ring in rings for v in ring]
    local_ids = {v: i for i, v in enumerate(global_ids)}
    sub_in = {
        'vertices': [list(vertices[v]) for v in global_ids],
        'segments': [[local_ids[a], local_ids[b]] for a, b in sorted(boundary)],
    }
    holes = [
        ring_poly.representative_point()
        for i, ring_poly in enumerate(ring_polys)
        if i != outer
    ]
    if holes:
        sub_in['holes'] = [[point.x, point.y] for point in holes]
    sub_out = triangulate(sub_in, 'p')
    if len(sub_out['vertices']) != len(global_ids):
        return None
    return [[global_ids[v] for v in tri] for tri in sub_out['triangles']]


class PolygonMesh:
    """Planar polygon subdivision and dual adjacency graph derived from triangulation."""

    def __init__(self, vertices, polygons):
        self._vertices = np.asarray(vertices, dtype=float)
        self._polygons = {idx: list(ring) for idx, ring in enumerate(polygons) if len(ring) >= 3}
        self._centroids = {}
        self._graph = self._build_dual_graph()

    @classmethod
    def from_triangulation(cls, res, thickness=14.0):
        logger.info('Removing internal nodes')
        max_perim = 8.0 * thickness
        interior_pts = {
            i: []
            for i, marker in enumerate(res['vertex_markers'])
            if marker == 0
        }
        for tri_idx, pts in enumerate(res['triangles']):
            for p in pts:
                if p in interior_pts:
                    interior_pts[p].append(tri_idx)

        connectivity_graph = nx.Graph()
        for tris in interior_pts.values():
            if tris:
                for tri_idx in tris[1:]:
                    connectivity_graph.add_edge(tris[0], tri_idx)

        polys = []
        for cluster in nx.connected_components(connectivity_graph):
            shape_graph = nx.Graph()
            for tri_idx in cluster:
                tri = res['triangles'][tri_idx]
                for v1, v2 in zip(tri, list(tri[1:]) + [tri[0]]):
                    if v1 not in interior_pts and v2 not in interior_pts:
                        shape_graph.add_edge(v1, v2)

            poly = _extract_ring(shape_graph, skip_degree_one=True)
            cluster_tris = [list(res['triangles'][tri_idx]) for tri_idx in cluster]
            boundary = _boundary_edges(cluster_tris)
            if _undirected_edges(poly) != boundary:
                # The cluster surrounds a hole, so one ring would drop the rest of its
                # boundary and disconnect the polygons attached there.
                polys.extend(
                    _retriangulate_with_holes(res['vertices'], boundary) or cluster_tris
                )
                continue
            if len(poly) >= 4:
                coords = [list(res['vertices'][v]) for v in poly]
                poly_geom = Polygon(coords)
                if poly_geom.is_valid and poly_geom.length > max_perim:
                    n = len(poly)
                    sub_in = {
                        'vertices': coords,
                        'segments': [[i, (i + 1) % n] for i in range(n)],
                    }
                    sub_out = triangulate(sub_in, 'p')
                    if len(sub_out['vertices']) == n:
                        for a, b, c in sub_out['triangles']:
                            tc = Polygon([coords[a], coords[b], coords[c]]).centroid
                            if poly_geom.contains(tc):
                                polys.append([poly[a], poly[b], poly[c]])
                        continue
            polys.append(poly)

        remaining_triangles = [
            list(vs)
            for i, vs in enumerate(res['triangles'])
            if i not in connectivity_graph
        ]
        return cls(res['vertices'], remaining_triangles + polys)

    def _build_dual_graph(self):
        logger.info('Build polygon graph')
        edge_owner = {}
        graph = nx.Graph()
        for poly_id, ring in self._polygons.items():
            graph.add_node(poly_id)
            for v1, v2 in zip(ring, ring[1:] + [ring[0]]):
                edge = (v1, v2) if v1 < v2 else (v2, v1)
                owners = edge_owner.setdefault(edge, [])
                for other in owners:
                    graph.add_edge(poly_id, other, v1=edge[0], v2=edge[1])
                owners.append(poly_id)
        logger.info('Polygon graph complete')
        return graph

    def polygon_rings(self):
        """Return vertex-index rings for all active polygons."""
        return list(self._polygons.values())

    def merge_cluster(self, cluster):
        """Merge a connected group of polygons into a single polygon."""
        active = [pid for pid in cluster if pid in self._polygons]
        if len(active) < 2:
            return
        combined_graph = nx.Graph()
        for pid in active:
            ring = self._polygons[pid]
            for p1, p2 in zip(ring, ring[1:] + [ring[0]]):
                if combined_graph.has_edge(p1, p2):
                    combined_graph.remove_edge(p1, p2)
                    if not combined_graph[p1]:
                        combined_graph.remove_node(p1)
                    if not combined_graph[p2]:
                        combined_graph.remove_node(p2)
                else:
                    combined_graph.add_edge(p1, p2)

        merged_ring = _extract_ring(combined_graph)
        base = active[0]
        self._polygons[base] = merged_ring
        for pid in active[1:]:
            del self._polygons[pid]
            self._centroids.pop(pid, None)
            if pid in self._graph:
                for nbr, data in list(self._graph[pid].items()):
                    if nbr != base:
                        self._graph.add_edge(base, nbr, **data)
                self._graph.remove_node(pid)

    def prune_ears(self, thickness=14.0):
        """Merge small degree-1 leaf polygons into adjacent junction polygons."""
        max_ear_area = thickness * thickness * 1.2
        changed = True
        while changed:
            changed = False
            for leaf in [n for n in list(self._graph.nodes()) if self._graph.degree(n) == 1]:
                if leaf not in self._polygons:
                    continue
                nbr = next(iter(self._graph[leaf]))
                if self._graph.degree(nbr) >= 3:
                    area = Polygon(self._vertices[self._polygons[leaf]]).area
                    if area < max_ear_area:
                        self.merge_cluster([nbr, leaf])
                        changed = True

    def collapse_central_clusters(self):
        """Merge connected groups of junction (degree > 2) polygons."""
        central = [n for n in self._graph.nodes() if self._graph.degree(n) > 2]
        clusters = [list(c) for c in nx.connected_components(self._graph.subgraph(central))]
        for cluster in clusters:
            self.merge_cluster(cluster)

    def tidy_intersections(self):
        """Merge tight triangles around 3-way intersections using circumcenters."""
        logger.info('Tidying intersections')
        to_merge = []
        for node in list(self._graph.nodes()):
            if self._graph.degree(node) == 3 and len(self._polygons[node]) == 3:
                pts = self._vertices[self._polygons[node]]
                A = np.array([
                    [p[0] * p[0] + p[1] * p[1], p[0], p[1], 1.0]
                    for p in pts
                ])
                M11 = np.linalg.det(A[:, [1, 2, 3]])
                M12 = np.linalg.det(A[:, [0, 2, 3]])
                M13 = np.linalg.det(A[:, [0, 1, 3]])
                M14 = np.linalg.det(A[:, [0, 1, 2]])
                x = 0.5 * M12 / M11
                y = -0.5 * M13 / M11
                r2 = M14 / M11 + x * x + y * y
                self._centroids[node] = (float(x), float(y))
                centroid = Point(x, y)

                for neighbour, data in self._graph[node].items():
                    nbr_ring = list(self._polygons[neighbour])
                    poly = Polygon(self._vertices[nbr_ring])
                    nbr_ring.remove(data['v1'])
                    nbr_ring.remove(data['v2'])
                    point = self._vertices[nbr_ring[0]]
                    dx = x - point[0]
                    dy = y - point[1]
                    if dx * dx + dy * dy < 4 * r2 or poly.contains(centroid):
                        to_merge.append([node, neighbour])

        for cluster in to_merge:
            self.merge_cluster(cluster)
        logger.info('Tidying complete')

    def build_skeleton(self, terminals=None):
        """Build the unsimplified Skeleton graph, optionally attaching Terminals."""
        logger.info('Building skeleton graph')
        skeleton = nx.Graph()
        next_node_id = 0
        edge_node_ids = {}

        def add_skeleton_node(x, y, **attrs):
            nonlocal next_node_id
            nid = next_node_id
            next_node_id += 1
            skeleton.add_node(nid, x=float(x), y=float(y), **attrs)
            return nid

        for t1, t2, data in self._graph.edges(data=True):
            v1 = self._vertices[data['v1']]
            v2 = self._vertices[data['v2']]
            x = (v1[0] + v2[0]) / 2.0
            y = (v1[1] + v2[1]) / 2.0
            pair = (t1, t2) if t1 < t2 else (t2, t1)
            edge_node_ids[pair] = add_skeleton_node(x, y)

        for poly_id in self._graph.nodes():
            neighbours = list(self._graph[poly_id])
            if len(neighbours) == 2:
                pairs = [
                    edge_node_ids[(poly_id, nbr) if poly_id < nbr else (nbr, poly_id)]
                    for nbr in neighbours
                ]
                for e1, e2 in combinations(pairs, 2):
                    if e1 != e2:
                        skeleton.add_edge(e1, e2, terminal=False)
            else:
                if poly_id in self._centroids:
                    x, y = self._centroids[poly_id]
                else:
                    ring = self._polygons[poly_id]
                    if len(ring) > 2:
                        c = Polygon(self._vertices[ring]).centroid
                        x, y = c.x, c.y
                    else:
                        coords = self._vertices[ring]
                        x, y = float(coords[:, 0].mean()), float(coords[:, 1].mean())
                center_id = add_skeleton_node(x, y)
                for nbr in neighbours:
                    edge_id = edge_node_ids[(poly_id, nbr) if poly_id < nbr else (nbr, poly_id)]
                    if center_id != edge_id:
                        skeleton.add_edge(center_id, edge_id, terminal=False)

        if terminals:
            self._attach_terminals(skeleton, terminals, add_skeleton_node)

        logger.info('Skeleton graph complete')
        return skeleton

    @staticmethod
    def _attach_terminals(skeleton, terminals, add_skeleton_node):
        logger.info('Inserting terminal nodes')
        node_ids = list(skeleton.nodes())
        if not node_ids:
            return
        node_points = [Point(skeleton.nodes[n]['x'], skeleton.nodes[n]['y']) for n in node_ids]
        tree = STRtree(node_points)

        pending = []
        for point in terminals:
            nearest_idx = int(tree.nearest(point))
            nearest_id = node_ids[nearest_idx]
            dx = point.x - skeleton.nodes[nearest_id]['x']
            dy = point.y - skeleton.nodes[nearest_id]['y']
            if dx * dx + dy * dy < 1e-6:
                skeleton.nodes[nearest_id]['terminal'] = True
                continue
            pending.append((point, nearest_id))

        for point, nearest_id in pending:
            pid = add_skeleton_node(point.x, point.y, terminal=True)
            skeleton.add_edge(pid, nearest_id, terminal=True)


def _normalVector(G, n1, n2):
    ux = G.nodes[n1]['x'] - G.nodes[n2]['x']
    uy = G.nodes[n1]['y'] - G.nodes[n2]['y']
    dist = max(np.sqrt(ux * ux + uy * uy), 1e-18)
    ux /= dist
    uy /= dist
    return ux, uy


def _simplifyGraph(G, turnThreshold=20.0, simplifyTolerance=0):
    logger.info('Simplifying graph')
    DG = nx.MultiDiGraph()
    threshold = np.cos(turnThreshold / 180.0 * np.pi)
    for node in G.nodes():
        if node not in DG:
            DG.add_node(node, x=G.nodes[node]['x'], y=G.nodes[node]['y'])
        else:
            DG.nodes[node]['x'] = G.nodes[node]['x']
            DG.nodes[node]['y'] = G.nodes[node]['y']
        if len(G[node]) == 2:
            normals = []
            for neighbour in G[node]:
                n = _normalVector(G, node, neighbour)
                normals.append(n)
            dp = -(normals[0][0] * normals[1][0] +
                   normals[0][1] * normals[1][1])
            DG.nodes[node]['turn'] = dp < threshold
        if 'terminal' in G.nodes[node]:
            DG.nodes[node]['terminal'] = True
        for neighbour in G[node]:
            DG.add_edge(node, neighbour, nnodes=[node, neighbour],
                        terminal=G[node][neighbour]['terminal'])
    to_remove = []
    for node in DG.nodes():
        if len(DG.edges(node)) == 2 and not DG.nodes[node]['turn'] and node not in DG.neighbors(node):
            (x, n1), (x, n2) = DG.edges(node)
            if DG[node][n1][0]['terminal'] or DG[node][n2][0]['terminal']:
                continue
            seq = DG[n1][node][0]['nnodes'] + DG[node][n2][0]['nnodes'][1:]
            DG.add_edge(n1, n2, nnodes=seq, terminal=False)
            DG.add_edge(n2, n1, nnodes=list(reversed(seq)), terminal=False)
            to_remove.append(node)
            DG.remove_edge(n1, node)
            DG.remove_edge(node, n1)
            DG.remove_edge(n2, node)
            DG.remove_edge(node, n2)
    for node in to_remove:
        DG.remove_node(node)
    for s, t, data in DG.edges(data=True):
        coords = []
        for node in data['nnodes']:
            coords.append((G.nodes[node]['x'], G.nodes[node]['y']))
        ls = LineString(coords).simplify(simplifyTolerance)
        data['geom'] = ls
        data['length'] = ls.length
    for node, data in DG.nodes(data=True):
        data['geom'] = Point(G.nodes[node]['x'], G.nodes[node]['y'])
    logger.info('Simplification complete')
    return DG


class MemoryDebugSink:
    """In-memory Debug Sink adapter capturing intermediate planar stages."""

    def __init__(self):
        self.stages = {}

    def __call__(self, stage, geometry):
        self.stages[stage] = geometry


class GeoJSONDebugSink:
    """Filesystem Debug Sink adapter writing stage geometries as GeoJSON.

    Writes planar coordinates by default; pass a ``projector`` callable
    compatible with :func:`shapely.ops.transform` (e.g. a ``pyproj.Transformer.transform``)
    to reproject into WGS84 or another CRS.
    """

    def __init__(self, folder, projector=None):
        self.folder = folder
        self.projector = projector

    def _project(self, geom):
        if self.projector is None:
            return geom
        return shapely.transform(
            geom,
            lambda coords: np.column_stack(self.projector(coords[:, 0], coords[:, 1])),
        )

    def __call__(self, stage, geometry):
        path = os.path.join(self.folder, '{}.geojson'.format(stage))
        if isinstance(geometry, list):
            features = [
                {
                    "type": "Feature",
                    "properties": {'stroke-opacity': 0.25},
                    "geometry": mapping(self._project(geom)),
                }
                for geom in geometry
                if not geom.is_empty
            ]
            data = {"type": "FeatureCollection", "features": features}
        else:
            data = mapping(self._project(geometry))
        with open(path, 'w') as fp:
            json.dump(data, fp)

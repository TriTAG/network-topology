"""Module for map-matching source linestrings back to the topological graph."""

import logging
import math
from dataclasses import dataclass
from heapq import heappop, heappush
from itertools import count

import numpy as np
from shapely.geometry import Point
from shapely.strtree import STRtree

logger = logging.getLogger('network-topology')
logger.setLevel(logging.INFO)

SIGMA_Z = 4.07
BETA = 3
INVERSE_2_SIGMA_SQUARED = 1. / (SIGMA_Z ** 2. * 2.)
INVERSE_BETA = 1. / BETA
# Small tie-breaker penalty per edge transition to avoid switching between
# opposite directed edges unnecessarily when route distances match.
_EDGE_CROSSING_BIAS = 0.001
# Random corner-avoidance rejections within one sampling window before falling
# back to the farthest-from-corner probe point in that window.
_MAX_CORNER_REJECTIONS = 20
# Number of evenly spaced probe points evaluated in the corner-avoidance fallback.
_FALLBACK_GRID_POINTS = 9
# Upper bound multiplier for each sampling window ([d + increment, d + 2 * increment]).
_SEARCH_WINDOW_END_MULT = 2.0


@dataclass(frozen=True)
class Candidate:
    """Projected candidate state on a Topology Graph edge."""

    segment: tuple | None = None
    measurement: Point | None = None
    offset: float = 0.0
    distance: float = 0.0
    remaining: float = 0.0
    sample_distance: float | None = None
    start: bool = False
    end: bool = False

    def __str__(self):
        return '{}>{}'.format(self.segment, self.offset)

    def __repr__(self):
        return self.__str__()

    def emission_cost(self):
        """Gaussian emission cost from perpendicular distance."""
        return self.distance ** 2. * INVERSE_2_SIGMA_SQUARED


@dataclass(frozen=True)
class SampleMatch:
    """Winning match provenance for a sampled observation along a polyline."""

    sample_distance: float
    point: Point
    segment: tuple
    offset: float
    distance: float
    path_index: int | None = None


@dataclass(frozen=True)
class MatchedRoute:
    """Matched Path paired with ordered per-sample match provenance."""

    path: list[tuple]
    sample_matches: list[SampleMatch]


class GraphRouter:
    """Read-only spatial index and cached A* router over a Topology Graph."""

    def __init__(self, graph, cache_maxsize=50000):
        self._cache_maxsize = cache_maxsize
        self._cache = {}
        self._node_xy = {
            node: (float(data['x']), float(data['y']))
            for node, data in graph.nodes(data=True)
        }
        self._edges = []
        self._edge_info = {}
        self._adj = {node: [] for node in graph.nodes()}
        geoms = []

        for u, v, key, data in graph.edges(data=True, keys=True):
            geom = data.get('geom')
            if 'length' in data:
                length = float(data['length'])
            elif geom is not None:
                length = float(geom.length)
            else:
                ux, uy = self._node_xy[u]
                vx, vy = self._node_xy[v]
                length = math.hypot(vx - ux, vy - uy)
            is_terminal = bool(data.get('terminal', False))
            segment = (u, v, key)
            self._edge_info[segment] = (geom, length, is_terminal)
            self._adj[u].append((v, key, length))
            if geom is not None:
                self._edges.append((segment, geom, length, is_terminal))
                geoms.append(geom)

        self._tree = STRtree(geoms) if geoms else None
        self._symmetric = all(
            (v, u, key) in self._edge_info
            and math.isclose(
                self._edge_info[(v, u, key)][1],
                length,
                rel_tol=1e-6,
                abs_tol=1e-6,
            )
            for (u, v, key), (_, length, _) in self._edge_info.items()
        )

    @property
    def is_symmetric(self):
        return self._symmetric

    def edges_within(self, point, radius, include_terminals=True):
        """Yield (segment, geom, length, distance) for edges strictly within radius."""
        if self._tree is None:
            return
        for edge_idx in self._tree.query(point, predicate='dwithin', distance=radius):
            segment, geom, length, is_terminal = self._edges[edge_idx]
            if is_terminal and not include_terminals:
                continue
            dist = geom.distance(point)
            if dist < radius:
                yield segment, geom, length, dist

    def is_terminal(self, segment):
        return self._edge_info[segment][2]

    def edge_length(self, segment):
        return self._edge_info[segment][1]

    def _evict_if_needed(self):
        if self._cache_maxsize and len(self._cache) >= self._cache_maxsize:
            del self._cache[next(iter(self._cache))]

    def _lookup_cached(self, source, target):
        entry = self._cache.get((source, target))
        if entry is not None:
            return entry[0], entry[1], False
        if self._symmetric:
            rev = self._cache.get((target, source))
            if rev is not None:
                return rev[0], rev[1], True
        return None

    def _compute_and_cache(self, source, target):
        if source not in self._adj or target not in self._adj:
            total, seq = float('inf'), ()
        else:
            total, seq = self._astar(source, target)
        self._evict_if_needed()
        self._cache[(source, target)] = (total, seq)
        return total, seq

    def _astar(self, source, target):
        tx, ty = self._node_xy[target]
        node_xy = self._node_xy
        adj = self._adj

        counter = count()
        heap = [(0.0, next(counter), source, 0.0, None, None)]
        enqueued = {}
        explored = {}

        while heap:
            _, _, curnode, dist, parent, via = heappop(heap)
            if curnode == target:
                path = []
                node = curnode
                edge = via
                while parent is not None:
                    path.append((parent, node, edge))
                    node = parent
                    parent, edge = explored[node]
                path.reverse()
                return dist, tuple(path)

            if curnode in explored:
                continue
            explored[curnode] = (parent, via)

            for neighbor, key, weight in adj[curnode]:
                if neighbor in explored:
                    continue
                ncost = dist + weight
                if neighbor in enqueued:
                    qcost, h = enqueued[neighbor]
                    if qcost <= ncost:
                        continue
                else:
                    nx_, ny_ = node_xy[neighbor]
                    h = math.hypot(nx_ - tx, ny_ - ty)
                enqueued[neighbor] = (ncost, h)
                heappush(heap, (ncost + h, next(counter), neighbor, ncost, curnode, key))

        return float('inf'), ()

    def route(self, source, target):
        """Return (distance, edge_sequence) between two graph nodes."""
        if source == target:
            return 0.0, []
        cached = self._lookup_cached(source, target)
        if cached is not None:
            dist, seq, is_rev = cached
            if is_rev:
                return dist, [(v, u, key) for u, v, key in reversed(seq)]
            return dist, list(seq)
        dist, seq = self._compute_and_cache(source, target)
        return dist, list(seq)

    def distance_and_hops(self, source, target):
        """Return (distance, num_edges) between two graph nodes."""
        if source == target:
            return 0.0, 0
        cached = self._lookup_cached(source, target)
        if cached is not None:
            dist, seq, _ = cached
            return dist, len(seq)
        dist, seq = self._compute_and_cache(source, target)
        return dist, len(seq)

    def candidate_route_distance(self, prev_cand, next_cand):
        """Return (route_distance, edges_crossed) between two Candidates."""
        if prev_cand.segment == next_cand.segment and next_cand.offset >= prev_cand.offset:
            return next_cand.offset - prev_cand.offset, 0
        if prev_cand.segment is None or next_cand.segment is None:
            return 0.0, 0
        terminal_dist = prev_cand.remaining + next_cand.offset
        if prev_cand.segment[1] == next_cand.segment[0]:
            return terminal_dist, 1
        dist, num_edges = self.distance_and_hops(prev_cand.segment[1], next_cand.segment[0])
        return dist + terminal_dist, num_edges + 1

    def transition_cost(self, prev_cand, next_cand):
        """Empirical transition cost between two Candidates."""
        if prev_cand.measurement is None:
            return next_cand.offset
        if next_cand.measurement is None:
            return prev_cand.remaining
        route_distance, crossed = self.candidate_route_distance(prev_cand, next_cand)
        if prev_cand.sample_distance is not None and next_cand.sample_distance is not None:
            expected_distance = abs(next_cand.sample_distance - prev_cand.sample_distance)
        else:
            expected_distance = prev_cand.measurement.distance(next_cand.measurement)
        delta = abs(route_distance - expected_distance)
        # Apply a small bias against changing edges, to avoid switching between
        # opposite edges unnecessarily.
        delta += _EDGE_CROSSING_BIAS * crossed
        return delta * INVERSE_BETA


def match_routes_detailed(lineStrings, DG, increment=100., scope=30., seed=0):
    """Match each linestring and return its Matched Path and sample provenance."""
    router = GraphRouter(DG)
    rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    results = {}
    for i, ls in lineStrings.items():
        logger.info('Matching shape {}'.format(i))
        samples = _sample_polyline(ls, increment=increment, scope=scope, rng=rng)
        adjacency_list, s, t = _build_trellis(router, samples, scope=scope)
        results[i] = _viterbi_search_detailed(adjacency_list, s, t, router, increment)
    return results


def getMatchedRoutes(lineStrings, DG, increment=100., scope=30., seed=0):
    """List the segments/edges that best match each linestring."""
    detailed = match_routes_detailed(
        lineStrings, DG, increment=increment, scope=scope, seed=seed
    )
    return {k: mr.path for k, mr in detailed.items()}


def _getDirection(line, distance, length=None):
    if length is None:
        length = line.length
    if distance == length:
        n1 = 1. - 1e-9
        n2 = 1.
    else:
        n1 = distance / length
        n2 = n1 + 1e-9
    p1 = line.interpolate(n1, normalized=True)
    p2 = line.interpolate(n2, normalized=True)
    return (p2.x - p1.x, p2.y - p1.y)


def _sample_polyline(lineString, increment, scope, rng):
    """Sample (point, direction, distance) observations along a polyline, avoiding corners."""
    totalLength = lineString.length
    simpleLine = lineString.simplify(scope / 2.)
    corner_coords = simpleLine.coords[1:-1]
    if corner_coords:
        corner_xy = np.asarray(corner_coords, dtype=float)
        corner_x = corner_xy[:, 0]
        corner_y = corner_xy[:, 1]
    else:
        corner_x = None
        corner_y = None
    scope_sq = scope * scope

    points = [(Point(lineString.coords[0]),
               _getDirection(lineString, 0, length=totalLength),
               0.0)]
    searchRange = [increment, min(increment * _SEARCH_WINDOW_END_MULT, totalLength - increment)]
    failureCount = 0
    while searchRange[1] > searchRange[0]:
        d = float(rng.uniform(*searchRange))
        p = lineString.interpolate(d)
        collision = False
        if corner_x is not None:
            dx = corner_x - p.x
            dy = corner_y - p.y
            if np.any((dx * dx + dy * dy) < scope_sq):
                failureCount += 1
                collision = True
        if failureCount >= _MAX_CORNER_REJECTIONS:
            grid = np.linspace(searchRange[0], searchRange[1], _FALLBACK_GRID_POINTS)
            best_d = float(grid[len(grid) // 2])
            if corner_x is not None:
                best_min_d2 = -1.0
                for gd in grid:
                    gp = lineString.interpolate(float(gd))
                    min_d2 = float(np.min((corner_x - gp.x) ** 2 + (corner_y - gp.y) ** 2))
                    if min_d2 > best_min_d2:
                        best_min_d2 = min_d2
                        best_d = float(gd)
            bp = lineString.interpolate(best_d)
            points.append((bp, _getDirection(lineString, best_d, length=totalLength), best_d))
            searchRange = [
                best_d + increment,
                min(best_d + _SEARCH_WINDOW_END_MULT * increment, totalLength - increment),
            ]
            failureCount = 0
        elif not collision:
            points.append((p, _getDirection(lineString, d, length=totalLength), d))
            searchRange = [
                d + increment,
                min(d + _SEARCH_WINDOW_END_MULT * increment, totalLength - increment),
            ]
    points.append((Point(lineString.coords[-1]),
                   _getDirection(lineString, totalLength, length=totalLength),
                   float(totalLength)))
    return points


def _build_trellis(router, samples, scope):
    """Build a layered Candidate Trellis from sampled observations."""
    adjacency_list = {}
    s = Candidate(start=True)
    t = Candidate(end=True)
    lastRound = [s]
    adjacency_list[t] = []

    last_idx = len(samples) - 1
    for pt_idx, (p, pdir, sample_distance) in enumerate(samples):
        is_endpoint = pt_idx == 0 or pt_idx == last_idx
        nextRound = []
        for segment, geom, length, dist in router.edges_within(
            p, scope, include_terminals=is_endpoint
        ):
            offset = geom.project(p)
            sdir = _getDirection(geom, offset, length=length)
            if pdir[0] * sdir[0] + pdir[1] * sdir[1] >= 0:
                nextRound.append(
                    Candidate(
                        segment=segment,
                        measurement=p,
                        offset=offset,
                        distance=dist,
                        remaining=length - offset,
                        sample_distance=sample_distance,
                    )
                )
        if nextRound:
            next_tuple = tuple(nextRound)
            for prev in lastRound:
                adjacency_list[prev] = next_tuple
            lastRound = nextRound
    for prev in lastRound:
        adjacency_list[prev] = [t]
    return adjacency_list, s, t


def _viterbi_search(adjacency_list, s, t, router, increment):
    return _viterbi_search_detailed(adjacency_list, s, t, router, increment).path


def _viterbi_search_detailed(adjacency_list, s, t, router, increment):
    # With credit to the "Map Matching in a Programmer's Perspective" guide
    # in Valhalla by Mapzen:
    # https://github.com/valhalla/meili/blob/master/docs/meili/algorithms.md
    cost = {u: 1e100 for u in adjacency_list}
    predecessor = {s: None}
    counter = count()

    cost[s] = s.emission_cost()
    heap = [(cost[s], next(counter), s)]
    settled = set()

    while heap:
        _, _, u = heappop(heap)
        if u in settled:
            continue
        if u == t:
            break
        settled.add(u)
        for v in adjacency_list[u]:
            if v in settled:
                continue
            new_cost = (
                cost[u]
                + router.transition_cost(u, v)
                + v.emission_cost()
            )
            if cost[v] > new_cost:
                cost[v] = new_cost
                predecessor[v] = u
                heappush(heap, (new_cost, next(counter), v))

    return _reconstruct_path_detailed(predecessor, s, t, router, increment)


def _find_short_bounce_indices(sequence, router, max_bounce_length):
    """Return indices of adjacent short out-and-back edge pairs."""
    duplicates = set()
    last_index = -10
    for i, (s1, s2) in enumerate(zip(sequence[:-1], sequence[1:])):
        if i == last_index:
            continue
        if s1[0] == s2[1] and s1[1] == s2[0] and s1[2] == s2[2]:
            if router.edge_length(s1) < max_bounce_length:
                duplicates.add(i)
                duplicates.add(i + 1)
                last_index = i + 1
    return duplicates


def _prune_short_bounces(sequence, router, max_bounce_length):
    """Remove adjacent short out-and-back edge pairs."""
    duplicates = _find_short_bounce_indices(sequence, router, max_bounce_length)
    return [seg for i, seg in enumerate(sequence) if i not in duplicates]


def _reconstruct_path_detailed(predecessor, s, t, router, increment):
    cur = predecessor[t]
    if cur is s:
        return MatchedRoute(path=[], sample_matches=[])
    sequence = [cur.segment]
    cand_rev_indices = [(cur, 0)]
    prev = predecessor[cur]
    while prev is not s:
        if not (prev.segment == cur.segment and prev.offset <= cur.offset):
            if prev.segment[1] != cur.segment[0]:
                _, cVal = router.route(prev.segment[1], cur.segment[0])
                if cVal:
                    sequence = cVal + sequence
        if len(sequence) == 0 or sequence[0] != prev.segment:
            sequence.insert(0, prev.segment)
        cand_rev_indices.append((prev, len(sequence) - 1))
        cur = prev
        prev = predecessor[cur]
    raw_len = len(sequence)
    after_terminal = []
    raw_to_after_terminal = [None] * raw_len
    for raw_idx, seg in enumerate(sequence):
        if not router.is_terminal(seg):
            raw_to_after_terminal[raw_idx] = len(after_terminal)
            after_terminal.append(seg)
    duplicates = _find_short_bounce_indices(after_terminal, router, increment * 4.)
    path = []
    after_terminal_to_final = [None] * len(after_terminal)
    for idx, seg in enumerate(after_terminal):
        if idx not in duplicates:
            after_terminal_to_final[idx] = len(path)
            path.append(seg)
    sample_matches = []
    for cand, rev_idx in reversed(cand_rev_indices):
        after_term_idx = raw_to_after_terminal[raw_len - 1 - rev_idx]
        path_index = (
            None if after_term_idx is None else after_terminal_to_final[after_term_idx]
        )
        sample_matches.append(
            SampleMatch(
                sample_distance=0.0 if cand.sample_distance is None else cand.sample_distance,
                point=cand.measurement,
                segment=cand.segment,
                offset=cand.offset,
                distance=cand.distance,
                path_index=path_index,
            )
        )
    return MatchedRoute(path=path, sample_matches=sample_matches)


def _reconstruct_path(predecessor, s, t, router, increment):
    return _reconstruct_path_detailed(predecessor, s, t, router, increment).path

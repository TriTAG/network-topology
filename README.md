# network-topology

Simplifies overlapping planar polylines into a single bidirectional NetworkX graph and map-matches the original polylines back onto graph edges.

Originally built for [jarrett](https://github.com/TriTAG/jarrett) to turn overlapping GTFS transit shapes into a clean street-level road topology, `network-topology` works with any collection of planar `shapely.geometry.LineString` geometries (typically projected into a metric CRS such as UTM).

---

## Installation

Requires **Python 3.10+**.

```bash
pip install network-topology
```

Or from a local checkout:

```bash
pip install -e .
# With test dependencies:
pip install -e ".[test]"
```

---

## Quick Start

All input geometries and distance parameters should be in **planar units** (typically metres in a local UTM projection).

```python
import network_topology as nt
from shapely.geometry import LineString, Point

# Overlapping polylines in planar coordinates (e.g., UTM metres)
linestrings = {
    "route_1": LineString([(0, 0), (500, 0), (500, 400)]),
    "route_2": LineString([(0, 3), (500, 2), (900, 2)]),
}

# Optional terminal points where the graph should preserve endpoints
terminals = [
    Point(p)
    for ls in linestrings.values()
    for p in (ls.coords[0], ls.coords[-1])
]

# 1. Build a simplified bidirectional NetworkX MultiDiGraph
graph = nt.getNetworkTopology(
    linestrings.values(),
    thickness=14.0,
    minInnerPerimeter=200,
    splitAtTeriminals=terminals,
    turnThreshold=20.0,
    mergeGap=0.0,
)

# 2. Map-match each original polyline to a sequence of directed graph edges
route_edges = nt.getMatchedRoutes(
    linestrings,
    graph,
    increment=100.0,
    scope=30.0,
)
# route_edges = {"route_1": [(u, v, key), ...], "route_2": [(u, v, key), ...]}
```

---

## API Reference

### `getNetworkTopology(...)`

```python
network_topology.getNetworkTopology(
    lineStrings,
    thickness=14.0,
    splitAtTeriminals=None,
    turnThreshold=20.0,
    minInnerPerimeter=200,
    debugFolder=None,
    mergeGap=0.0,
    debugSink=None,
    carriagewayGap=0.0,
) -> networkx.MultiDiGraph
```

Collapses an iterable of `shapely.geometry.LineString` objects into a simplified bidirectional `networkx.MultiDiGraph`.

#### Parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `lineStrings` | `Iterable[LineString]` | required | Planar polylines to merge into a single network graph. |
| `thickness` | `float` | `14.0` | Buffer width (in planar units, e.g. metres) applied to each polyline (`buffer(thickness / 2)`). Controls how close parallel lines must be to merge into a single corridor. |
| `splitAtTeriminals` | `Iterable[Point] \| None` | `None` | Optional planar points (such as route termini) attached to the nearest skeleton node and preserved as `terminal=True` nodes during simplification. *(Note the parameter spelling.)* |
| `turnThreshold` | `float` | `20.0` | Minimum deflection angle in **degrees** required to keep a degree-2 vertex during graph simplification. Gentler bends are merged into a single edge. |
| `minInnerPerimeter` | `float` | `200` | Minimum perimeter of an interior hole in the buffered union to preserve. Smaller holes (traffic islands, tight medians, small loops) are filled in. |
| `debugFolder` | `str \| None` | `None` | Optional existing directory path where intermediate planar GeoJSON snapshots (`bigshape.geojson`, `triangles.geojson`, `polygons.geojson`) are written via `GeoJSONDebugSink`. |
| `mergeGap` | `float` | `0.0` | Maximum gap width (in planar units) for morphological closing of long, narrow slivers between side-by-side corridors (e.g., a rail corridor running parallel to a street) while leaving compact gaps such as terminal loops open. `0.0` disables gap filling. |
| `debugSink` | `Callable[[str, Any], None] \| None` | `None` | Optional debug observer (such as `GeoJSONDebugSink(folder, projector=...)` or `MemoryDebugSink()`) receiving planar Shapely geometries for `'bigshape'`, `'triangles'`, and `'polygons'`. |
| `carriagewayGap` | `float` | `0.0` | Largest distance (in planar units) between the two carriageways of a divided highway that are joined into one edge. Relies on line direction: only lines heading opposite ways are joined, so nearby streets that carry both directions stay separate. The median may widen to twice this between two joined stretches. `0.0` disables it. Matched lines can end up `carriagewayGap` from the joined edge, so pass at least `scope=carriagewayGap + thickness / 2` to `getMatchedRoutes`. |

#### Return Value

A bidirectional `networkx.MultiDiGraph` where:

- **Nodes** carry:
  - `x`, `y` (`float`): planar coordinates
  - `geom` (`shapely.geometry.Point`): node point geometry
  - `turn` (`bool`, degree-2 nodes): whether the node exceeded `turnThreshold`
  - `terminal` (`bool`, optional): `True` for nodes inserted via `splitAtTeriminals`
- **Directed edges `(u, v, key)`** carry:
  - `geom` (`shapely.geometry.LineString`): simplified polyline from `u` to `v`
  - `length` (`float`): length of `geom`
  - `nnodes` (`list`): underlying skeleton node sequence
  - `terminal` (`bool`): `True` for stub edges connecting terminal points

---

### `getMatchedRoutes(...)`

```python
network_topology.getMatchedRoutes(
    lineStrings,
    DG,
    increment=100.0,
    scope=30.0,
    seed=0,
) -> dict[Any, list[tuple[Any, Any, int]]]
```

Map-matches each polyline in `lineStrings` onto the directed graph `DG` produced by `getNetworkTopology`.

#### Parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `lineStrings` | `dict[Any, LineString]` | required | Mapping from route/shape identifier to planar `LineString`. |
| `DG` | `networkx.MultiDiGraph` | required | Directed topology graph returned by `getNetworkTopology`. |
| `increment` | `float` | `100.0` | Nominal sampling distance along each input polyline (smaller values sample more densely on tight urban grids; larger values run faster on regional networks). |
| `scope` | `float` | `30.0` | Search radius around each sampled point when finding candidate edges in `DG`. |
| `seed` | `int \| np.random.Generator \| None` | `0` | Seed or local NumPy `Generator` for corner-avoiding polyline sampling. Deterministic by default (`0`) without mutating global NumPy RNG state. |

#### Return Value

A dictionary `{id: [(u, v, key), ...]}` mapping each input key to its matched sequence of directed edges in `DG` (with terminal stub edges and short backtracking bounces removed).

---

## How It Works

### 1. Topology Extraction (`network_topology/topo.py`)

1. **Buffering & Union (`_makeBufferedShape`):** Each polyline is buffered by `thickness / 2` and unioned into a single footprint polygon. If `mergeGap > 0`, `_fillNarrowGaps` applies morphological closing and fills only thin sliver gaps (mean width ≤ `mergeGap / 4`). If `carriagewayGap > 0`, `_carriagewayStrips` first adds the median between opposing carriageways to the footprint, with a wedge cut into each end so that the path forks gradually. Interior holes with perimeter ≤ `minInnerPerimeter` are filled, and the footprint is simplified.
2. **Triangulation (`_triangulate`):** Runs constrained Delaunay triangulation (`triangle`) over the polygon boundaries, preserved holes, and polyline endpoints.
3. **Polygon Mesh & Skeletonization (`PolygonMesh`):** Removes interior Steiner vertices by merging adjacent triangles into polygons, absorbs small leaf ears, collapses clusters of high-degree triangles, tidies T-intersections using circumcenter checks, and builds the medial-axis skeleton graph (attaching optional terminal points via `shapely.strtree.STRtree`).
4. **Simplification (`_simplifyGraph`):** Converts the skeleton into a bidirectional `MultiDiGraph`, merges degree-2 non-terminal chains whose bend angle is below `turnThreshold`, and simplifies each edge's `LineString` geometry.

### 2. HMM Map-Matching (`network_topology/match.py`)

1. **Spatial Indexing & Routing (`GraphRouter`):** Indexes every directed edge geometry of `DG` in a `shapely.strtree.STRtree`, detects graph symmetry once, and provides bounded cached A* shortest-path queries without mutating `DG`.
2. **Sampling & Trellis Construction (`_sample_polyline`, `_build_trellis`):** Samples points along each polyline roughly every `increment` metres using a local RNG while avoiding sharp corners (within `scope`), then collects candidate edges within `scope` whose tangent aligns with the polyline's heading (`dot >= 0`).
3. **Viterbi Search & Cleanup (`_viterbi_search`, `_reconstruct_path`, `_prune_short_bounces`):** Finds the minimum-cost sequence of candidates using a Gaussian emission cost (distance from sample to edge) and an empirical transition cost comparing Euclidean step distance against cached A* route distance. Finally, terminal stubs and short `u -> v -> u` bounces are stripped.

---

## Running Tests

```bash
pytest
```

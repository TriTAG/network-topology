# Network Topology

Extracting a simplified planar transit or road network from overlapping route polylines, and map-matching source routes back onto that network.

## Language

### Topology extraction

**Corridor**:
A shared right-of-way formed where one or more overlapping source polylines are buffered and merged into a single planar ribbon.
_Avoid_: Road, ribbon, buffer

**Carriageway**:
One direction of a divided highway, drawn as its own source polyline and separated from the opposite direction by a median.
_Avoid_: Side, lane, half

**Polygon Mesh**:
A planar subdivision of the buffered **Corridor** area into adjacent polygons whose dual adjacency represents the connectivity of the network.
_Avoid_: Triangulation, poly graph, TG

**Skeleton**:
The unsimplified centreline graph derived from a **Polygon Mesh** by connecting shared polygon edges and intersection centroids.
_Avoid_: Medial axis, raw graph

**Terminal**:
A route endpoint where a **Skeleton** is explicitly split so routes starting or ending mid-**Corridor** can attach cleanly.
_Avoid_: Spur, stop, endpoint node

**Topology Graph**:
The simplified bidirectional graph produced from a **Skeleton**, whose nodes represent junctions, sharp turns, and **Terminals**, and whose edges carry simplified planar geometry and length.
_Avoid_: Network, DG, output graph

**Debug Sink**:
An optional observer that receives intermediate planar geometry stages during **Topology Graph** construction without coupling geometry extraction to file I/O or coordinate projections.
_Avoid_: Debug folder, dumper

### Map matching

**Graph Router**:
A read-only spatial index and shortest-path query module over a **Topology Graph** that answers edge lookups and cached route distances.
_Avoid_: Path cache, index, A* helper

**Candidate**:
A projected point on a **Topology Graph** edge representing a possible match for a sampled observation along a source polyline.
_Avoid_: Projection, state, match point

**Trellis**:
The layered graph of **Candidates** across sequential samples along a source polyline, searched to find the most likely edge sequence.
_Avoid_: Adjacency list, HMM graph

**Matched Path**:
The ordered sequence of **Topology Graph** edges corresponding to a source polyline after **Trellis** search, **Terminal** stripping, and short-bounce cleanup.
_Avoid_: Route, sequence, segment list

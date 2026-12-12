# Increment 219 (public core) — the catchment outline keeps every DEM node on its side

Status: **public-core half built and reviewed, for its pull request.** Full lane (it changes
`catchment.py` and the core's outline reduction). Branch `worktree-edge-divide-core`, on master `4a1ca31b`:
red `25e754b0`, green `8dae6906`, test amendment `41608b4d` (the kill record), review prose `f95f28b1`.
268 net counted lines (`python3 tools/count_loc.py 4a1ca31b f95f28b1`). The design is the private package's
design for the catchment outline, approved there in its fourth design round; this file carries the part of it
that this repository builds and tests. `@reviewer`'s code review of this half: APPROVED WITH WORDINGS at
`f95f28b1` (the wordings were for the private design file). The number 219 is shared with the private
package, which owns the increment.

**Acceptance.** `@perf`'s acceptance run follows in the private package, after this pull request is merged
and the private package's pin on this repository moves to the merge. It remeshes a real catchment from the new
outline and compares model runs on the old and new mesh; its allowances are stated in the private design
before any run. Nothing in this repository's mesh or refine code changes.

## Why

No soil water may drain across the catchment edge. A catchment outline reduced from its fine (cell-traced)
outline keeps the area and stays within the tolerance, but it does not care which side of the line a DEM node
falls on, and the reduction starts from the outline someone already has. So some nodes inside the outline drain
to a neighbouring valley on the DEM's own routing, and a model that books every node's water to the catchment
counts that water as inflow. The fix moves the outline, as little as needed: given the **current outline**, the
new node set is its nodes less those that do not drain to the seed, and its outline is reduced so that no node
changes side and none lies within 1 mm of it. Nothing outside comes in. Without `--current` the command is
today's, bit for bit.

**Words.** A **node** is a DEM cell centre. **M** is the routing catchment: every node whose drainage (the
Priority-Flood's `flow_to`, as `accumulate` writes it) reaches the seed, i.e. `upstream`'s mask. **C** is the
set of nodes inside the current outline. **A nodes** are in C but not in M. The **fine ring** is the boundary of
a node set traced along the cells (`outline.trace`); the **reduced ring** is `reduce_ring`'s result. A
**keep-point** is a point the reduction must leave on its side. A **collapse edge** is A-E or E-D of an accepted
collapse; a **merged edge** is one the collinear pass makes from fine edges; a **kept fine edge** is untouched.

## Prior art: legacy and literature

**Legacy.** `git grep -l -i -E 'divide|watershed|catchment|outline|simplif' legacy-archive -- legacy` lists
`bindings.cpp`, `rasputin/application.py`, `rasputin/geo_tiff_reader.py`, `rasputin/mesh.py`,
`rasputin/triangulate_dem.h` and `tests/test_gml_repository.py`. Every hit is CGAL's surface-mesh edge collapse
or its `simplify(ratio=...)` callers: mesh decimation, not a catchment or its outline. Nothing is carried across.

**Literature.**
- The catchment: Priority-Flood labelling (Barnes, Lehman and Mulla 2014, Comput. Geosci. 62:117-127), the
  core's `upstream`. The fine ring separates the 8-connected set from the 4-connected outside (Kong and
  Rosenfeld 1989, as `outline.py` cites).
- The reduction: area-preserving segment collapse (Kronenfeld, Stanislawski, Buttenfield and Brockmeyer 2020,
  Cartogr. Geogr. Inf. Sci. 47:4), the core's `reduce_ring`, already in use.
- Keeping points on their side: de Berg, van Kreveld and Schirra (1998, Cartogr. Geogr. Inf. Syst.
  25(4):243-257, doi:10.1559/152304098782383007): a simplification is consistent when given points stay on
  their side. Read as a search summary of the conference version; the journal text was not read, so nothing is
  quoted. `reduce_ring` already refuses a collapse whose swept loop holds a keep-point or has one on A-E or
  E-D, which is side-preserving for points inside or out.
- **Departures**, neither dropping a guarantee: a clearance (a collapse is refused also when a keep-point lies
  within ε of A-E or E-D), and a recheck (every window node's side tested after the reduction, failures added
  as keep-points, repeated), so correctness does not rest on the keep band's width.
- **Novelty:** none claimed.

**Ideas file:** `../rasputin_scratch/ideas/ideas.md` does not exist on this machine; no entry is named.

## Design (as built)

- **`tin_engine/divide.py`** (new, NumPy only; no file, path, polygon or CRS). `node_set(current, catchment,
  seed, flow_to) -> NodeSet`: S = C ∩ M, cut to the 8-connected piece holding the seed, holes filled. The frozen
  `NodeSet` reports `pinch_nodes` (filled nodes whose `flow_to` leaves S), `moved_in` (in S, not in C),
  `moved_out` (in C, not in S) and `lost` (of C ∩ M, outside the seed's piece). `keep_band(mask, cells)`: nodes
  within `cells` of the boundary, both sides. `band_cells(tolerance_m, cell_x_m, cell_y_m)` =
  ⌈tolerance / min cell side⌉ + 1.
- **`reduce_ring(ring, tolerance, keep, clearance=0.0)`** (`area_collapse.hpp`, binding, `_core.pyi`). Clearance
  0 is today's result bit for bit; a negative or non-finite clearance is `InvalidTolerance`. Keep-points are
  bucketed on a uniform grid (side the tolerance, origin the componentwise minimum of the fine ring and the
  keep-points); a collapse queries the buckets of the box of A..E grown by the clearance, and scans every point
  when that box has more buckets than there are points. Same result as the scan: the collapse order and each
  predicate are unchanged.
- **The clearance's guarantee:** every keep-point is at least ε from every collapse edge; kept fine and merged
  edges hold only fine-ring points, so its distance to the result is at least min(ε, its distance to the fine
  ring). This needs a fine ring with no two equal consecutive vertices (the collinear pass drops both copies
  and cuts the corner); the tracer's vertices are distinct. The fine ring joins midpoints of lattice edges, at
  least cell/(2√2) from every node centre, so every DEM node ends at least ε from the reduced outline.
- **`catchment.py`.** `CatchmentRequest.current: Polygon | None = None` picks the path; `None` is today's single
  `reduce_ring` call with the seed keep-points and clearance 0. With it (`_divided`): C by `contains_xy` in the
  reduction's metric frame (`LocalFrame` when the DEM is in degrees; affine, so sides and straight edges hold);
  `node_set`; `_node_exact` reduces with the keep band and `CLEARANCE_M`, rechecks every window node's side and,
  inside `buffer(2ε)`, its exact distance, adds failures as keep-points and reruns from the fine ring until none
  fail. It ends: each pass adds a node of a finite set, and with every node kept the fine ring is an answer.
  The record gains `node_exact`, `nodes_on_wrong_side`, `nearest_node_m`, `reduce_passes`, `keep_points`,
  `pinch_nodes`, `nodes_moved_in`, `nodes_moved_out`, `nodes_lost`, never null.
- **CLI.** `rasputin catchment ... --current FILE` (one polygon, any CRS, moved to the DEM's CRS); refused with
  `--rivers`. No `--node-exact` flag.
- **Constant `CLEARANCE_M` = 1e-3 m.** Assumes cells of at least 1 m and frame coordinates below 1e5 m (ring and
  keep-points are passed relative to the ring's lower-left corner; a double's spacing there is under 1.5e-11 m).
  Largest input checked: the private package's catchment, recorded in its design; here, fixture G and the index
  fixture moved 90 km from the origin.
- **Assessment.** Geometry stays in C++; the node-set rule is NumPy on arrays the core returns; polygons live in
  `catchment.py`; the CLI reads the file. Each piece is tested without a mesh. No global state, no new
  dependency; the command stays synchronous and the core calls release the GIL.
- **Left out** (questions for Ola in the private design, each defaulting to not built): bringing in outside
  nodes that drain to the seed, and a node-exact outline without a current one (S = M would bring such nodes
  in).

## Invariants

1. **Side and clearance.** A keep-point is inside the reduced ring iff inside the fine ring; with ε > 0, on a
   fine ring with no two equal consecutive vertices, it is at least ε from every collapse edge and at least
   min(ε, its distance to the fine ring) from the result.
2. **Index equality.** With the keep grid the result equals a scan with the same ε test, vertex for vertex.
3. **Node set.** S is the seed's 8-piece of C ∩ M with holes filled; no node of C ∩ M in that piece is dropped.
4. **Only where asked for.** Without `--current`, outline and record equal today's; no `--node-exact` flag.
5. **Node-exact.** After the recheck every window node is on its side and at least ε off; the loop ends.
6. **Pinch count.** `pinch_nodes` equals the filled nodes whose `flow_to` leaves S.

## Fixtures, measured

- **Fixture G:** 80 × 120 nodes at 10 m, heights 200 − 0.2 |y − y_d(x)| + 0.01 x m, divide
  y_d(x) = 400 + 30 sin(2πx/170) m, seed every node with y ≤ 40 m and 200 ≤ x ≤ 1,000 m. M = 3,425 nodes, fine
  ring 302 vertices, keep band 3 cells: 1,530 keep-points. Today's rule gives a 14-vertex outline holding 3,419
  nodes: 22 A, 28 outside nodes draining to the seed. With it as current: S = 3,397 nodes (22 out, 0 in, none
  filled; 1 node of S drains out of S and back), reduced to 26 vertices, 0 wrong, 1 pass; from band 0, 4 passes
  (26 wrong after one). Nearest keep-point to any result 0.233 m, so the clearance changes none of G's figures.
- **Index fixture** (tolerance 1.0): ring (0, 0.5), (1, 1.5), (2, 0), (3, 0), (10, 0), (10, 10), (−10, 10),
  (−10, 0.5); far keep-point (−10.99975, −5.1) fixes the grid's origin; 500 more far keep-points (x 30-54,
  y 30-49, one per bucket, in no queried box) make the grid answer instead of the scan. The 6-vertex result
  (2, 0), (10, 0), (10, 10), (−10, 10), (−10, 0.5), (1.5714, 0.6429) has three kept fine edges, the merged edge
  (2, 0)-(10, 0) and two collapse edges at (1.5714, 0.6429). Keep-points' distance to the collapse edges: at
  least 5.6885; to the result: 0.2000 for (9.5, −0.2), 0.0005 for (10.0005, 5) and (9.9995, 5), each equal to
  its distance to the fine ring.

## Tests (invariant-critical suite: tests 1-5)

1. **Side, C++** (`tests/cpp/unit/test_area_collapse.cpp`): a 48-vertex staircase ring (a 10 × 10 node block
   with a one-cell notch on each side), tolerance 2.5 cells, keep-points every node within 3 cells, in and out:
   none changes side; without the out-points 4 notch nodes fall inside.
2. **Index and clearance, C++:** (a) staircase and fixture G at ε = 0: keep grid equals a scan frozen in the
   test (`area_collapse_scan_219.hpp`, `fixture_g_219.hpp`). (b) Index fixture: p = (9.5, −0.2) gives 6
   vertices at ε = 0 and 1e-3; p = (10.0005, 5) and (9.9995, 5) give 5 at ε = 0 and 6 at ε = 1e-3; edges by
   kind and distances as above; each case requires the grid's origin and that no query box has more buckets
   than keep-points. Also: the index fixture 90 km off, a keep-point 90 km off, a refused clearance, random
   stars.
3. **Fixture G, Python** (`tests/python/test_divide.py`): `node_set` 3,397 nodes; `_node_exact` band 3: 26
   vertices, 1 pass; band 0: 4 passes, 26 wrong after one.
4. **Off unless asked for** (`tests/python/test_cli_catchment_current.py`): the command on G inside a 10-node
   frame at 0 m (a float32 GeoTIFF the test writes with tin_engine.io.geotiff_write's encode_geotiff, on tifffile),
   lake box E 195-1,005, N −5-45, tolerance 20 m: 14
   vertices holding 3,419 nodes (22 A, 28 outside draining in), the record's nine keys exactly today's, the ring
   equal to `reduce_ring` on the command's fine ring with the seed keep-point and no clearance.
5. **`node_set` on hand-made arrays** (`flow_to` east, seed the last node of row 0): 1 × 6, C = 1-5, M = 0-5:
   S = 1-5; C = 0-5, M = 2-5: S = 2-5, `moved_out` 2; C = 0-5, M all but 2: S = 3-5, `lost` 2; 2 × 6 with
   node (1, 3) draining to a node in neither: S = 10 nodes.
6. **Pinch:** 5 × 5, centre out-node with four in-neighbours draining diagonally out: `pinch_nodes` 1.
7. **Command with `--current`** (G's 14-vertex outline): `node_exact` true, `nodes_on_wrong_side` 0,
   `nodes_moved_in` 0, `nodes_moved_out` 22, `nodes_lost` 0, `pinch_nodes` 0, `reduce_passes` 1,
   `nearest_node_m` ≥ 1e-3; 26 vertices holding 3,397 nodes; `--node-exact` refused as unknown.

## Mutation targets and kill record

Kill record in the message of commit `41608b4d`, rerun against the green code (`8dae6906`) in a scratch copy,
each mutant built and every case run on its own; `@reviewer` reran M2 and M3 at `f95f28b1`.

- **M1** keep test skips out-points (`area_collapse.hpp`): killed by test 1 (4 notch nodes inside, against 0).
- **M2** the keep grid's query box not grown by ε (test 2b, with 500 far keep-points so the grid, not the
  scan, answers; p = (10.0005, 5): bucket (21, 10), outside the ungrown box's buckets; required 6 vertices, the
  mutant 5; also killed by the edge-kinds case and both 90 km cases).
- **M3** the query box from A, B, C, D only, not E (test 2b, padded as for M2, p = (9.5, −0.2): bucket row 4,
  below the box of A..D; required 6, the mutant 5; also killed by 2a and the random stars).
- **M4** clearance ignored: killed by test 2b, p = (9.9995, 5) (6 against 5).
- **M5** S not cut to the seed's piece (`divide.py`): killed by test 5c.
- **M6** `node_set` drops nodes of C ∩ M draining out of S: killed by test 5d (8 against 10) and test 3 (3,312
  against 3,397).
- **M7** the recheck runs once (test 3, band 0: the mutant ends after 1 pass, against 4; it would also leave
  the 26 wrong-side nodes a single pass leaves).
- **M8** today's path takes the keep band (test 4: 31 vertices, against 14) or writes the new keys (test 4's
  nine keys).

## Size

268 net counted lines: `area_collapse.hpp` (keep grid, clearance), the binding and stub, `divide.py`,
`catchment.py`, `cli.py`. The design estimated about 150 for this half; over by the record fields and the CLI's
polygon reader, under the 700-line cap.

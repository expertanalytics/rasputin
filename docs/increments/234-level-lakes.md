# Increment 234 (public core, PR A) — `rasputin level-lakes`: the DEM's tiles with every lake at one level

Status: **built; code review of `d0637c1b` asked for changes, both blocking points answered, review again.** Full
lane (it changes `mosaic.py`). Branch `worktree-level-lakes-model`, on master `a0eb1adf`: red `3369cac3`, green
`d0637c1b`; after `@reviewer`'s review of `d0637c1b` (CHANGES REQUESTED), red `6b384401` and green `36aeeeb5` for its
first blocking point (refuse up front without the `codecs` extra); this file answers the second
(`tools/check_lane.py` needs an increment file). 517 net counted lines (`python3 tools/count_loc.py a0eb1adf
36aeeeb5`). The design is the private package's, approved there in its seventh design round; this file carries the
part this repository builds and tests. The number 234 is shared with the private package, which owns the increment.
A second public pull request, the mesh option that reads the levelled terrain, follows; `@perf`'s acceptance run
belongs to it, since this one changes no mesh or refine code (`mosaic.py` only moves a loop out, below).

## Why

A terrain model's lake surfaces are not flat: the survey's points over water give noise, false hills and dips. A
model that routes water or meshes the terrain then sees slopes and pits inside lakes that are not there. The command
writes the terrain with levelled lakes: every node inside a lake's outline takes one height, the lake's level, and
every other node keeps its own value. Land is untouched; nothing is resampled; each tile keeps its own lattice.

**Words.** A **node** is a DEM cell centre (`RasterMeta.node_xy`). A lake's **cells** are its valid nodes inside the
outline, holes (islands) outside. A **lattice** is a set of tiles `mosaic._aligned` groups together (same CRS,
spacing, registration and NoData, whole-cell offsets); its **rank** is the mosaic's order (most tiles first, ties to
the first tile's name). A tile's **node box** is the box from its first to its last node.

## Prior art: legacy and literature

**Legacy.** `git grep -l -i -E 'lake|flatten|water ?level|hydro' legacy-archive -- legacy` lists `bindings.cpp`,
`rasputin/avalanche.py`, `globcov_repository.py`, `gml_repository.py`, `material_specification.py`, `reader.py`,
`triangulate_dem.h` and `web_visualize.py`. The only lake logic is `extract_lakes` (`legacy/rasputin/triangulate_dem.h:846`, bound at
`legacy/bindings.cpp:371`, used by `legacy/rasputin/web_visualize.py:97`): triangles with slope under 0.01 rad are called lakes, for a web
view. It infers lakes from flatness; this command imposes flatness on lakes given as polygons. The other hits are lake
materials for drawing, the ellipsoid's flattening key and an avalanche API. Nothing is carried across.

**Literature.**
- **Hydro-flattening** (USGS Lidar Base Specification, DEM surface treatments,
  <https://www.usgs.gov/ngp-standards-and-specifications/lidar-base-specification-digital-elevation-model-surface>):
  flattened waterbodies present "a flat and level water surface", one elevation per waterbody, islands kept. Taken:
  one level per lake, holes kept at their heights, every lake the polygons give, of any size.
- **Departure, dropping a guarantee:** the level is the median of the cells over 15 m inside the outline, not a
  height at or below every bank node, so the USGS rule that "the entire water surface edge shall be at or below the
  immediately surrounding terrain" is dropped: shore land can lie under the level. Why: on a 10 m grid the shore
  nodes include the outlet river, below the lake, so "at or below every bank node" would put a lake at its river's
  height. The record counts, per lake, the shore nodes under the level instead (the shore figures, below).
- **Tiles on several lattices:** increment 15 ruled that tiles are not resampled onto one another (Q5,
  `15-dem-mosaic.md`); this command follows it, writing each tile on its own lattice.
- **Novelty:** none claimed.

**Ideas file:** `../rasputin_scratch/ideas/ideas.md` does not exist on this machine; no entry is named.

## Design (as built)

```
tile headers ─footprints─► mosaic.lattices ─► owned_nodes(meta, name, every footprint), per tile
lakes file ─read_source─► polygons in the DEM's CRS ─invalid: refused─► STRtree
per tile: the lakes meeting its node box + 20 m, clipped to it (polygon parts only)
pass 1, per tile: decode ─► lake_values(tile, owned, clipped) ─► parts by lake ─(lake's last tile)─► level_of
pass 2, per tile: decode ─► level_cells ─► raise_crests ─► encode_geotiff(nodata, tile=512, compress=True) ─► DIR/<name>
                          └─ shore_ring(..., owned) ─► merge_shores by lake ─► record
crest points ─crest_nodes, per tile holding them─► (row, col) ─► raise_crests(the finer DEM's cell)
```

- **`tin_engine/lake_levels.py`** (new; NumPy, Shapely, pyproj; imports `io.models` and `mosaic` only; no file, no
  path). The level rule: the float32 median of a lake's cells more than `INSIDE_M` inside the outline
  (`buffer(-15)`), or of all its cells when fewer than `MIN_CELLS` lie that far in; no cell, no level (rule "none";
  listed, nothing changes). Float32, so the rule on the written terrain returns the level bit for bit.
  `owned_nodes(meta, name, footprints)`: within its lattice a tile counts the nodes no other tile holds deeper
  (depth to the nearest edge of a node box, in cells; ties to the name that sorts first, the mosaic's own measure),
  and of those only the ones no tile of a higher-ranked lattice holds (closed node box). Every position is counted
  once and no node moves. `lake_values` gathers each lake's owned values on one tile; `level_of` takes the rule over
  all parts. `level_cells` sets every valid node inside an outline, owned or not, to the lake's level (a node in two
  lakes takes the lower). `shore_ring`: valid nodes outside every outline, next (eight neighbours) to a lake's cell,
  counted at owned nodes; "under" is `float64(level) − float64(height) > 0.05`; `merge_shores` sums them over tiles.
  `crest_nodes` and `raise_crests`: below. A DEM in degrees is refused.
- **`mosaic.lattices`** is `plan_mosaic`'s grouping loop moved out unchanged; `plan_mosaic` calls it.
- **`io/geotiff_write.encode_geotiff`** gains keyword arguments `nodata` (written to `GDAL_NODATA`), `tile` and
  `compress` (zlib with the floating-point predictor); with none of them, today's bytes. `can_compress()` asks
  tifffile's encoder tables; `codec_versions()` names tifffile's and imagecodecs' versions.
- **`rasputin level-lakes --dem SRC --lakes FILE [--lakes-layer L] [--crest FILE --crest-dem SRC] --out DIR`**
  (Meshing panel, MCP tool list). SRC is a GeoTIFF or a folder of tiles; DIR a new or empty folder (through
  `cli_kit.destination`, symlinks refused), which gets each tile under its own name with the same lattice, shape and
  NoData, float32, tiled 512, compressed, and `level-lakes.json`. The lakes are read in any CRS and moved to the
  DEM's; each is clipped to a tile's node box plus `CLIP_M` (`shapely.intersection`, polygon parts kept; a box that
  covers the lake leaves it as it is).
- **Crests from a finer model.** `--crest` names points; each names the DEM node whose cell holds it, raised to the
  highest valid `--crest-dem` node strictly within half a cell, never lowered: a ridge narrower than the DEM's cells
  that decides where water goes. Every tile holding the node raises it.
- **Refused** (exit 2, naming the option): without the `codecs` extra, before anything is read; `--crest` without
  `--crest-dem` or the reverse; DIR not new or empty, or a symlink; tiles in more than one CRS; a DEM in degrees,
  without an EPSG code or with non-square cells; a lake not a polygon, or invalid in the DEM's CRS (each feature
  named with GEOS's reason, before any tile is decoded); a crest point on no tile, on a cell edge, in a lake's cell,
  in a cell the finer model does not cover wholly with valid data, or a finer model in another CRS. **Reported, not
  refused:** a lake past the tiles (levelled from its cells on them), a lake meeting NoData.
- **The record** (no clock time; a rerun writes the same bytes): the command, rasputin's and the codecs' versions;
  inputs with SHA-256 (the lakes file, the crest file, each `--crest-dem` file); the CRS; the lattices in rank order;
  per tile its name, SHA-256 out and in, lakes met, cells set and crest nodes (x, y, before, the finer model's
  highest, after); lakes read and levelled; the lakes past the tiles and those meeting NoData; one row per lake:
  index, `vatnlnr` and `navn` when the file has them, level, cells, cells used, rule, spread (2-98 %), NoData nodes,
  ring nodes, under nodes and area, the deepest and its x, y.
- **Constants.** `INSIDE_M` = 15 m and `MIN_CELLS` = 5: chosen for 10 m cells, checked on 10 m cells only; on coarser
  cells a mid-sized lake may hold no node 15 m in and falls back to all cells. `CLIP_M` = 20 m: must exceed
  `INSIDE_M`, so the clip's own edge changes no node's 15 m test; scale-free otherwise. Shore threshold 0.05 m: for
  heights in metres. Tile side 512: a storage choice.
- **Assessment.** No C++; the rule is pure functions of arrays, grids and polygons, each tested without a folder or
  a mesh; the command owns the two loops, the reads and the writes. No global state. Memory: one tile and the open
  lakes' values. New dependency: imagecodecs, through the existing `codecs` extra, for the write only. The command is
  synchronous NumPy, as the other terrain commands. Private `feature_input` helpers are imported by `cli.py`
  (accepted at review; making them public is a follow-up).

## Invariants

1. A level is a float32; the rule on the written terrain returns it bit for bit.
2. Every lake cell on every tile holds its lake's one level; every other node, NoData included, is byte-equal to its
   source tile, except crest nodes.
3. The level does not depend on how the nodes are cut into tiles.
4. `encode_geotiff` with no new argument writes today's bytes.
5. A crest node holds max(its height, the finer model's highest valid node strictly within half a cell); a node no
   point names is untouched; a crest point in a lake's cell is refused.
6. Every node position in the folder's node boxes is counted from exactly one tile, of the highest-ranked lattice
   whose boxes hold it.
7. Each output tile keeps its source tile's lattice, shape, first node and NoData.

## Fixtures, measured

The grid: 40 × 40 nodes at 10 m, node (r, c) at x = 5 + 10c, y = 395 − 10r, z = 100 + 0.01x + 0.002y (float32),
EPSG:25833. **F1:** lake `box(100, 100, 300, 300)`, a 30 × 30 m hill of +20 m in its middle, a +5 m bank on the
cells within 15 m of the outline. **F2:** `box(52, 52, 78, 78)`. **F3:** F1 with the hole `box(180, 180, 220, 220)`.
**F7:** tile `a` columns 0-24 (x 5-245), tile `b` columns 20-39 (x 205-395), `b` 1.0 m lower on the overlap.
**F8:** `a`, and tile `c` half a cell off, nodes x = 200 + 10k (k 0-19). **F9:** F7 with a 1 m finer model over
x 200.5-249.5, y 40.5-69.5, a 103.0 m spike at (224.5, 55.5). **F6:** F2 alone and a 1 m finer model over
x 100.5-149.5, y 90.5-119.5, spikes 103.0 at (128.5, 101.5) and 110.0 at (130.5, 105.5), 1 m off every node x ≥ 140.

## Tests (invariant-critical suite: tests 1-4, 5, 12, 14, 15, 17)

`tests/python/test_lake_levels.py` (rule), `test_cli_level_lakes.py` (command), `test_cli_level_lakes_codecs.py`,
`test_io_geotiff_write.py`; fixtures in `tests/python/lake_fixtures.py`.

1. **Level rule** (F1): **102.41**, 400 cells, 256 used, rule "15 m in"; mean 102.7125, all cells 102.88.
2. **Fallback** (F2): 9 cells, none 15 m in, rule "all", **100.78**.
3. **Islands** (F3): 384 cells, 204 used, **102.40**; the 16 hole nodes keep their heights.
4. **Idempotence** (F1's inner nodes 100.0 and 100.1, float64): float32 **100.05000305175781**, returned bit for bit.
5. **Seams** (F7): **102.19999694824219**, 400 cells, 256 used, equal to the mosaic window's; `a`'s 300 and `b`'s
   200 lake cells hold it; the 100 overlap land nodes keep their own, differing, values; shore figures equal the
   mosaic window's (84 ring nodes). `a` alone: **102.25**, 300 cells, 208 used, listed past the tiles.
6. **Shore ring** (F1): 84 ring nodes, **42** under by over 0.05 m, deepest **1.27** m at (95, 95).
9. **One tile** (F1 and F2, a NoData node): DIR holds the tile and the record; same lattice, CRS and NoData; 399 + 9
   cells set; compression 8, predictor 3, tiles 512; a rerun and a run on the output give the same bytes.
10. **Writer:** no new argument gives today's bytes; tiled with NoData and compressed read back equal.
12. **Crest** (F6): node (125, 105), named twice, 101.45999908447266 → **103.0**; node (145, 95) keeps
    **101.63999938964844** (finer model 100.69400024414062); node (135, 105), unnamed, keeps 101.55999755859375;
    refusals as listed above.
14. **Two lattices** (F8): `a` counts x 105-245, `c` only x 250-290; one level **102.4800033569336**, 400 cells, 272
    used, one row; both tiles' lake cells hold it; `c` keeps its lattice; the mosaic serves each lattice alone and
    refuses a window across both.
15. **Crest in an overlap** (F9): `a` 102.36000061035156 and `b` 101.36000061035156 both → **103.0**; two crest rows.
17. **Clip and invalid lakes:** `a` alone, clipped: 102.25, 208 used; a lake only touching the box has no level; two
    bow-ties and a non-finite vertex refused, naming each feature, before a broken tile is decoded.
- **Codecs:** with imagecodecs made absent in a fresh interpreter, exit 2 naming `pip install 'rasputin[codecs]'`,
  no traceback, no folder, before any tile header is read.

## Mutation targets and kill record

**M1** median → mean (test 1: 102.7125). **M2** no inward buffer (102.88). **M3** fallback threshold 5 → 0 (test 2).
**M4** no float32 rounding (test 4). **M5** holes ignored (test 3: 102.41). **M10** crest cell widened to ±6 m
(test 12: 110.0). **M11** crest sets, not raises (test 12: 100.694). **M12** crests before levelling, no lake-cell
refusal (test 12). **M13** every node of every tile counted (test 5: 102.16000366210938, 500 cells, 336 used).
**M14** ties to the later name (102.0999984741211). **M15** only owned nodes written (`b`'s 60 unowned lake nodes
keep their heights). **M17** the lower-ranked lattice counted in the overlap (test 14: 102.44499969482422). **M18**
clip without margin (test 17: 102.1500015258789, 176 used). **M20** `c` written with its own lattice's level
(102.83000183105469). **M22** no node dropped where lattices overlap (102.55000305175781, 500 cells, 352 used).

Kill record: `@reviewer`'s code review of `d0637c1b` planted each target in the real code: all caught, and also
"invalid lakes not refused" and "a lake closed at its first tile". `36aeeeb5` adds only the codecs refusal, its
record keys and a message's wording.

## Size

517 net counted lines at `36aeeeb5`: `cli.py` 245 (the command, its record and refusals), `lake_levels.py` 245,
`geotiff_write.py` 23, `mosaic.py` 2, `feature_input.py` 2. Under the 700-line cap.

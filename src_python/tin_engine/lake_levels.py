"""Lakes at one level: each lake's height from the DEM nodes inside its
outline, the DEM set to it, the shore beside it, and crests raised.

Pure functions of arrays, grids and polygons in the DEM's projected CRS. A
node is a DEM node (`RasterMeta.node_xy`); a lake's *cells* are the valid
nodes inside its outline, holes (islands) excluded. A lake's *level* is the
median of its cells more than `INSIDE_M` inside the outline, or of all its
cells when fewer than `MIN_CELLS` lie that far in, rounded to float32 so the
rule returns the same level from a float32 levelled DEM. Over many tiles a
lake's cells are gathered tile by tile, each node from its one owner
(`owned_nodes`), and the level taken over all of them (`level_of`).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any, Literal, NamedTuple

import numpy as np
import numpy.typing as npt
import pyproj
import shapely
from pydantic import BaseModel
from shapely.geometry.base import BaseGeometry

from tin_engine.io.models import DemTile, RasterMeta, TileFootprint, valid_mask
from tin_engine.mosaic import ALIGN_TOLERANCE, lattices

#: Metres in from the outline: the cells a level is taken from. Chosen for
#: 10 m cells, and checked on 10 m cells only.
INSIDE_M: float = 15.0
#: Fewer cells than this `INSIDE_M` in, and the level is all the cells' median.
MIN_CELLS: int = 5

F32 = npt.NDArray[np.float32]
F64 = npt.NDArray[np.float64]
I64 = npt.NDArray[np.int64]
Mask = npt.NDArray[np.bool_]
#: A lake's node window (row and column slices) and its nodes inside the outline there.
Found = tuple[tuple[slice, slice], Mask]


class LakeLevel(BaseModel, frozen=True):
    index: int
    level_m: float | None
    cells: int
    cells_used: int
    rule: Literal["15 m in", "all", "none"]
    spread_m: float  # 2 to 98 % of the cells used
    nodata_nodes: int = 0  # nodes inside the outline that hold NoData


class ShoreFigure(BaseModel, frozen=True):
    index: int
    ring_nodes: int
    under_nodes: int
    under_m2: float
    deepest_m: float
    deepest_xy: tuple[float, float] | None


class CrestFigure(BaseModel, frozen=True):
    x: float
    y: float
    before_m: float
    fine_max_m: float
    after_m: float


class Gathered(NamedTuple):
    """One lake's values on one tile's owned nodes: every cell, the cells
    `INSIDE_M` in, and the nodes inside the outline that hold NoData."""

    every: F32
    inner: F32
    nodata_nodes: int


def _inside(meta: RasterMeta, lake: BaseGeometry) -> Found | None:
    """The nodes of `meta` inside `lake`, over the lake's box cut to the grid."""
    if lake.is_empty:
        return None
    x0, y0, x1, y1 = lake.bounds
    c0, c1 = max(math.ceil((x0 - meta.x_min) / meta.delta_x), 0), (x1 - meta.x_min) / meta.delta_x
    r0, r1 = max(math.ceil((meta.y_max - y1) / meta.delta_y), 0), (meta.y_max - y0) / meta.delta_y
    c1, r1 = min(math.floor(c1), meta.cols - 1) + 1, min(math.floor(r1), meta.rows - 1) + 1
    if c0 >= c1 or r0 >= r1:
        return None
    rr, cc = np.mgrid[r0:r1, c0:c1]
    x, y = meta.node_xy(rr.astype(np.float64), cc.astype(np.float64))
    return (slice(r0, r1), slice(c0, c1)), np.asarray(shapely.contains_xy(lake, x, y))


def outlines_mask(meta: RasterMeta, lakes: Sequence[BaseGeometry]) -> Mask:
    """The nodes of `meta` inside any of `lakes`."""
    out = np.zeros((meta.rows, meta.cols), dtype=bool)
    for found in (_inside(meta, lake) for lake in lakes):
        if found is not None:
            out[found[0]] |= found[1]
    return out


def _projected(meta: RasterMeta) -> None:
    if meta.geographic or pyproj.CRS.from_user_input(meta.crs).is_geographic:
        raise ValueError(f"the DEM is in degrees ({meta.crs}); a lake level needs metres")


def ranked(footprints: Sequence[TileFootprint]) -> tuple[tuple[TileFootprint, ...], ...]:
    """The lattices (`mosaic.lattices`) in the order the mosaic chooses
    between them: most tiles first, ties to the first tile's name."""
    return tuple(sorted(lattices(footprints), key=lambda g: (-len(g), g[0].name)))


def owned_nodes(meta: RasterMeta, name: str, footprints: Sequence[TileFootprint]) -> Mask:
    """The nodes of tile `name` (grid `meta`) it counts: within its lattice,
    those no other tile holds deeper (depth to the nearest edge of a tile's
    node box, in cells; ties to the name that sorts first), and of those,
    the ones no tile of a lattice ranked before its own holds (closed node
    box; `ranked`). Every position is counted once."""
    groups = ranked(footprints)
    rank = next(i for i, g in enumerate(groups) if any(f.name == name for f in g))
    x = meta.x_min + meta.delta_x * np.arange(meta.cols)
    y = meta.y_max - meta.delta_y * np.arange(meta.rows)

    def depth(m: RasterMeta) -> F64 | None:
        """Depth in `m`'s node box, -inf outside; None when no node is inside."""
        r, c = (m.y_max - y) / m.delta_y, (x - m.x_min) / m.delta_x
        dr, dc = np.minimum(r, m.rows - 1 - r), np.minimum(c, m.cols - 1 - c)
        dr[dr < -ALIGN_TOLERANCE], dc[dc < -ALIGN_TOLERANCE] = -np.inf, -np.inf
        if np.isinf(dr).all() or np.isinf(dc).all():
            return None
        return np.minimum.outer(dr, dc)

    mine, keep = depth(meta), np.ones((meta.rows, meta.cols), dtype=bool)
    assert mine is not None  # a grid holds its own nodes
    for i, group in enumerate(groups[: rank + 1]):
        for other in (f for f in group if f.name != name):
            theirs = depth(other.meta)
            if theirs is None:
                continue
            if i < rank:
                keep &= np.isinf(theirs)
            else:
                tie = (np.abs(mine - theirs) <= ALIGN_TOLERANCE) & (name < other.name)
                keep &= (mine > theirs + ALIGN_TOLERANCE) | tie
    return keep


def lake_values(tile: DemTile, owned: Mask, lakes: Sequence[BaseGeometry]) -> tuple[Gathered, ...]:
    """Each lake's values on `tile`'s `owned` nodes, as float32."""
    meta, out = tile.meta, []
    for lake in lakes:
        found = _inside(meta, lake)
        if found is None:
            empty = np.zeros(0, dtype=np.float32)
            out.append(Gathered(empty, empty, 0))
            continue
        (rs, cs), inside = found
        z = np.asarray(tile.array[rs, cs])
        valid, mine = valid_mask(z, meta.nodata), inside & owned[rs, cs]
        deep = np.zeros_like(inside)
        inner = _inside(meta, lake.buffer(-INSIDE_M))
        if inner is not None:
            (ri, ci), held = inner
            deep[
                ri.start - rs.start : ri.stop - rs.start, ci.start - cs.start : ci.stop - cs.start
            ] = held
        cells = mine & valid
        out.append(Gathered(
            z[cells].astype(np.float32), z[cells & deep].astype(np.float32),
            int((mine & ~valid).sum()),
        ))  # fmt: skip
    return tuple(out)


def level_of(index: int, parts: Sequence[Gathered]) -> LakeLevel:
    """Lake `index`'s level over all its `parts`: the float32 median of the
    cells `INSIDE_M` in, or of every cell when fewer than `MIN_CELLS`."""
    every = np.concatenate([np.zeros(0), *(p.every for p in parts)]).astype(np.float64)
    inner = np.concatenate([np.zeros(0), *(p.inner for p in parts)]).astype(np.float64)
    gaps = sum(p.nodata_nodes for p in parts)
    enough = inner.size >= MIN_CELLS
    used = inner if enough else every
    if used.size == 0:
        return LakeLevel(index=index, level_m=None, cells=0, cells_used=0, rule="none",
                         spread_m=0.0, nodata_nodes=gaps)  # fmt: skip
    p2, p98 = np.percentile(used, [2, 98])
    return LakeLevel(
        index=index, level_m=float(np.float32(np.median(used))), cells=every.size,
        cells_used=used.size, rule="15 m in" if enough else "all", spread_m=float(p98 - p2),
        nodata_nodes=gaps,
    )  # fmt: skip


def lake_levels(tile: DemTile, lakes: Sequence[BaseGeometry]) -> tuple[LakeLevel, ...]:
    """Each lake's level from every node of `tile`, a lake past it from its
    nodes on it. Refused: a tile in degrees."""
    _projected(tile.meta)
    owned = np.ones((tile.meta.rows, tile.meta.cols), dtype=bool)
    return tuple(level_of(k, [p]) for k, p in enumerate(lake_values(tile, owned, lakes)))


def level_cells(tile: DemTile, lakes: Sequence[BaseGeometry], levels: Sequence[LakeLevel]) -> F32:
    """`tile` as float32 with every lake's cells at its level; a cell of two
    lakes takes the lower. Lakes past the tile are levelled where inside it."""
    grid = np.array(tile.array, dtype=np.float32)
    valid = valid_mask(np.asarray(tile.array), tile.meta.nodata)
    given = [
        (lv.level_m, lake) for lake, lv in zip(lakes, levels, strict=True) if lv.level_m is not None
    ]
    for level_m, lake in sorted(given, key=lambda g: -g[0]):  # the lowest written last
        found = _inside(tile.meta, lake)
        if found is not None:
            (rs, cs), inside = found
            grid[rs, cs][inside & valid[rs, cs]] = np.float32(level_m)
    return grid


def _dilated(mask: Mask) -> Mask:
    """`mask` grown by its eight neighbours."""
    padded = np.pad(mask, 1)
    out = np.zeros_like(mask)
    rows, cols = mask.shape
    for dr in range(3):
        for dc in range(3):
            out |= padded[dr : dr + rows, dc : dc + cols]
    return out


def shore_ring(
    tile: DemTile,
    lakes: Sequence[BaseGeometry],
    levels: Sequence[LakeLevel],
    delta_m: float = 0.05,
    owned: Mask | None = None,
) -> tuple[ShoreFigure, ...]:
    """Each lake's shore ring (valid nodes outside every outline, next to one
    of its cells; with `owned`, those nodes only) and the ring nodes more
    than `delta_m` under its level."""
    meta = tile.meta
    z = np.asarray(tile.array)
    valid, outline = valid_mask(z, meta.nodata), outlines_mask(meta, lakes)
    valid_ring = valid if owned is None else valid & owned
    out = []
    for lv, lake in zip(levels, lakes, strict=True):
        f = _inside(meta, lake)
        if lv.level_m is None or f is None:
            out.append(ShoreFigure(index=lv.index, ring_nodes=0, under_nodes=0, under_m2=0.0,
                                   deepest_m=0.0, deepest_xy=None))  # fmt: skip
            continue
        (rs, cs), inside = f
        r0, c0 = max(rs.start - 1, 0), max(cs.start - 1, 0)
        w = (slice(r0, min(rs.stop + 1, meta.rows)), slice(c0, min(cs.stop + 1, meta.cols)))
        cells = np.zeros(outline[w].shape, dtype=bool)
        cells[rs.start - r0 : rs.stop - r0, cs.start - c0 : cs.stop - c0] = inside & valid[rs, cs]
        ring = _dilated(cells) & ~outline[w] & valid_ring[w]
        depth = np.float64(lv.level_m) - z[w].astype(np.float64)
        under = ring & (depth > delta_m)
        xy, deepest = None, 0.0
        if under.any():
            at = np.unravel_index(np.argmax(np.where(under, depth, -np.inf)), under.shape)
            deepest = float(depth[at])
            x, y = meta.node_xy(float(at[0] + r0), float(at[1] + c0))
            xy = (float(x), float(y))
        n = int(under.sum())
        out.append(ShoreFigure(
            index=lv.index, ring_nodes=int(ring.sum()), under_nodes=n,
            under_m2=n * meta.delta_x * meta.delta_y, deepest_m=deepest, deepest_xy=xy,
        ))  # fmt: skip
    return tuple(out)


def merge_shores(index: int, parts: Sequence[ShoreFigure]) -> ShoreFigure:
    """Lake `index`'s shore figures summed over `parts`; its deepest node the
    deepest of theirs."""
    deep = max((p for p in parts if p.deepest_xy is not None), key=lambda p: p.deepest_m,
               default=None)  # fmt: skip
    return ShoreFigure(
        index=index,
        ring_nodes=sum(p.ring_nodes for p in parts),
        under_nodes=sum(p.under_nodes for p in parts),
        under_m2=sum(p.under_m2 for p in parts),
        deepest_m=0.0 if deep is None else deep.deepest_m,
        deepest_xy=None if deep is None else deep.deepest_xy,
    )


def _named(x: float, y: float) -> str:
    return f"crest point ({x:g}, {y:g})"


def crest_nodes(meta: RasterMeta, points: Sequence[Any], lake_cells: Mask) -> I64:
    """The (row, col) of the node whose cell holds each point, once each,
    sorted. Refused, naming the point: one on a cell edge, off the grid, or
    in a lake's cell (a crest is land)."""
    found = set()
    for point in points:
        r, c = meta.index_of(point.x, point.y)
        if abs(r - round(r)) == 0.5 or abs(c - round(c)) == 0.5:
            raise ValueError(f"{_named(point.x, point.y)} lies on a cell edge: name one node")
        ri, ci = round(r), round(c)
        if not (0 <= ri < meta.rows and 0 <= ci < meta.cols):
            raise ValueError(f"{_named(point.x, point.y)} is off the grid")
        if lake_cells[ri, ci]:
            raise ValueError(f"{_named(point.x, point.y)} lies in a lake's cell: a crest is land")
        found.add((ri, ci))
    return np.asarray(sorted(found), dtype=np.int64).reshape(-1, 2)


def raise_crests(
    grid: F32, meta: RasterMeta, nodes: I64, fine: DemTile
) -> tuple[F32, tuple[CrestFigure, ...]]:
    """A copy of `grid` with each node raised to the highest valid `fine`
    node strictly within half a cell of it, never lowered. Refused, naming
    the node: a cell `fine` does not cover wholly or holds NoData in, and
    `fine` in another CRS."""
    fm = fine.meta
    if fm.crs != meta.crs:
        raise ValueError(f"the finer model is in {fm.crs}, not the DEM's CRS {meta.crs}")
    out = np.array(grid, dtype=np.float32)
    figures = []
    for r, c in np.asarray(nodes, dtype=np.int64):
        x, y = meta.node_xy(float(r), float(c))
        hx, hy = meta.delta_x / 2, meta.delta_y / 2
        j0 = math.floor((x - hx - fm.x_min) / fm.delta_x) + 1
        j1 = math.ceil((x + hx - fm.x_min) / fm.delta_x)
        i0 = math.floor((fm.y_max - y - hy) / fm.delta_y) + 1
        i1 = math.ceil((fm.y_max - y + hy) / fm.delta_y)
        if j0 < 0 or i0 < 0 or j1 > fm.cols or i1 > fm.rows or j0 >= j1 or i0 >= i1:
            raise ValueError(f"the finer model does not cover the cell of {_named(x, y)}")
        values = np.asarray(fine.array[i0:i1, j0:j1])
        if not valid_mask(values, fm.nodata).all():
            raise ValueError(f"the finer model holds NoData in the cell of {_named(x, y)}")
        top = np.float32(values.max())
        before = out[r, c]
        out[r, c] = max(before, top)
        figures.append(CrestFigure(x=x, y=y, before_m=float(before), fine_max_m=float(top),
                                   after_m=float(out[r, c])))  # fmt: skip
    return out, tuple(figures)

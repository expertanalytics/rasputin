"""The catchment of a seed, from the DEM, as a reduced outline.

The seed is a point (its nearest DEM node), a lake, or a gauge on a mapped
river reach. :func:`delineate` moves the seed point and the lake into the
DEM's CRS, plans and assembles a window of tiles round them
(`tin_engine.mosaic`), floods it (`_core.upstream`), grows the window until
the catchment lies clearly inside it or is cut by the data's edge or NoData,
and traces the outline of the in-nodes, holes filled and other pieces
dropped. The fine outline is then reduced to the request's tolerance by
`_core.reduce_ring`, keeping its area. Given a current outline, the
outline is instead that of the nodes inside it that drain to the seed
(`divide.node_set`), reduced so that no DEM node of the window changes side
or lies within `CLEARANCE_M` of it (:func:`_node_exact`).

With a river reach, the pour point is the gauge's placed node on the burnt
reach (`burn.py`). Stage A floods from it in each window, burnt afresh, and
decides every refusal. Stage B grows on until the catchment of `D` is clear
of the window's edge too, `D` being the first chain node at least `U` metres
(the reach's uncertainty) downstream of the placed node along the chain. The
sensitivity (`sensitivity.py`) is then read from one `_core.accumulate` of
the final window, which holds the whole catchment of every chain node it
reads. When
stage B is refused, stage A's window is read instead, and the sensitivity
reports how far downstream it could read.

No paths: the DEM comes through a `DemRepository`, and the lakes arrive as
shapely geometries the CLI read. Blocking (the flood releases the GIL); an
async caller runs :func:`delineate` in `asyncio.to_thread`.
"""

from __future__ import annotations

import math
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, replace
from typing import Any, Literal, Self

import numpy as np
import numpy.typing as npt
import shapely
from pydantic import BaseModel, ConfigDict, model_validator
from shapely.geometry import LineString, Point, Polygon
from shapely.geometry.base import BaseGeometry

from tin_engine.burn import BurnRefusal, GaugePath, burn_reach
from tin_engine.catchment_core import (
    ReduceStatus,
    UpstreamOutcome,
    accumulate,
    reduce_ring,
    upstream,
)
from tin_engine.crs import crs_label, parse_crs, reprojector, same_crs, single_crs
from tin_engine.divide import band_cells, keep_band, node_set
from tin_engine.gauge import Reach
from tin_engine.geodesy import LocalFrame, area_m2, mean_cell_area
from tin_engine.io.models import Bounds, DemTile, RasterMeta, TileFootprint
from tin_engine.io.repository import DemRepository
from tin_engine.mosaic import (
    MixedGridError,
    MosaicError,
    MosaicPlan,
    assemble,
    plan_mosaic,
)
from tin_engine.outline import trace
from tin_engine.resources import Resources
from tin_engine.sensitivity import Sensitivity, assess

#: Metres round the seed's bounds, and round the catchment's when the window
#: grows; doubled at each growth step.
WINDOW_MARGIN_M = 2000
#: Metres no DEM node may come nearer to a node-exact outline: far above a
#: double's spacing in a frame of up to 1e5 m, far below a cell. Chosen.
CLEARANCE_M = 1e-3
_SIDES = ("north", "west", "south", "east")


class CatchmentError(ValueError):
    """A catchment that cannot be delineated, in words for the person asking."""


class LakeError(CatchmentError):
    """The lakes cannot seed it: the point in no lake or in two, or a lake
    that does not move into the DEM's CRS."""


class MixedGridRefusal(CatchmentError):  # noqa: N818 -- the name pinned by the suite
    """The window selects tiles on two grids, neither covering it: the
    mosaic's `MixedGridError`, with its `tiles` and words."""

    def __init__(self, message: str, tiles: tuple[str, ...]) -> None:
        super().__init__(message)
        self.tiles = tiles


class CatchmentRequest(BaseModel):
    """The seed point in `seed_crs`, and the lakes (shapely polygons or
    multipolygons in `lakes_crs`) of which the one containing it is the seed.
    Without lakes the seed is the DEM node nearest the point."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    seed: tuple[float, float]
    seed_crs: str
    lakes: tuple[BaseGeometry, ...] | None = None
    lakes_crs: str | None = None
    #: Metres the reduced outline may stray from the fine one; None is twice
    #: the DEM's cell, 0 keeps the fine outline less its collinear vertices.
    outline_tolerance: float | None = None
    #: The gauge's mapped reach, in `seed_crs`, moved into the DEM's CRS:
    #: the pour point is the burnt chain's placed node.
    reach: Reach | None = None
    #: The current outline, in the DEM's CRS: the outline becomes that of its
    #: nodes that drain to the seed, every DEM node kept on its side.
    current: Polygon | None = None

    @model_validator(mode="after")
    def _lakes_have_a_crs(self) -> Self:
        if self.lakes is not None and self.lakes_crs is None:
            raise ValueError("lakes need their CRS")
        if self.current is not None and self.reach is not None:
            raise ValueError("a current outline applies to a lake or a point seed, not a river")
        if self.lakes is not None and self.reach is not None:
            raise ValueError(
                "a river reach and lakes cannot be combined: a lake is already the seed"
            )
        t = self.outline_tolerance
        if t is not None and not (math.isfinite(t) and t >= 0.0):
            raise ValueError(f"the outline tolerance must be finite and at least 0, got {t}")
        return self


@dataclass(frozen=True, slots=True)
class Window:
    """One flood: the window's node extent, its shape, the flood's seconds,
    and the sides it grew on afterwards (none: the catchment is contained)."""

    bounds: Bounds
    rows: int
    cols: int
    seconds: float
    grown: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class GaugeResult:
    """The gauge on the river: the placed node and the burnt chain in the
    DEM's CRS, what the burn did, and the sensitivity at the placed node.
    `causes` joins the sensitivity's causes and, last, `direction` when the
    line runs against the DEM's slope."""

    node: tuple[float, float]
    chain: tuple[tuple[float, float], ...]
    node_offset_m: float
    chain_nodes: int
    lowered_nodes: int
    lowered_max_m: float
    direction_ok: bool
    end_extended_m: float
    end_closed: bool
    downstream_checked: Literal["whole", "partly", "none"]
    sensitivity: Sensitivity
    causes: tuple[str, ...]

    def report_fields(self) -> dict[str, Any]:
        """The gauge's columns in the catchment file's order: the burn's
        fields, then the sensitivity's, its `causes` replaced in place by the
        joined `causes`."""
        skip = ("node", "chain", "sensitivity", "causes")
        own = {k: getattr(self, k) for k in GaugeResult.__slots__ if k not in skip}
        return {**own, **asdict(self.sensitivity), "causes": self.causes}


@dataclass(frozen=True, slots=True)
class Catchment:
    """The fine outline (holes filled) in the DEM's CRS `crs`, the seed point
    there, the lake's area (None without one), node counts, the outline's
    area and what was left out of it, every window, and the last window's
    mask of in-nodes with its `meta`. Then the reduced outline `reduced` (the
    CLI's `reduced_vertices` and `reduced_area_m2` are its vertex count and
    area), the `tolerance` in metres it was reduced to (`outline_tolerance_m`;
    0 keeps the fine outline less its collinear vertices), and the seconds the
    trace and the reduction took."""

    fine: Polygon
    crs: str
    seed: tuple[float, float]
    lake_area: float | None
    nodes: int
    seed_nodes: int
    fine_area: float
    nodes_area: float
    rings_dropped: int
    dropped_nodes: int
    holes_filled: int
    holes_area: float
    windows: tuple[Window, ...]
    mask: npt.NDArray[np.uint8]
    meta: RasterMeta
    trace_seconds: float
    reduced: Polygon
    reduced_area: float
    tolerance: float
    reduce_seconds: float
    gauge: GaugeResult | None = None
    #: With a current outline, the node-exact outline's record fields.
    node_exact: dict[str, bool | int | float] | None = None


#: A flood of one assembled window: its outcome, and what the caller keeps.
type Flood[T] = Callable[[DemTile], tuple[UpstreamOutcome, T]]
#: A node mask over a window: 1 in, 0 out.
type Mask = npt.NDArray[np.uint8]
#: The repository's tiles, as `plan_mosaic` takes them.
type Footprints = Sequence[TileFootprint]


def check_reach_crs(crs: str, repository: DemRepository) -> None:
    """Refuse a river file whose CRS, `crs`, is not the DEM's (its first
    tile's): the one rule `catchment --rivers` and the batch both apply."""
    dem_crs = repository.footprints()[0].meta.crs
    if not same_crs(crs, dem_crs):
        hint = _code_hint(crs, dem_crs)
        raise ValueError(f"the river file's CRS, {crs}, is not the DEM's, {dem_crs}{hint}")


def _code_hint(given: str, dem_crs: str) -> str:
    """When the DEM's CRS is exactly an EPSG code and `given` is not one (a
    WKT that may mean the same CRS), the code to write instead; otherwise
    nothing."""
    code = parse_crs(dem_crs).to_epsg(min_confidence=100)
    if code is None or parse_crs(given).to_epsg(min_confidence=100) is not None:
        return ""
    return f"; if you mean EPSG:{code}, write EPSG:{code}"


def delineate(
    request: CatchmentRequest, repository: DemRepository, resources: Resources | None = None
) -> Catchment:
    """The catchment of the request's seed over the repository's DEM, or a
    :class:`CatchmentError` (truncated by the data's edge or NoData, no lake
    or two under the point, over the memory budget). `resources` gives the
    memory one window may take; None is `Resources.fallback()`."""
    budget = (Resources.fallback() if resources is None else resources).memory_budget
    footprints = repository.footprints()
    dem_crs = single_crs((f.meta.crs for f in footprints), CatchmentError)
    ((x, y),) = reprojector(request.seed_crs, dem_crs)([request.seed])
    if not (math.isfinite(x) and math.isfinite(y)):
        raise CatchmentError(f"the seed {request.seed} has no image in {dem_crs}")
    if request.reach is not None:
        return _gauged(request, repository, footprints, dem_crs, budget)
    lake = _lake(request, dem_crs)
    x0, y0, x1, y1 = lake.bounds if lake is not None else (x, y, x, y)
    mx, my = base = LocalFrame.at(dem_crs, (x, y)).units(WINDOW_MARGIN_M)
    point = (float(x), float(y))

    def flood(tile: DemTile) -> tuple[UpstreamOutcome, tuple[Mask, DemTile]]:
        seed = _seed_mask(tile.meta, lake, point)
        return upstream(tile, seed), (seed, tile)

    bounds = Bounds(x_min=x0 - mx, y_min=y0 - my, x_max=x1 + mx, y_max=y1 + my)
    m, out, (seed, tile), windows = _grow(
        footprints, repository, bounds, flood, burnt=False, budget=budget, base=base
    )
    fine = _outline(dem_crs, lake, point, out, m, seed, tuple(windows))
    if request.current is None:
        return _reduced(fine, dem_crs, request.outline_tolerance)
    return _divided(fine, dem_crs, request, tile, seed)


def _grow[T](
    footprints: Footprints,
    repository: DemRepository,
    bounds: Bounds,
    flood: Flood[T],
    burnt: bool,
    budget: int,
    *,
    base: tuple[float, float],
) -> tuple[RasterMeta, UpstreamOutcome, T, list[Window]]:
    """The window loop: flood, grow until the catchment is clear of the
    window's edge by `base` (the margin in the DEM's units, x and y), or
    refuse (NoData, the data's edge, the memory budget, whose per-node figure
    grows by a burnt copy and `accumulate`'s 10 bytes when `burnt`)."""
    plan, margin = _plan(footprints, bounds, budget), base
    windows: list[Window] = []
    while True:
        m = plan.meta
        itemsize = np.result_type(*(t.dtype for t in plan.tiles)).itemsize
        need = m.rows * m.cols * (itemsize * (1 + burnt) + 2 + 10 * burnt)
        if need > budget:
            raise CatchmentError(
                f"the window is {m.rows} x {m.cols} nodes, {need} bytes to flood, over the "
                f"memory budget of {budget} bytes (set with --memory-budget; half the "
                "machine's memory when it is not set)"
            )
        repository.check(plan)
        tile = assemble(plan, repository.load, load_window=repository.load_window).tile
        t0 = time.perf_counter()
        out, kept = flood(tile)
        seconds = time.perf_counter() - t0
        if out.touches_nodata:
            raise CatchmentError("the catchment reaches NoData in the DEM: it is truncated")
        if out.nodes_in == 0:
            raise CatchmentError("no seed node has data: the seed lies on NoData")
        # Grow while the in-nodes' bounds plus the base margin reach past the
        # window; the step itself takes the margin doubled at each growth.
        probe = _plan(footprints, _joined(m, out, base), budget)
        grown = _grown(plan, probe)
        windows.append(Window(Bounds.of(m.node_box()), m.rows, m.cols, seconds, grown))
        if not grown:
            break
        margin = (2 * margin[0], 2 * margin[1])
        plan = _plan(footprints, _joined(m, out, margin), budget)
    if out.touches_edge:
        sides = _edge_sides(m, out)
        raise CatchmentError(f"the catchment is cut by the data's {' and '.join(sides)} edge")
    return m, out, kept, windows


def _burnt_flood(
    reach: Reach, pick: Callable[[GaugePath], int], frame: LocalFrame
) -> Flood[tuple[DemTile, GaugePath, Mask]]:
    """Burn the reach into the window, and flood from the chain node `pick`
    chooses; keeps the burnt window, the path and the placed node's seed."""

    def flood(tile: DemTile) -> tuple[UpstreamOutcome, tuple[DemTile, GaugePath, Mask]]:
        try:
            burnt, path = burn_reach(tile, reach, frame)
        except BurnRefusal as exc:
            raise CatchmentError(str(exc)) from exc
        seed = np.zeros(burnt.array.shape, dtype=np.uint8)
        seed[tuple(path.chain[path.placed])] = 1
        start = np.zeros_like(seed)
        start[tuple(path.chain[pick(path)])] = 1
        return upstream(burnt, start), (burnt, path, seed)

    return flood


def _gauged(
    request: CatchmentRequest,
    repository: DemRepository,
    footprints: Footprints,
    dem_crs: str,
    budget: int,
) -> Catchment:
    """Stage A floods from the placed node and decides the catchment and every
    refusal; stage B grows on from it until `D` (the first chain node at or
    past `U`) has a catchment clear of the edge, and on its refusal the
    sensitivity is read in stage A's window."""
    reach = request.reach
    assert reach is not None
    line = reprojector(request.seed_crs, dem_crs)(reach.line)
    if not np.isfinite(line).all():
        raise CatchmentError(f"the river reach has a vertex with no image in {dem_crs}")
    frame = LocalFrame.at(dem_crs, tuple((line.min(axis=0) + line.max(axis=0)) / 2))
    if not (frame.is_identity and same_crs(request.seed_crs, dem_crs)):
        reach = reach.model_copy(update={"line": tuple(map(tuple, line.tolist()))})
        reach = reach.model_copy(update={"at": _at_again(request, dem_crs, frame)})
    pad = np.asarray(frame.units(reach.corridor + WINDOW_MARGIN_M))
    base = frame.units(WINDOW_MARGIN_M)
    (x0, y0), (x1, y1) = line.min(axis=0) - pad, line.max(axis=0) + pad
    bounds = Bounds(x_min=x0, y_min=y0, x_max=x1, y_max=y1)
    u = reach.uncertainty

    def at_u(path: GaugePath) -> int:
        past = np.nonzero(path.arc >= u - 1e-6)[0]
        if not past.size:
            raise CatchmentError("the burnt chain ends before the uncertainty")
        return int(past[0])

    placed = _burnt_flood(reach, lambda p: int(p.placed), frame)
    m, out, (burnt, path, seed), windows = _grow(
        footprints, repository, bounds, placed, burnt=True, budget=budget, base=base
    )
    try:
        again = Bounds.of(m.node_box()), _burnt_flood(reach, at_u, frame), True, budget
        b = _grow(footprints, repository, *again, base=base)
    except CatchmentError:
        pass  # stage B never refuses a catchment: read what stage A's window holds
    else:
        # Stage B starts in stage A's last window: one entry per window.
        same = b[3][0].bounds == windows[-1].bounds
        m, (burnt, path, seed), windows = b[0], b[2], [*windows, *b[3][same:]]
        out = upstream(burnt, seed)
    acc = accumulate(burnt)
    down = float(np.hypot(*np.diff(frame.forward(line), axis=0).T).sum()) - reach.at
    cell_km2 = mean_cell_area(np.asarray(out.mask), m) / 1e6
    s = assess(acc.count, acc.reach, acc.flow_to, path, cell_km2, u, down)
    checked: Literal["whole", "partly", "none"] = "whole"
    if "downstream_unread" in s.causes:
        checked = "partly" if s.checked_down_m > 0 else "none"
    xy = [m.node_xy(r, c) for r, c in path.chain.tolist()]
    gauge = GaugeResult(
        node=xy[path.placed],
        chain=tuple(xy),
        node_offset_m=path.node_offset_m,
        chain_nodes=len(xy),
        lowered_nodes=path.lowered_nodes,
        lowered_max_m=path.lowered_max_m,
        direction_ok=path.direction_ok,
        end_extended_m=path.end_extended_m,
        end_closed=path.end_closed,
        downstream_checked=checked,
        sensitivity=s,
        causes=(*s.causes, *(() if path.direction_ok else ("direction",))),
    )
    fine = _outline(dem_crs, None, xy[path.placed], out, m, seed, tuple(windows))
    return replace(_reduced(fine, dem_crs, request.outline_tolerance), gauge=gauge)


def _at_again(request: CatchmentRequest, dem_crs: str, frame: LocalFrame) -> float:
    """The reach's `at` measured again in the burn `frame`: the
    mapped position `P`, `at` metres along the line in the request's CRS (in
    its frame there when in degrees), moved and projected onto the moved line."""
    assert request.reach is not None
    given = np.asarray(request.reach.line, dtype=np.float64)
    near = LocalFrame.at(request.seed_crs, tuple((given.min(axis=0) + given.max(axis=0)) / 2))
    p = LineString(near.forward(given)).interpolate(request.reach.at)
    move = reprojector(request.seed_crs, dem_crs)
    there = frame.forward(move(near.inverse([(p.x, p.y)])))
    return float(LineString(frame.forward(move(given))).project(Point(there[0])))


def _lake(request: CatchmentRequest, dem_crs: str) -> Polygon | None:
    """The one lake part containing the seed point, in the DEM's CRS."""
    if request.lakes is None or request.lakes_crs is None:
        return None
    ((px, py),) = reprojector(request.seed_crs, request.lakes_crs)([request.seed])
    point = Point(px, py)
    found = [p for g in request.lakes for p in shapely.get_parts(g) if p.contains(point)]
    where = f"({px!r}, {py!r}) in {request.lakes_crs}"
    if not found:
        raise LakeError(f"the seed point {where} is in no lake")
    if len(found) > 1:
        raise LakeError(f"the seed point {where} is in {len(found)} lakes; give one")
    move = reprojector(request.lakes_crs, dem_crs)
    lake = shapely.transform(found[0], move)
    if not np.isfinite(shapely.get_coordinates(lake)).all():
        raise LakeError(f"the lake at {where} has a vertex with no image in {dem_crs}")
    assert isinstance(lake, Polygon)
    return lake


def _plan(footprints: Footprints, bounds: Bounds, budget: int) -> MosaicPlan:
    try:
        return plan_mosaic(footprints, bounds, memory_budget=budget)
    except MixedGridError as exc:
        raise MixedGridRefusal(str(exc), exc.tiles) from exc
    except MosaicError as exc:
        raise CatchmentError(str(exc)) from exc


def _seed_mask(m: RasterMeta, lake: Polygon | None, point: tuple[float, float]) -> Mask:
    """The lake's nodes (`shapely.contains_xy`, over its bounding box only),
    or the node nearest the point."""
    seed = np.zeros((m.rows, m.cols), dtype=np.uint8)
    if lake is None:
        r, c = map(round, m.index_of(*point))
        if not (0 <= r < m.rows and 0 <= c < m.cols):
            raise CatchmentError(f"the seed point {point} is outside the DEM")
        seed[r, c] = 1
        return seed
    x0, y0, x1, y1 = lake.bounds
    (top, left), (bottom, right) = m.index_of(x0, y1), m.index_of(x1, y0)
    r0, r1 = max(0, math.floor(top)), min(m.rows - 1, math.ceil(bottom))
    c0, c1 = max(0, math.floor(left)), min(m.cols - 1, math.ceil(right))
    if r0 > r1 or c0 > c1:
        return seed
    r, c = np.indices((r1 - r0 + 1, c1 - c0 + 1))
    x, y = m.node_xy(r + r0, c + c0)
    seed[r0 : r1 + 1, c0 : c1 + 1] = shapely.contains_xy(lake, x, y)
    return seed


def _joined(m: RasterMeta, out: UpstreamOutcome, margin: tuple[float, float]) -> Bounds:
    """The window joined with the in-nodes' bounds grown by `margin`, x and y."""
    mx, my = margin
    x0, y0, x1, y1 = m.node_box()
    (lo_x, lo_y), (hi_x, hi_y) = (
        m.node_xy(out.row_max, out.col_min),
        m.node_xy(out.row_min, out.col_max),
    )
    return Bounds(
        x_min=min(lo_x - mx, x0),
        y_min=min(lo_y - my, y0),
        x_max=max(hi_x + mx, x1),
        y_max=max(hi_y + my, y1),
    )


def _grown(old: MosaicPlan, new: MosaicPlan) -> tuple[str, ...]:
    """The sides on which `new`'s window reaches past `old`'s."""
    a, b = old.window, new.window
    past = (
        b.row0 < a.row0,
        b.col0 < a.col0,
        b.row0 + b.rows > a.row0 + a.rows,
        b.col0 + b.cols > a.col0 + a.cols,
    )
    return tuple(side for side, p in zip(_SIDES, past, strict=True) if p)


def _edge_sides(m: RasterMeta, out: UpstreamOutcome) -> tuple[str, ...]:
    """The window's sides with an in-node in their first two node lines."""
    near = (
        out.row_min <= 1,
        out.col_min <= 1,
        out.row_max + 2 >= m.rows,
        out.col_max + 2 >= m.cols,
    )
    return tuple(side for side, p in zip(_SIDES, near, strict=True) if p)


def _outline(
    dem_crs: str,
    lake: Polygon | None,
    point: tuple[float, float],
    out: UpstreamOutcome,
    m: RasterMeta,
    seed: Mask,
    windows: tuple[Window, ...],
) -> Catchment:
    """The outer ring round the seed point (the pour node without a lake),
    holes filled and every other ring dropped, counted."""
    mask = np.asarray(out.mask)
    t0 = time.perf_counter()
    lattice = trace(mask)
    rings = [np.column_stack(m.node_xy(r[:, 0], r[:, 1])) for r in lattice]
    areas = [_signed_area(r) for r in rings]
    if lake is None:
        r, c = np.argwhere(seed)[0]
        point = m.node_xy(r, c)
    inside = Point(point)
    around = [k for k, a in enumerate(areas) if a > 0 and Polygon(rings[k]).contains(inside)]
    if not around:
        raise CatchmentError(f"no ring of the catchment contains the seed point {point}")
    chosen = max(around, key=lambda k: areas[k])
    fine = Polygon(rings[chosen])
    shapely.prepare(fine)
    within = [k != chosen and fine.contains(Point(rings[k][0])) for k in range(len(rings))]
    dropped = [k for k, a in enumerate(areas) if a > 0 and k != chosen and not within[k]]
    holes = [k for k, a in enumerate(areas) if a < 0 and within[k]]
    return Catchment(
        fine=fine,
        crs=crs_label(dem_crs),
        seed=point,
        lake_area=None if lake is None else area_m2(lake, dem_crs),
        nodes=int(out.nodes_in),
        seed_nodes=int(np.count_nonzero(seed)),
        fine_area=area_m2(fine, dem_crs),
        nodes_area=int(out.nodes_in) * mean_cell_area(mask, m),
        rings_dropped=len(dropped),
        dropped_nodes=_nodes_in(mask, [lattice[k] for k in dropped]),
        holes_filled=len(holes),
        holes_area=sum(area_m2(Polygon(rings[k]), dem_crs) for k in holes),
        windows=windows,
        mask=mask,
        meta=m,
        trace_seconds=time.perf_counter() - t0,
        reduced=fine,
        reduced_area=0.0,
        tolerance=0.0,
        reduce_seconds=0.0,
    )


def _reduced(fine: Catchment, dem_crs: str, tolerance: float | None) -> Catchment:
    """The fine outline reduced to `tolerance` metres (None: twice the cell)
    by `_core.reduce_ring`, in metres from its lower-left corner (in a
    `LocalFrame` at its centre when the DEM is in degrees, so the tolerance
    is in metres either way), the seed point kept inside."""
    x0, y0, x1, y1 = fine.fine.bounds
    frame = LocalFrame.at(dem_crs, ((x0 + x1) / 2, (y0 + y1) / 2))
    tolerance = 2.0 * frame.cell_m(fine.meta) if tolerance is None else tolerance
    ring = frame.forward(np.asarray(fine.fine.exterior.coords)[:-1])
    origin = ring.min(axis=0)
    t0 = time.perf_counter()
    out = reduce_ring(ring - origin, tolerance, frame.forward([fine.seed]) - origin)
    if out.status != ReduceStatus.Ok:
        raise CatchmentError(f"the outline could not be reduced: {out.status.name}")
    reduced = Polygon(frame.inverse(np.asarray(out.ring) + origin))
    return replace(
        fine,
        reduced=reduced,
        reduced_area=area_m2(reduced, dem_crs),
        tolerance=tolerance,
        reduce_seconds=time.perf_counter() - t0,
    )


def _divided(
    fine: Catchment, dem_crs: str, request: CatchmentRequest, tile: DemTile, seed: Mask
) -> Catchment:
    """The outline of the nodes inside `request.current` that drain to the
    seed (`divide.node_set`), reduced by :func:`_node_exact` in metres (a
    `LocalFrame` when the DEM is in degrees), with the record's fields."""
    assert request.current is not None
    m = fine.meta
    x0, y0, x1, y1 = fine.fine.bounds
    frame = LocalFrame.at(dem_crs, ((x0 + x1) / 2, (y0 + y1) / 2))
    t = request.outline_tolerance
    tolerance = 2.0 * frame.cell_m(m) if t is None else t
    r, c = np.indices((m.rows, m.cols))
    xy = frame.forward(np.column_stack([v.ravel() for v in m.node_xy(r, c)]))
    current = shapely.transform(request.current, frame.forward)
    inside = shapely.contains_xy(current, xy[:, 0], xy[:, 1]).reshape(m.rows, m.cols)
    flow = np.asarray(accumulate(tile).flow_to).reshape(m.rows, m.cols)
    s = node_set(inside, np.asarray(fine.mask, dtype=bool), seed.astype(bool), flow)
    t0 = time.perf_counter()
    lattice = max(trace(s.mask), key=len)
    ring = frame.forward(np.column_stack(m.node_xy(lattice[:, 0], lattice[:, 1])))
    cells = band_cells(tolerance, m.delta_x * frame.kx, m.delta_y * frame.ky)
    reduced_ring, passes, keep = _exact_loop(ring, s.mask, xy, tolerance, cells)
    seconds = time.perf_counter() - t0
    reduced, polygon = Polygon(frame.inverse(reduced_ring)), Polygon(frame.inverse(ring))
    # The written polygon checked again, in the frame: side, and nearest node.
    written = shapely.LinearRing(frame.forward(np.asarray(reduced.exterior.coords)))
    held = shapely.contains_xy(Polygon(written), xy[:, 0], xy[:, 1])
    near = shapely.contains_xy(written.buffer(frame.cell_m(m)), xy[:, 0], xy[:, 1])
    mask = s.mask.astype(np.uint8)
    nodes = int(s.mask.sum())
    record: dict[str, bool | int | float] = {
        "node_exact": True,
        "nodes_on_wrong_side": int((held != s.mask.ravel()).sum()),
        "nearest_node_m": float(shapely.distance(written, shapely.points(xy[near])).min()),
        "reduce_passes": passes,
        "keep_points": keep,
        "pinch_nodes": s.pinch_nodes,
        "nodes_moved_in": s.moved_in,
        "nodes_moved_out": s.moved_out,
        "nodes_lost": s.lost,
    }
    return replace(
        fine,
        fine=polygon,
        fine_area=area_m2(polygon, dem_crs),
        nodes=nodes,
        nodes_area=nodes * mean_cell_area(mask, m),
        mask=mask,
        reduced=reduced,
        reduced_area=area_m2(reduced, dem_crs),
        tolerance=tolerance,
        reduce_seconds=seconds,
        node_exact=record,
    )


def _node_exact(
    fine_ring: npt.NDArray[np.float64],
    mask: npt.NDArray[np.bool_],
    xy: npt.NDArray[np.float64],
    tolerance: float,
    cells: int,
) -> tuple[npt.NDArray[np.float64], int]:
    """The reduced ring, open, in the frame of `fine_ring` (the fine outline
    of `mask`, counter-clockwise), and the passes it took: see :func:`_exact_loop`."""
    ring, passes, _ = _exact_loop(fine_ring, mask, xy, tolerance, cells)
    return ring, passes


def _exact_loop(
    fine_ring: npt.NDArray[np.float64],
    mask: npt.NDArray[np.bool_],
    xy: npt.NDArray[np.float64],
    tolerance: float,
    cells: int,
) -> tuple[npt.NDArray[np.float64], int, int]:
    """Reduce `fine_ring` to `tolerance` keeping the nodes of `keep_band(mask,
    cells)` on their side and `CLEARANCE_M` off every new edge; then every
    node of `xy` (row-major as `mask`) on the wrong side or nearer than that
    becomes a keep-point too, and the reduction reruns from the fine ring
    until none is. It ends: each pass adds a node, and with every node kept
    the fine ring itself, at least half a cell's diagonal from every node,
    is an answer. Returns the ring, the passes and the keep-points used."""
    keep = keep_band(mask, cells).ravel()
    want = mask.ravel()
    origin = fine_ring.min(axis=0)
    passes = 0
    while True:
        passes += 1
        out = reduce_ring(fine_ring - origin, tolerance, xy[keep] - origin, CLEARANCE_M)
        if out.status != ReduceStatus.Ok:
            raise CatchmentError(f"the outline could not be reduced: {out.status.name}")
        ring = np.asarray(out.ring) + origin
        line = shapely.LinearRing(ring)
        wrong = shapely.contains_xy(Polygon(line), xy[:, 0], xy[:, 1]) != want
        band = line.buffer(2 * CLEARANCE_M)
        close = np.flatnonzero(shapely.contains_xy(band, xy[:, 0], xy[:, 1]))
        wrong[close[shapely.distance(line, shapely.points(xy[close])) < CLEARANCE_M]] = True
        if not wrong.any():
            return ring, passes, int(keep.sum())
        if (wrong & keep).any():
            raise CatchmentError("the outline's reduction left a kept node on the wrong side")
        keep |= wrong


def _signed_area(ring: npt.NDArray[np.float64]) -> float:
    """Shoelace: positive counter-clockwise."""
    x, y = ring[:, 0], ring[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _nodes_in(mask: Mask, rings: list[npt.NDArray[np.float64]]) -> int:
    """In-nodes inside the dropped outer rings (in lattice units), for the report."""
    count = 0
    for ring in rings:
        # Only the nodes in the ring's box: its vertices are on half-cells.
        (r0, c0), (r1, c1) = np.ceil(ring.min(axis=0)), np.floor(ring.max(axis=0))
        r, c = np.nonzero(mask[int(r0) : int(r1) + 1, int(c0) : int(c1) + 1])
        count += int(shapely.contains_xy(Polygon(ring), r + r0, c + c0).sum())
    return count

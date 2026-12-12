"""The node set and the node-exact outline: `tin_engine.divide` and `catchment._node_exact`.

`docs/increments/219-edge-divide.md` (private repository), sections 3.2, 3.3
and 5, invariants 3, 5 and 6, and section 8, tests 3, 5 and 6 (tests 3 and 5
are in the invariant-critical suite, mutation targets M5-M7).

Test 5's arrays are hand-made: M is passed in, not computed; `flow_to` is
east everywhere (code 5, `3*(dr+1)+(dc+1)` as `accumulate` writes it) but in
the last column, which holds the window's outlets (255); the seed is the last
node of row 0. Test 6 is a 5 x 5 one-cell pinch. Test 3 is fixture G
(section 2.7): 80 x 120 nodes 10 m apart, heights 200 - 0.2 |y - y_d(x)| +
0.01 x m, y_d(x) = 400 + 30 sin(2 pi x / 170) m, the seed every node with
y <= 40 m and 200 <= x <= 1,000 m; M (3,425 nodes) by `upstream`, the current
outline today's reduction of M's fine ring at 20 m with the seed point kept
(14 vertices, 3,419 nodes: 22 A, 28 B). Figures measured before any code
(`219-probes/fixtures2.txt`; the red step's prototype of the recheck, with no
keep-point at band 0, gives the same 4 passes and 26 wrong after one).

Choices beyond the design (listed in the handback): `_node_exact` takes the
fine ring and `xy` (every window node, row-major as `mask.ravel()`) in one
metric frame and returns the reduced ring, open, in that frame; with
`cells` 0 it starts from no keep-point; the clearance is 1e-3 m; `keep_band`
treats nodes beyond the window as out (so a mask touching the window's edge
has a band there, as the fine ring runs along that edge).
"""

from __future__ import annotations

import dataclasses
import importlib
from typing import Any

import numpy as np
import numpy.typing as npt
import pytest
import shapely

from tin_engine.catchment_core import accumulate, reduce_ring, upstream
from tin_engine.io.models import DemTile, RasterMeta
from tin_engine.outline import trace

Bool2 = npt.NDArray[np.bool_]
EAST, OUTLET, NORTH_WEST = 5, 255, 0
EPS = 1e-3


def divide() -> Any:
    return importlib.import_module("tin_engine.divide")


def node_exact() -> Any:
    return importlib.import_module("tin_engine.catchment")._node_exact


def east(rows: int, cols: int) -> npt.NDArray[np.uint8]:
    flow = np.full((rows, cols), EAST, dtype=np.uint8)
    flow[:, -1] = OUTLET
    return flow


def nodes(rows: int, cols: int, *flat: int) -> Bool2:
    m = np.zeros(rows * cols, dtype=bool)
    m[list(flat)] = True
    return m.reshape(rows, cols)


def seed_of(rows: int, cols: int) -> Bool2:
    return nodes(rows, cols, cols - 1)


# ---------------------------------------------------------------- test 5: node_set


class TestNodeSet:
    def test_the_result_is_a_frozen_record(self) -> None:
        got = divide().node_set(nodes(1, 6, 1, 2, 3, 4, 5), nodes(1, 6, *range(6)),
                                seed_of(1, 6), east(1, 6))  # fmt: skip
        assert isinstance(got, divide().NodeSet)
        assert {f.name for f in dataclasses.fields(got)} == {
            "mask", "pinch_nodes", "moved_in", "moved_out", "lost"}  # fmt: skip
        with pytest.raises(dataclasses.FrozenInstanceError):
            got.lost = 1
        assert got.mask.dtype == np.bool_ and got.mask.shape == (1, 6)

    def test_a_the_b_node_outside_c_stays_out(self) -> None:
        # (a) C = nodes 1-5, M = 0-5: node 0 drains in but lies outside.
        got = divide().node_set(nodes(1, 6, 1, 2, 3, 4, 5), nodes(1, 6, *range(6)),
                                seed_of(1, 6), east(1, 6))  # fmt: skip
        assert got.mask.tolist() == [[False, True, True, True, True, True]]
        assert (got.moved_in, got.moved_out, got.lost, got.pinch_nodes) == (0, 0, 0, 0)

    def test_b_the_a_nodes_go_out(self) -> None:
        # (b) C = 0-5, M = 2-5: nodes 0 and 1 drain elsewhere.
        got = divide().node_set(nodes(1, 6, *range(6)), nodes(1, 6, 2, 3, 4, 5),
                                seed_of(1, 6), east(1, 6))  # fmt: skip
        assert got.mask.tolist() == [[False, False, True, True, True, True]]
        assert (got.moved_in, got.moved_out, got.lost) == (0, 2, 0)

    def test_c_a_piece_cut_off_from_the_seed_is_lost(self) -> None:
        # (c) C = 0-5, M every node but 2: nodes 0 and 1 drain in, but node 2
        # parts them from the seed's 8-piece. M5 keeps them (5 nodes, lost 0).
        got = divide().node_set(nodes(1, 6, *range(6)), nodes(1, 6, 0, 1, 3, 4, 5),
                                seed_of(1, 6), east(1, 6))  # fmt: skip
        assert got.mask.tolist() == [[False, False, False, True, True, True]]
        assert got.lost == 2
        assert got.moved_out == 3  # in C, not in S: nodes 0, 1 and 2
        assert got.moved_in == 0

    def test_d_a_node_whose_next_node_is_outside_s_is_kept(self) -> None:
        # (d) Row 0 in C and M; row 1 nodes 0-3 too, node (1, 3) draining east
        # to (1, 4), in neither. No node of C and M is dropped (M6 drops it).
        current = nodes(2, 6, *range(6), 6, 7, 8, 9)
        got = divide().node_set(current, current.copy(), seed_of(2, 6), east(2, 6))
        assert int(got.mask.sum()) == 10
        assert bool(got.mask[1, 3])
        np.testing.assert_array_equal(got.mask, current)
        assert (got.moved_in, got.moved_out, got.lost, got.pinch_nodes) == (0, 0, 0, 0)

    def test_the_inputs_are_not_changed(self) -> None:
        args = (nodes(1, 6, *range(6)), nodes(1, 6, 0, 1, 3, 4, 5), seed_of(1, 6), east(1, 6))
        before = [a.copy() for a in args]
        divide().node_set(*args)
        for got, want in zip(args, before, strict=True):
            np.testing.assert_array_equal(got, want)

    def test_current_is_required(self) -> None:
        with pytest.raises(TypeError, match="current"):
            divide().node_set(None, nodes(1, 6, *range(6)), seed_of(1, 6), east(1, 6))


# ---------------------------------------------------------------- test 6: the pinch


def pinch(flow_at_centre: int) -> Any:
    """5 x 5: C every node but the centre (2, 2) and the corridor (1, 1), (0, 1)
    to the window's edge; M every node. The centre's four sides are in, so it
    is a hole of the 4-connected outside and is filled."""
    current = np.ones((5, 5), dtype=bool)
    current[2, 2] = current[1, 1] = current[0, 1] = False
    flow = east(5, 5)
    flow[2, 2] = flow_at_centre
    return divide().node_set(current, np.ones((5, 5), dtype=bool), seed_of(5, 5), flow)


class TestPinch:
    def test_a_filled_node_draining_diagonally_out_is_one_pinch(self) -> None:
        got = pinch(NORTH_WEST)  # to (1, 1), outside S
        assert got.pinch_nodes == 1
        assert bool(got.mask[2, 2])  # the node is inside the outline
        assert not got.mask[1, 1] and not got.mask[0, 1]
        assert (got.moved_in, got.moved_out, got.lost) == (1, 0, 0)

    def test_a_filled_node_draining_into_s_is_no_pinch(self) -> None:
        got = pinch(EAST)  # to (2, 3), in S
        assert got.pinch_nodes == 0
        assert bool(got.mask[2, 2])


# ---------------------------------------------------------------- keep_band, band_cells


class TestKeepBand:
    def test_one_node_and_one_cell_is_its_3_by_3(self) -> None:
        band = divide().keep_band(nodes(5, 5, 12), 1)
        assert band.dtype == np.bool_
        np.testing.assert_array_equal(band, np.pad(np.ones((3, 3), dtype=bool), 1))

    def test_zero_cells_is_no_node(self) -> None:
        assert not divide().keep_band(nodes(5, 5, 12), 0).any()

    def test_both_sides_of_a_block(self) -> None:
        mask = np.zeros((9, 9), dtype=bool)
        mask[2:7, 2:7] = True
        band = divide().keep_band(mask, 1)
        # In: the block's 16 rim nodes; out: the 24 nodes round it; the centre 3 x 3 not.
        assert int((band & mask).sum()) == 16 and int((band & ~mask).sum()) == 24
        assert not band[3:6, 3:6].any()

    @pytest.mark.parametrize(
        ("tolerance", "cx", "cy", "cells"),
        [(20.0, 10.0, 10.0, 3), (25.0, 10.0, 10.0, 4), (20.0, 5.3, 11.1, 5), (1.0, 10.0, 10.0, 2)],
    )
    def test_band_cells_is_the_ceiling_over_the_smaller_side_plus_one(
        self, tolerance: float, cx: float, cy: float, cells: int
    ) -> None:
        assert divide().band_cells(tolerance, cx, cy) == cells


# ---------------------------------------------------------------- test 3: fixture G

ROWS, COLS, DX = 80, 120, 10.0


@pytest.fixture(scope="module")
def g() -> dict[str, Any]:
    r, c = np.mgrid[0:ROWS, 0:COLS]
    x, y = c * DX, (ROWS - 1 - r) * DX
    z = np.ascontiguousarray(200 - 0.2 * np.abs(y - (400 + 30 * np.sin(2 * np.pi * x / 170)))
                             + 0.01 * x)  # fmt: skip
    meta = RasterMeta(x_min=0.0, y_max=(ROWS - 1) * DX, delta_x=DX, delta_y=DX, cols=COLS,
                      rows=ROWS, epsg=25833, nodata=None, nodata_source="absent",
                      pixel_is_area=False, vertical_unit_assumed=True)  # fmt: skip
    tile = DemTile(meta=meta, array=z)
    seed = (y <= 40) & (x >= 200) & (x <= 1000)
    m = np.asarray(upstream(tile, seed.astype(np.uint8)).mask).reshape(ROWS, COLS).astype(bool)
    flow = np.asarray(accumulate(tile).flow_to).reshape(ROWS, COLS)
    xy = np.column_stack([x.ravel(), y.ravel()]).astype(np.float64)
    fine = ring_xy(m)
    o = fine.min(axis=0)
    today = np.asarray(reduce_ring(fine - o, 20.0, np.array([[600.0, 20.0]]) - o).ring) + o
    current = shapely.contains_xy(shapely.Polygon(today), xy[:, 0], xy[:, 1]).reshape(ROWS, COLS)
    return {"m": m, "seed": seed, "flow": flow, "xy": xy, "today": today, "current": current}


def ring_xy(mask: Bool2) -> npt.NDArray[np.float64]:
    """The fine ring of `mask` in G's metres, counter-clockwise, open."""
    rg = max(trace(mask), key=len)
    return np.column_stack([rg[:, 1] * DX, (ROWS - 1 - rg[:, 0]) * DX])


def wrong_side(ring: npt.NDArray[np.float64], mask: Bool2, xy: npt.NDArray[np.float64]) -> int:
    inside = shapely.contains_xy(shapely.Polygon(ring), xy[:, 0], xy[:, 1])
    return int((inside != mask.ravel()).sum())


def nearest(ring: npt.NDArray[np.float64], xy: npt.NDArray[np.float64]) -> float:
    return float(shapely.distance(shapely.LinearRing(ring), shapely.points(xy)).min())


class TestFixtureG:
    def test_the_fixture_is_section_2_7_s(self, g: dict[str, Any]) -> None:
        m, cur = g["m"], g["current"]
        assert int(m.sum()) == 3425 and len(ring_xy(m)) == 302
        assert len(g["today"]) == 14 and int(cur.sum()) == 3419
        assert int((cur & ~m).sum()) == 22 and int((~cur & m).sum()) == 28

    def test_node_set_takes_out_the_22_a_nodes_and_brings_in_none(self, g: dict[str, Any]) -> None:
        got = divide().node_set(g["current"], g["m"], g["seed"], g["flow"])
        assert int(got.mask.sum()) == 3397
        assert (got.moved_in, got.moved_out, got.lost, got.pinch_nodes) == (0, 22, 0, 0)
        assert not (got.mask & ~g["current"]).any() and not (got.mask & ~g["m"]).any()

    def test_band_3_one_pass_26_vertices_every_node_on_its_side(self, g: dict[str, Any]) -> None:
        s = divide().node_set(g["current"], g["m"], g["seed"], g["flow"]).mask
        assert int(divide().keep_band(s, 3).sum()) == 1552
        ring, passes = node_exact()(ring_xy(s), s, g["xy"], 20.0, 3)
        assert len(ring) == 26 and passes == 1
        assert wrong_side(np.asarray(ring), s, g["xy"]) == 0
        assert nearest(np.asarray(ring), g["xy"]) >= EPS

    def test_band_0_four_passes_end_with_none_on_the_wrong_side(self, g: dict[str, Any]) -> None:
        # M7 (the recheck runs once) leaves the 26 of a single pass.
        s = divide().node_set(g["current"], g["m"], g["seed"], g["flow"]).mask
        ring, passes = node_exact()(ring_xy(s), s, g["xy"], 20.0, 0)
        assert passes == 4
        assert wrong_side(np.asarray(ring), s, g["xy"]) == 0
        assert nearest(np.asarray(ring), g["xy"]) >= EPS

    def test_a_single_pass_from_band_0_leaves_26_on_the_wrong_side(self, g: dict[str, Any]) -> None:
        s = divide().node_set(g["current"], g["m"], g["seed"], g["flow"]).mask
        fine = ring_xy(s)
        o = fine.min(axis=0)
        one = np.asarray(reduce_ring(fine - o, 20.0, np.zeros((0, 2)), clearance=EPS).ring) + o
        assert wrong_side(one, s, g["xy"]) == 26

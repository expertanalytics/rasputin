"""The level rule, the owner of each node across tiles and lattices, the
gather and its median, the shore ring and the crest rule:
`tin_engine.lake_levels`, pure functions of arrays and polygons, and
`tin_engine.mosaic.lattices`.

`docs/increments/234-level-lakes.md` (private repository), section 9 (tests
1-4, 6 and 12), R4.3, R4.3b, R4.11, R6.5, R7.1 and R7.3 (the owner and the
gather behind tests 5 and 14), invariants 1, 2, 10 and 11, and the
degenerate input of section 7. Invariant-critical: tests 1-4, 12, and the
folder figures of tests 5 and 14. Mutation targets killed here: M1-M5, M10,
M11, M12 (the rule's half), M13, M14, M17 and M22 (the CLI suite kills them
again through the command, with M15, M18 and M20).

Figures: the design's probes (`fixtures.txt`, `crest_fixture.txt`,
`folder_fixture.txt`), measured before any code. A level is a float32, so it
is compared exactly; the shore ring's depth (about 1.27 m, heights near
100 m) carries 1e-9 m, well above float64 rounding at 1e3 m and far below
the float32 steps (about 8e-6 m at 100 m) that separate it from a mutant.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt
import pytest
import shapely
from numpy.testing import assert_array_equal

from lake_fixtures import (
    EPSG,
    F1,
    F1_ALL_CELLS,
    F1_LEVEL,
    F1_MEAN,
    F2,
    F2_LEVEL,
    F3,
    F7_A_ALONE,
    F7_LEVEL,
    F8_LEVEL,
    ISLAND,
    STEP,
    Piece,
    X,
    Y,
    base,
    f1,
    f4b,
    f7_a,
    f7_b,
    f8_c,
    fine,
    fine_tile,
    inside,
    lake_levels,
    meta,
    node,
    plane,
    tile,
)
from tin_engine.io.models import TileFootprint

Mask = npt.NDArray[np.bool_]
#: The absolute bound on depths (see the docstring).
TIGHT = 1e-9


def levels_of(z: npt.ArrayLike, lakes: list[shapely.Geometry]) -> tuple[object, ...]:
    return tuple(lake_levels().lake_levels(tile(z), lakes))


def one(z: npt.ArrayLike, lake: shapely.Geometry) -> object:
    (found,) = levels_of(z, [lake])
    return found


# ---------------------------------------------------------------- tests 1-4: the level rule


class TestLevelRule:
    """Test 1 (F1): the median of the cells over 15 m inside the outline."""

    def test_f1_level_is_the_float32_median_of_the_cells_15_m_in(self) -> None:
        found = one(f1(), F1)
        assert found.level_m == F1_LEVEL  # 102.41 as float32; M1 gives 102.7125, M2 102.88
        assert found.level_m != F1_MEAN and found.level_m != F1_ALL_CELLS
        assert (found.index, found.cells, found.cells_used, found.rule) == (0, 400, 256, "15 m in")

    def test_the_level_is_a_float32_value(self) -> None:
        found = one(f1(), F1)
        assert float(np.float32(found.level_m)) == found.level_m

    def test_without_the_hill_and_bank_the_level_is_102_40(self) -> None:
        assert one(f1(hill=False), F1).level_m == float(np.float32(102.40))

    def test_the_spread_is_2_to_98_percent_of_the_cells_used(self) -> None:
        z = f1()
        used = z[inside(F1.buffer(-15))].astype(np.float64)
        want = np.percentile(used, 98) - np.percentile(used, 2)
        assert one(z, F1).spread_m == pytest.approx(want, abs=TIGHT)

    def test_duplicate_and_collinear_vertices_change_nothing(self) -> None:
        # F1's outline with a repeated corner and points along each side,
        # one 1e-9 m off the side (nearly collinear): the same cells, the same level.
        ring = [(100, 100), (100, 100), (200, 100), (300, 100), (300, 200 + 1e-9), (300, 300),
                (200, 300), (100, 300), (100, 200), (100, 100)]  # fmt: skip
        found = one(f1(), shapely.Polygon(ring))
        assert (found.level_m, found.cells, found.cells_used) == (F1_LEVEL, 400, 256)


class TestFallback:
    """Test 2: under 5 cells 15 m in, all the lake's cells (M3)."""

    def test_f2_has_no_cell_15_m_in_and_takes_all_nine(self) -> None:
        found = one(f1(), F2)
        assert found.level_m == F2_LEVEL  # 100.78; M3 (threshold 0) has no cell to take
        assert (found.cells, found.cells_used, found.rule) == (9, 9, "all")

    def test_four_cells_15_m_in_are_too_few(self) -> None:
        # box(100, 100, 160, 160): 36 cells, 4 of them 15 m in (x, y in 125, 135).
        lake = shapely.box(100, 100, 160, 160)
        z = base()
        z[inside(lake.buffer(-15))] += np.float32(3.0)  # the four inner cells stand out
        assert int(inside(lake.buffer(-15)).sum()) == 4
        all_cells = float(np.float32(np.median(z[inside(lake)])))
        inner = float(np.float32(np.median(z[inside(lake.buffer(-15))])))
        assert all_cells != inner  # the test can tell the two apart
        found = one(z, lake)
        assert (found.level_m, found.cells, found.cells_used, found.rule) == (
            all_cells, 36, 36, "all",
        )  # fmt: skip

    def test_five_cells_15_m_in_are_enough(self) -> None:
        # box(100, 100, 190, 150): 45 cells, 5 of them 15 m in (y 125, x 125-165).
        lake = shapely.box(100, 100, 190, 150)
        z = base()
        assert int(inside(lake.buffer(-15)).sum()) == 5
        inner = float(np.float32(np.median(z[inside(lake.buffer(-15))])))
        found = one(z, lake)
        assert (found.level_m, found.cells, found.cells_used, found.rule) == (
            inner, 45, 5, "15 m in",
        )  # fmt: skip

    def test_a_lake_with_no_valid_cell_has_no_level_and_changes_nothing(self) -> None:
        z = f1()
        z[inside(F2)] = np.nan
        found = one(z, F2)
        assert (found.level_m, found.cells, found.cells_used, found.rule) == (None, 0, 0, "none")
        grid = lake_levels().level_cells(tile(z), [F2], [found])
        assert_array_equal(grid, z)  # NaN where NaN, bit for bit elsewhere

    def test_nodata_cells_are_not_cells(self) -> None:
        # Two of F2's nine cells NoData (the caller's -9999): seven cells, all used.
        z = f1()
        z[node(55, 55)] = -9999.0
        z[node(75, 75)] = -9999.0
        (found,) = lake_levels().lake_levels(tile(z, nodata=-9999.0), [F2])
        valid = inside(F2) & (z != -9999.0)
        assert (found.cells, found.cells_used, found.rule) == (7, 7, "all")
        assert found.level_m == float(np.float32(np.median(z[valid])))

    def test_infinite_heights_are_cells_nan_heights_are_not(self) -> None:
        # NaN is no data; +inf is a value (the median of nine takes the middle one).
        z = f1()
        z[node(55, 55)] = np.nan
        z[node(75, 75)] = np.inf
        found = one(z, F2)
        assert (found.cells, found.cells_used) == (8, 8)
        assert found.level_m == float(np.float32(np.median(z[inside(F2) & ~np.isnan(z)])))


class TestIslands:
    """Test 3 (F3): NVE's holes are outside the lake and keep their heights (M5)."""

    def test_the_hole_is_not_in_the_level(self) -> None:
        found = one(f1(), F3)
        assert found.level_m == float(np.float32(102.40))  # M5 (exterior only): 102.41
        assert (found.cells, found.cells_used, found.rule) == (384, 204, "15 m in")

    def test_the_sixteen_hole_nodes_keep_their_heights(self) -> None:
        z = f1()
        found = one(z, F3)
        grid = lake_levels().level_cells(tile(z), [F3], [found])
        hole = inside(ISLAND)
        assert int(hole.sum()) == 16
        assert_array_equal(grid[hole], z[hole])
        assert (grid[inside(F3)] == np.float32(found.level_m)).all()

    def test_an_island_near_the_outer_shore(self) -> None:
        # A hole 1 m inside F1's west shore: its nodes (x 105) are not cells.
        near = shapely.box(101, 180, 109, 220)
        lake = shapely.Polygon(F1.exterior.coords, [near.exterior.coords])
        assert int(inside(near).sum()) == 4
        found = one(f1(), lake)
        assert found.cells == 396


class TestIdempotence:
    """Test 4 and invariant 1: the level survives the float32 write (M4)."""

    def test_f4b_level_is_the_float32_of_the_float64_median(self) -> None:
        found = one(f4b(), F1)
        assert found.level_m == 100.05000305175781  # M4 (no float32): 100.05
        assert found.level_m != 100.05

    def test_the_rule_on_the_level_terrain_returns_the_level_bit_for_bit(self) -> None:
        z = f4b()
        found = one(z, F1)
        grid = lake_levels().level_cells(tile(z), [F1], [found])
        assert grid.dtype == np.float32
        assert one(grid, F1).level_m == found.level_m

    def test_f1_is_idempotent_too(self) -> None:
        found = one(f1(), F1)
        grid = lake_levels().level_cells(tile(f1()), [F1], [found])
        assert one(grid, F1).level_m == found.level_m


class TestLevelCells:
    """Invariant 2: every cell of a lake holds its level; every other node is
    the DEM's, NoData included, bit for bit."""

    def test_only_the_lake_cells_change(self) -> None:
        z = f1()
        z[node(355, 355)] = -9999.0  # NoData on land
        z[node(105, 205)] = -9999.0  # NoData on F1's bank: a lake node that is no cell
        t = tile(z, nodata=-9999.0)
        found = lake_levels().lake_levels(t, [F1])
        grid = lake_levels().level_cells(t, [F1], found)
        cells = inside(F1) & (z != -9999.0)
        assert (grid[cells] == np.float32(F1_LEVEL)).all()
        assert_array_equal(grid[~cells].view(np.uint32), z[~cells].view(np.uint32))

    def test_a_cell_of_two_lakes_takes_the_lower_level(self) -> None:
        # Section 7: overlapping outlines. A is F2; B overlaps its east column.
        a, b = F2, shapely.box(70, 52, 98, 78)
        z = base()
        found = lake_levels().lake_levels(tile(z), [a, b])
        both = inside(a) & inside(b)
        assert int(both.sum()) == 3  # x 75, y 55-75
        grid = lake_levels().level_cells(tile(z), [a, b], found)
        assert found[0].level_m != found[1].level_m
        assert (grid[both] == np.float32(min(found[0].level_m, found[1].level_m))).all()

    def test_a_multipolygon_is_one_lake(self) -> None:
        two = shapely.MultiPolygon([F2, shapely.box(302, 302, 328, 328)])
        found = one(base(), two)
        assert (found.cells, found.rule) == (18, "all")
        assert found.level_m == float(np.float32(np.median(base()[inside(two)])))

    def test_a_lake_past_the_tile_is_levelled_where_inside_it(self) -> None:
        lake = shapely.box(-50, 100, 60, 200)
        grid = lake_levels().level_cells(tile(base()), [lake], [level(0, 50.0)])
        assert (grid[inside(lake)] == np.float32(50.0)).all() and int(inside(lake).sum()) == 60


def level(index: int, level_m: float | None) -> object:
    rule = "none" if level_m is None else "all"
    return lake_levels().LakeLevel(
        index=index, level_m=level_m, cells=9, cells_used=9, rule=rule, spread_m=0.0
    )


def test_a_tile_in_degrees_is_refused() -> None:
    t = tile(base(), epsg=4326, step=0.0001, x0=8.0, y0=61.0)
    with pytest.raises(ValueError, match="degrees"):
        lake_levels().lake_levels(t, [shapely.box(8.001, 60.999, 8.002, 60.998)])


# ------------------------------------------------- R4.3, R7.1: the owner of each node


def oracle_owned(piece: Piece, ranked: Sequence[Sequence[Piece]]) -> Mask:
    """The owner rule written out (R4.3, R7.1): within its lattice a node is
    the tile's when no other tile of the lattice holds it deeper (depth to the
    nearest edge of the node box, in cells; ties to the first name); and no
    tile of a lattice ranked before has a node box holding it (closed)."""
    x, y = piece.xy

    def depth(p: Piece) -> npt.NDArray[np.float64]:
        rows, cols = p.z.shape
        c, r = (x - p.x0) / STEP, (p.y0 - y) / STEP
        d = np.minimum.reduce([c, r, cols - 1 - c, rows - 1 - r])
        return np.where(d >= -1e-9, d, -np.inf)

    rank = next(i for i, g in enumerate(ranked) if piece in g)
    mine, keep = depth(piece), np.ones(piece.z.shape, dtype=bool)
    for other in ranked[rank]:
        if other is not piece:
            d = depth(other)
            keep &= (mine > d + 1e-9) | ((abs(mine - d) <= 1e-9) & (piece.name < other.name))
    for group in ranked[:rank]:
        for other in group:
            keep &= ~np.isfinite(depth(other))
    return keep


def owned(piece: Piece, pieces: Sequence[Piece]) -> Mask:
    footprints = [p.footprint() for p in pieces]
    found = lake_levels().owned_nodes(piece.meta, piece.name, footprints)
    assert found.shape == piece.z.shape and found.dtype == np.bool_
    return np.asarray(found)


class TestOwnedNodes:
    """R4.3 and R7.1, invariant 11: every position counted from one tile."""

    def test_f7_one_lattice_is_the_mosaics_owner(self) -> None:
        a, b = f7_a(), f7_b()
        for p in (a, b):
            assert_array_equal(owned(p, [a, b]), oracle_owned(p, [[a, b]]))
        # Row 20 (the lake's rows): a owns columns to 22, b from 23.
        assert np.flatnonzero(owned(a, [a, b])[20]).max() == 22
        assert np.flatnonzero(owned(b, [a, b])[20]).min() + 20 == 23

    def test_f7_ties_go_to_the_name_that_sorts_first(self) -> None:
        # Column 22 is a depth tie (2 cells from a's east edge and b's west);
        # with b renamed to sort first it takes the tie (M14).
        a, b = f7_a("m.tif"), f7_b("b.tif")
        assert owned(b, [a, b])[20, 2] and not owned(a, [a, b])[20, 22]

    def test_f7_every_position_is_counted_once(self) -> None:
        a, b = f7_a(), f7_b()
        count = np.zeros((40, 40), dtype=int)
        count[:, :25] += owned(a, [a, b])
        count[:, 20:] += owned(b, [a, b])
        assert (count == 1).all()

    def test_f8_two_lattices_the_first_ranked_counts_its_whole_box(self) -> None:
        # One tile each, a's name first: a's lattice is ranked first. c counts
        # only its nodes outside a's node box (x 5-245, closed): x 250-390.
        a, c = f7_a(), f8_c()
        assert owned(a, [a, c]).all()
        got = owned(c, [a, c])
        x, _ = c.xy
        assert_array_equal(got, x > 245)  # M22 (none dropped): all; M17 (c first): a's x < 200 only
        assert_array_equal(got, oracle_owned(c, [[a], [c]]))

    def test_the_lattice_with_more_tiles_ranks_first(self) -> None:
        # c split in two (c1, c2 on its lattice) outranks a, whose name sorts first.
        a, c = f7_a(), f8_c()
        c1, c2 = Piece("c1.tif", 200.0, c.z[:, :12]), Piece("c2.tif", 300.0, c.z[:, 10:])
        pieces = [a, c1, c2]
        x, _ = a.xy
        assert_array_equal(owned(a, pieces), x < 200)
        assert owned(c1, pieces).any() and owned(c2, pieces).any()
        for p in pieces:
            assert_array_equal(owned(p, pieces), oracle_owned(p, [[c1, c2], [a]]))

    def test_a_tile_alone_owns_every_node(self) -> None:
        a = f7_a()
        assert owned(a, [a]).all()


class TestLattices:
    """R6.5: the mosaic's grouping, moved out unchanged: by name, in order."""

    def test_f8_two_lattices_and_f7_one(self) -> None:
        from tin_engine.mosaic import lattices

        a, b, c = f7_a(), f7_b(), f8_c()
        groups = lattices([c.footprint(), b.footprint(), a.footprint()])
        assert [[f.name for f in g] for g in groups] == [["a.tif", "b.tif"], ["c.tif"]]
        assert all(isinstance(f, TileFootprint) for g in groups for f in g)
        assert [[f.name for f in g] for g in lattices([b.footprint(), a.footprint()])] == [
            ["a.tif", "b.tif"]
        ]


# ------------------------------------------------- R4.3b: the gather and the median


def level_over(pieces: Sequence[Piece], masks: Sequence[Mask], lake: shapely.Geometry) -> object:
    ll = lake_levels()
    parts = []
    for p, m in zip(pieces, masks, strict=True):
        (gathered,) = ll.lake_values(p.tile(), m, [lake])
        parts.append(gathered)
    return ll.level_of(0, parts)


class TestGather:
    """Tests 5 and 14's levels from the parts (R4.11, R7.3)."""

    def test_f7_level_from_the_owned_nodes_of_both_tiles(self) -> None:
        a, b = f7_a(), f7_b()
        found = level_over([a, b], [owned(a, [a, b]), owned(b, [a, b])], F1)
        assert found.level_m == F7_LEVEL  # M13 (every node): 102.16000366210938
        assert (found.cells, found.cells_used, found.rule) == (400, 256, "15 m in")

    def test_f7_every_node_counted_is_the_m13_figure(self) -> None:
        # The figure M13 gives, so the two can be told apart.
        a, b = f7_a(), f7_b()
        every = [np.ones((40, 25), bool), np.ones((40, 20), bool)]
        found = level_over([a, b], every, F1)
        assert (found.level_m, found.cells, found.cells_used) == (102.16000366210938, 500, 336)

    def test_f7_ties_to_the_later_name_is_the_m14_figure(self) -> None:
        a, b = f7_a("m.tif"), f7_b("b.tif")
        found = level_over([a, b], [owned(a, [a, b]), owned(b, [a, b])], F1)
        assert found.level_m == 102.0999984741211

    def test_f7_a_alone(self) -> None:
        a = f7_a()
        found = level_over([a], [owned(a, [a])], F1)
        assert (found.level_m, found.cells, found.cells_used) == (F7_A_ALONE, 300, 208)

    def test_f8_one_level_over_both_lattices(self) -> None:
        a, c = f7_a(), f8_c()
        found = level_over([a, c], [owned(a, [a, c]), owned(c, [a, c])], F1)
        # M17 (c ranked first): 102.44499969482422; M22 (none dropped): 102.55000305175781, 500.
        assert (found.level_m, found.cells, found.cells_used) == (F8_LEVEL, 400, 272)

    def test_f8_mutant_figures_are_distinct(self) -> None:
        a, c = f7_a(), f8_c()
        xa, _ = a.xy
        xc, _ = c.xy
        m17 = level_over([a, c], [xa < 200, np.ones(c.z.shape, bool)], F1)
        m22 = level_over([a, c], [np.ones(a.z.shape, bool), np.ones(c.z.shape, bool)], F1)
        assert (m17.level_m, m17.cells, m17.cells_used) == (102.44499969482422, 400, 272)
        assert (m22.level_m, m22.cells, m22.cells_used) == (102.55000305175781, 500, 352)
        assert xc.min() == 200.0

    def test_the_fallback_counts_inner_cells_over_all_parts(self) -> None:
        # box(100, 100, 190, 150) has 5 cells 15 m in (y 125, x 125-165):
        # split 2 + 3 across two parts, still five, so "15 m in".
        lake = shapely.box(100, 100, 190, 150)
        west, east = X < 150, X >= 150
        t = tile(base())
        ll = lake_levels()
        parts = [ll.lake_values(t, m, [lake])[0] for m in (west, east)]
        assert sorted(p.inner.size for p in parts) == [2, 3]
        found = ll.level_of(0, parts)
        assert (found.cells, found.cells_used, found.rule) == (45, 5, "15 m in")

    def test_no_part_no_level(self) -> None:
        found = lake_levels().level_of(3, [])
        assert (found.index, found.level_m, found.cells, found.rule) == (3, None, 0, "none")

    def test_nodata_nodes_are_summed_over_the_owned_parts(self) -> None:
        z = f1()
        z[node(105, 205)] = -9999.0  # one of F1's nodes, owned by the west half
        t = tile(z, nodata=-9999.0)
        ll = lake_levels()
        parts = [ll.lake_values(t, m, [F1])[0] for m in (X < 200, X >= 200)]
        found = ll.level_of(0, parts)
        assert [p.nodata_nodes for p in parts] == [1, 0]
        assert (found.cells, found.nodata_nodes) == (399, 1)

    def test_one_tile_gathered_whole_is_the_tiles_level(self) -> None:
        t = tile(f1())
        ll = lake_levels()
        parts = ll.lake_values(t, np.ones((40, 40), bool), [F1, F2, F3])
        got = [ll.level_of(k, [p]) for k, p in enumerate(parts)]
        assert got == list(ll.lake_levels(t, [F1, F2, F3]))

    def test_the_values_are_float32(self) -> None:
        (part,) = lake_levels().lake_values(tile(f4b()), np.ones((40, 40), bool), [F1])
        assert part.every.dtype == np.float32 and part.inner.dtype == np.float32

    def test_sub_millimetre_edges_far_from_the_origin(self) -> None:
        # The grid moved 600 km east and 6,800 km north. The lake's west and
        # east edges pass 0.5 mm outside node columns 10 and 20 (they are in);
        # its south and north edges 0.5 mm inside node rows 30 and 10 (out).
        x0, y0 = 600_005.0, 6_800_395.0
        t = tile(base(), x0=x0, y0=y0)
        lake = shapely.box(x0 + 99.9995, y0 - 299.9995, x0 + 200.0005, y0 - 100.0005)
        (part,) = lake_levels().lake_values(t, np.ones((40, 40), bool), [lake])
        assert part.every.size == 11 * 19  # columns 10-20, rows 11-29


# ---------------------------------------------------------------- test 6: the shore ring


class TestShoreRing:
    def test_f1_ring_figures(self) -> None:
        z = f1()
        found = lake_levels().lake_levels(tile(z), [F1])
        (ring,) = lake_levels().shore_ring(tile(z), [F1], found)
        # Under by over 0.05 m in float64 (9.1): node (175, 305) lies 0.0500031 m under: 42.
        assert (ring.index, ring.ring_nodes, ring.under_nodes) == (0, 84, 42)
        assert ring.under_m2 == 42 * STEP * STEP
        assert ring.deepest_m == pytest.approx(1.2700042724609375, abs=TIGHT)
        assert ring.deepest_xy == (95.0, 95.0)  # the ring's south-west corner

    def test_a_ring_with_no_node_under_the_level_has_no_deepest_place(self) -> None:
        z = f1()
        found = lake_levels().lake_levels(tile(z), [F1])
        high = z.copy()
        high[~inside(F1)] += np.float32(30.0)
        (ring,) = lake_levels().shore_ring(tile(high), [F1], found)
        assert (ring.ring_nodes, ring.under_nodes, ring.under_m2) == (84, 0, 0.0)
        assert ring.deepest_xy is None

    def test_owned_ring_nodes_only_and_merged_they_are_the_whole_ring(self) -> None:
        z = f1()
        t = tile(z)
        found = lake_levels().lake_levels(t, [F1])
        west, east = X < 200, X >= 200
        ll = lake_levels()
        parts = [ll.shore_ring(t, [F1], found, owned=m)[0] for m in (west, east)]
        (whole,) = ll.shore_ring(t, [F1], found)
        assert parts[0].ring_nodes + parts[1].ring_nodes == 84
        assert 0 < parts[1].ring_nodes < 84
        merged = ll.merge_shores(0, parts)
        assert merged == whole  # sums; the deepest the largest, at (95, 95) in the west part

    def test_merge_takes_the_deepest_part(self) -> None:
        sf = lake_levels().ShoreFigure
        p = [
            sf(index=0, ring_nodes=5, under_nodes=2, under_m2=200.0, deepest_m=0.5,
               deepest_xy=(1.0, 2.0)),
            sf(index=0, ring_nodes=7, under_nodes=3, under_m2=300.0, deepest_m=0.9,
               deepest_xy=(3.0, 4.0)),
            sf(index=0, ring_nodes=4, under_nodes=0, under_m2=0.0, deepest_m=0.0, deepest_xy=None),
        ]  # fmt: skip
        got = lake_levels().merge_shores(6, p)
        assert (got.index, got.ring_nodes, got.under_nodes, got.under_m2) == (6, 16, 5, 500.0)
        assert (got.deepest_m, got.deepest_xy) == (0.9, (3.0, 4.0))


# ---------------------------------------------------------------- test 12: the crest rule

P125 = shapely.Point(125, 105)
P127 = shapely.Point(127.3, 103.9)  # in node (125, 105)'s cell too
P145 = shapely.Point(145, 95)


def f2_cells() -> Mask:
    return inside(F2)


class TestCrestNodes:
    """Test 12's point rule (M12's refusal)."""

    def test_two_points_in_one_cell_name_it_once(self) -> None:
        nodes = lake_levels().crest_nodes(meta(), [P125, P127, P145], f2_cells())
        assert nodes.dtype == np.int64
        assert nodes.tolist() == [list(node(125, 105)), list(node(145, 95))]

    def test_a_point_in_a_lake_cell_is_refused_naming_it(self) -> None:
        with pytest.raises(ValueError, match=r"65(\.0+)?\D+65(\.0+)?"):
            lake_levels().crest_nodes(meta(), [shapely.Point(65, 65)], f2_cells())

    def test_a_point_on_a_cell_edge_is_refused_naming_it(self) -> None:
        with pytest.raises(ValueError, match=r"130(\.0+)?\D+105(\.0+)?"):
            lake_levels().crest_nodes(meta(), [shapely.Point(130, 105)], f2_cells())

    def test_a_point_off_the_grid_is_refused_naming_it(self) -> None:
        with pytest.raises(ValueError, match=r"405(\.0+)?\D+105(\.0+)?"):
            lake_levels().crest_nodes(meta(), [shapely.Point(405, 105)], f2_cells())


class TestRaiseCrests:
    """Test 12 and invariant 10 (M10, M11)."""

    def raised(self) -> tuple[npt.NDArray[np.float32], tuple[object, ...]]:
        nodes = lake_levels().crest_nodes(meta(), [P125, P127, P145], f2_cells())
        return lake_levels().raise_crests(base(), meta(), nodes, fine_tile())

    def test_node_125_105_takes_the_highest_fine_node_in_its_cell(self) -> None:
        grid, _ = self.raised()
        assert base()[node(125, 105)] == np.float32(101.45999908447266)
        assert grid[node(125, 105)] == np.float32(103.0)  # M10 (+-6 m): 110.0

    def test_node_145_95_keeps_its_height_where_the_fine_model_is_lower(self) -> None:
        grid, _ = self.raised()
        assert grid[node(145, 95)] == np.float32(101.63999938964844)  # M11: 100.694

    def test_every_other_node_is_untouched(self) -> None:
        grid, _ = self.raised()
        assert grid.dtype == np.float32
        keep = np.ones(grid.shape, dtype=bool)
        keep[node(125, 105)] = keep[node(145, 95)] = False
        assert_array_equal(grid[keep].view(np.uint32), base()[keep].view(np.uint32))
        assert grid[node(135, 105)] == np.float32(101.55999755859375)  # its 110.0 spike unnamed

    def test_the_figures_record_before_finer_highest_and_after(self) -> None:
        _, figures = self.raised()
        got = [(f.x, f.y, f.before_m, f.fine_max_m, f.after_m) for f in figures]
        assert got == [
            (125.0, 105.0, 101.45999908447266, 103.0, 103.0),
            (145.0, 95.0, 101.63999938964844, 100.69400024414062, 101.63999938964844),
        ]

    def test_the_input_grid_is_not_mutated(self) -> None:
        z = base()
        nodes = lake_levels().crest_nodes(meta(), [P125], f2_cells())
        lake_levels().raise_crests(z, meta(), nodes, fine_tile())
        assert_array_equal(z.view(np.uint32), base().view(np.uint32))

    def test_a_cell_the_finer_model_does_not_reach_is_refused_naming_it(self) -> None:
        nodes = np.array([node(155, 105)], dtype=np.int64)
        with pytest.raises(ValueError, match=r"155(\.0+)?\D+105(\.0+)?"):
            lake_levels().raise_crests(base(), meta(), nodes, fine_tile())

    def test_a_cell_the_finer_model_covers_in_part_is_refused(self) -> None:
        t = tile(fine()[:, 3:], x0=103.5, y0=119.5, step=1.0)  # node (105, 105)'s cell half covered
        nodes = np.array([node(105, 105)], dtype=np.int64)
        with pytest.raises(ValueError, match=r"105(\.0+)?\D+105(\.0+)?"):
            lake_levels().raise_crests(base(), meta(), nodes, t)

    def test_nodata_in_the_cell_is_refused(self) -> None:
        z = fine()
        z[13, 25] = -9999.0  # (125.5, 106.5), in node (125, 105)'s cell
        t = tile(z, x0=100.5, y0=119.5, step=1.0, nodata=-9999.0)
        nodes = np.array([node(125, 105)], dtype=np.int64)
        with pytest.raises(ValueError, match=r"125(\.0+)?\D+105(\.0+)?"):
            lake_levels().raise_crests(base(), meta(), nodes, t)

    def test_a_finer_model_in_another_crs_is_refused(self) -> None:
        nodes = np.array([node(125, 105)], dtype=np.int64)
        with pytest.raises(ValueError, match="CRS"):
            lake_levels().raise_crests(base(), meta(), nodes, fine_tile(epsg=25832))


def test_the_fixtures_are_the_designs() -> None:
    # Section 9: node (r, c) at x = 5 + 10 c, y = 395 - 10 r; the fine model 50 x 30;
    # F7's b 1.0 under F1 on its five overlap columns; F8's c on the half-cell lattice.
    assert (X[0, 0], Y[0, 0], X[0, -1], Y[-1, 0]) == (5.0, 395.0, 395.0, 5.0)
    assert fine().shape == (30, 50) and meta().epsg == EPSG
    a, b, c = f7_a(), f7_b(), f8_c()
    assert a.z.shape == (40, 25) and b.z.shape == (40, 20) and c.z.shape == (40, 20)
    assert_array_equal(b.z[:, :5] + np.float32(1.0), f1()[:, 20:25])
    assert_array_equal(b.z[:, 5:], f1()[:, 25:])
    assert c.xy[0][0, 0] == 200.0 and c.z[0, 0] == plane(200.0, 395.0)

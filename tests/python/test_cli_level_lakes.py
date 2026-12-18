"""`rasputin level-lakes`: a folder of DEM tiles in, the same tiles out with
every lake at one level, the record, the refusals and the crest option.

`docs/increments/234-level-lakes.md` (private repository), R4.2, R5.2, R6.1,
R6.2, R7.1 and R7.3, section 3.2b, and tests 5, 9, 12 (its command half), 14,
15 and 17; invariants 1, 2, 10, 11 and 12. Invariant-critical: tests 5, 14,
15 and 17. Mutation targets killed here: M12, M13, M14, M15, M17, M18, M20
and M22 (named on the tests that kill them).

The tiles are the fixture grid's (`lake_fixtures`): F7 two tiles on one
lattice, F8 two lattices, F9 a crest in an overlap. Every height is float32,
compared bit for bit. The command writes zlib with the floating-point
predictor, which tifffile writes and reads only with the core's `codecs`
extra, so the suite needs it.

Choices beyond the design (in the handback): the record is
`<out>/level-lakes.json`; its lake table is the one object holding `columns`
and `rows`, whose columns carry the field names of `LakeLevel` and
`ShoreFigure` with `vatnlnr` and `navn`; per output tile an object with
`name`, `sha256` and `cells_set`; `lattices` one entry per lattice, in rank
order, naming its first tile and its tile count; `lakes_past_tiles` and
`lakes_meeting_nodata` list lake indices; per crest node and tile an object
with `CrestFigure`'s fields; the output folder is named only in `command`;
an invalid lake is named as the core's `InvalidPolygons` names one, "feature
<fid>", with GEOS's reason; a refusal is exit 2 naming its option and leaves
no record; an empty lakes file writes the tiles unchanged.
"""

from __future__ import annotations

import hashlib
import io
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import shapely
import tifffile
from numpy.testing import assert_array_equal

from cli_helpers import invoke, plain, squashed
from geographic_fixtures import geographic_tile_tiff
from geotiff_fixtures import HAS_CODECS, micro_tiff
from lake_fixtures import (
    F1,
    F1_LEVEL,
    F2,
    F2_LEVEL,
    F7_A_ALONE,
    F7_LEVEL,
    F8_LEVEL,
    F9_X0,
    F9_Y0,
    FINE_X0,
    FINE_Y0,
    Piece,
    base,
    dicts_with,
    f1,
    f7_a,
    f7_b,
    f8_c,
    f9_fine,
    feature,
    fine,
    inside,
    lake_rows,
    node,
    write_dem,
    write_features,
    write_folder,
)
from tin_engine.dem_input import DemRequest, open_dem
from tin_engine.io.geotiff import decode_dem
from tin_engine.io.models import Bounds
from tin_engine.mosaic import MixedGridError

pytestmark = pytest.mark.skipif(
    not HAS_CODECS, reason="the command writes zlib with predictor 3: the `codecs` extra"
)

USAGE = 2
RECORD = "level-lakes.json"
NODATA = -9999.0
#: Two NoData nodes: one on land, one on F1's bank (a lake node that is no cell).
HOLES = ((355.0, 355.0), (105.0, 205.0))
CREST_KEYS = {"x", "y", "before_m", "fine_max_m", "after_m"}
TILE_KEYS = {"name", "sha256", "cells_set"}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(where: Path, *args: str, out: str = "out") -> tuple[int, str, Path]:
    target = where / out
    code, output = invoke("level-lakes", *args, "--out", str(target))
    return code, output, target


def made(where: Path, *args: str, out: str = "out") -> Path:
    code, output, target = run(where, *args, out=out)
    assert code == 0, output
    return target


def record_of(folder: Path) -> dict[str, Any]:
    doc: dict[str, Any] = json.loads((folder / RECORD).read_text())
    return doc


def row(folder: Path, index: int = 0) -> dict[str, Any]:
    (found,) = [r for r in lake_rows(record_of(folder)) if r["index"] == index]
    return found


def read(path: Path) -> np.ndarray:
    return np.asarray(decode_dem(io.BytesIO(path.read_bytes())).array)


def refused(where: Path, *args: str, says: tuple[str, ...]) -> str:
    code, output, target = run(where, *args)
    assert code == USAGE, output
    assert "Traceback" not in output and "No such option" not in output, output
    for word in says:
        assert word in output, f"{word!r} not in {output!r}"
    assert not (target / RECORD).exists()
    return output


def names_point(output: str, x: float, y: float) -> None:
    assert re.search(rf"{x:g}(\.0+)?\D+{y:g}(\.0+)?", output), output


def lakes_file(where: Path, *lakes: dict[str, Any]) -> Path:
    found = lakes or (feature(F1, vatnlnr=101, navn="Fyrstevatn"),)
    return write_features(where / "lakes.geojson", list(found))


def folder_of(where: Path, *pieces: Piece) -> Path:
    return write_folder(where / "tiles", *pieces)


def mosaic_window(folder: Path, box: tuple[float, float, float, float]) -> Any:
    return open_dem(DemRequest(sources=(folder,), bounds=Bounds.of(box))).tile


def node_values(tile: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    m = tile.meta
    x, y = np.meshgrid(
        m.x_min + m.delta_x * np.arange(m.cols), m.y_max - m.delta_y * np.arange(m.rows)
    )
    return x, y, np.asarray(tile.array)


def assert_written(piece: Piece, written: np.ndarray, level: float, cells: int) -> None:
    """Invariants 2 and 12: the piece's lake cells hold `level`, every other
    node is the source's, byte for byte, on the source's own lattice."""
    x, y = piece.xy
    lake = inside(F1, x, y)
    assert written.shape == piece.z.shape and written.dtype == np.float32
    assert int(lake.sum()) == cells
    assert (written[lake] == np.float32(level)).all(), piece.name
    assert_array_equal(written[~lake].view(np.uint32), piece.z[~lake].view(np.uint32))


def oracle_shore(tile: Any, level: float) -> tuple[int, int, tuple[float, float]]:
    """F1's shore ring on a window: nodes outside F1, 8-next to a cell, and
    those over 0.05 m under `level` in float64, and the deepest one's x, y."""
    x, y, z = node_values(tile)
    lake = inside(F1, x, y)
    grown = np.zeros_like(lake)
    padded = np.pad(lake, 1)
    for dr in range(3):
        for dc in range(3):
            grown |= padded[dr : dr + lake.shape[0], dc : dc + lake.shape[1]]
    ring = grown & ~lake
    depth = np.float64(level) - z.astype(np.float64)
    under = ring & (depth > 0.05)
    at = np.unravel_index(np.argmax(np.where(under, depth, -np.inf)), z.shape)
    return int(ring.sum()), int(under.sum()), (float(x[at]), float(y[at]))


# ---------------------------------------------------------------- test 9: one tile


def f1_with_nodata() -> np.ndarray:
    z = f1()
    for x, y in HOLES:
        z[node(x, y)] = NODATA
    return z


def dem_file(where: Path, z: np.ndarray | None = None, name: str = "dem.tif") -> Path:
    """The fixture grid as a point-registered GeoTIFF with GDAL_NODATA -9999."""
    grid = f1_with_nodata() if z is None else z
    stream = micro_tiff(
        grid, tiepoint=(0.0, 0.0, 0.0, 5.0, 395.0, 0.0), scale=(10.0, 10.0, 0.0), nodata="-9999"
    )
    path = where / name
    path.write_bytes(stream.getvalue())
    return path


@pytest.fixture
def single(tmp_path: Path) -> tuple[Path, Path, Path]:
    dem = dem_file(tmp_path)
    lakes = lakes_file(tmp_path, feature(F1, vatnlnr=101, navn="Fyrstevatn"), feature(F2))
    return dem, lakes, made(tmp_path, "--dem", str(dem), "--lakes", str(lakes))


class TestOneTile:
    """Test 9: F1 as one tile; DIR holds it under its own name."""

    def test_the_folder_holds_the_tile_and_the_record_only(
        self, single: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = single
        assert sorted(p.name for p in out.iterdir()) == ["dem.tif", RECORD]

    def test_the_core_reads_it_back_on_the_dems_nodes(
        self, single: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = single
        tile = decode_dem(io.BytesIO((out / "dem.tif").read_bytes()))
        m = tile.meta
        assert (m.x_min, m.y_max, m.delta_x, m.delta_y, m.rows, m.cols) == (5, 395, 10, 10, 40, 40)
        assert (m.epsg, m.pixel_is_area, m.nodata) == (25833, False, NODATA)

    def test_lake_cells_hold_their_level_and_every_other_node_is_the_dems(
        self, single: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = single
        got, z = read(out / "dem.tif"), f1_with_nodata()
        f1_cells, f2_cells = inside(F1) & (z != NODATA), inside(F2)
        assert (got[f1_cells] == np.float32(F1_LEVEL)).all()
        assert (got[f2_cells] == np.float32(F2_LEVEL)).all()
        rest = ~(f1_cells | f2_cells)
        assert_array_equal(got[rest].view(np.uint32), z[rest].view(np.uint32))
        for x, y in HOLES:
            assert got[node(x, y)] == np.float32(NODATA)  # NoData round-trips

    def test_float32_tiled_512_zlib_with_the_floating_point_predictor(
        self, single: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = single
        with tifffile.TiffFile(out / "dem.tif") as tif:
            page = tif.pages[0]
            assert page.dtype == np.float32
            assert (int(page.compression), int(page.predictor)) == (8, 3)
            assert page.is_tiled and (page.tilelength, page.tilewidth) == (512, 512)
            assert float(str(page.tags[42113].value).strip("\x00 ")) == NODATA

    def test_the_record_holds_the_tiles_hashes_in_and_out_and_the_lakes_rows(
        self, single: tuple[Path, Path, Path]
    ) -> None:
        dem, lakes, out = single
        doc = record_of(out)
        text = (out / RECORD).read_text()
        assert sha(dem) in text and sha(lakes) in text
        (written,) = list(dicts_with(doc, TILE_KEYS))
        assert (written["name"], written["sha256"]) == ("dem.tif", sha(out / "dem.tif"))
        assert written["cells_set"] == 399 + 9  # F1's cells less its NoData node, and F2's
        first, second = row(out, 0), row(out, 1)
        assert (first["vatnlnr"], first["navn"]) == (101, "Fyrstevatn")
        assert (first["level_m"], first["cells"], first["cells_used"], first["rule"]) == (
            F1_LEVEL, 399, 256, "15 m in",
        )  # fmt: skip
        assert (first["ring_nodes"], first["under_nodes"]) == (84, 42)
        assert list(first["deepest_xy"]) == [95.0, 95.0]
        assert (second["level_m"], second["cells"], second["rule"]) == (F2_LEVEL, 9, "all")
        assert doc["lakes_meeting_nodata"] == [0]
        assert doc["lakes_past_tiles"] == []

    def test_a_rerun_writes_the_same_bytes(self, single: tuple[Path, Path, Path]) -> None:
        dem, lakes, out = single
        again = made(out.parent, "--dem", str(dem), "--lakes", str(lakes), out="again")
        assert (again / "dem.tif").read_bytes() == (out / "dem.tif").read_bytes()
        doc, doc_again = record_of(out), record_of(again)
        doc.pop("command"), doc_again.pop("command")  # it names --out; no clock time
        assert doc_again == doc

    def test_the_written_tile_levels_to_itself(self, single: tuple[Path, Path, Path]) -> None:
        # Invariant 1: the rule on the written model returns each level bit for bit.
        _, lakes, out = single
        again = made(out.parent, "--dem", str(out / "dem.tif"), "--lakes", str(lakes), out="twice")
        assert row(again, 0)["level_m"] == F1_LEVEL and row(again, 1)["level_m"] == F2_LEVEL
        assert (again / "dem.tif").read_bytes() == (out / "dem.tif").read_bytes()


class TestDegenerate:
    def test_an_empty_lakes_file_writes_the_tiles_unchanged(self, tmp_path: Path) -> None:
        dem = dem_file(tmp_path)
        none = write_features(tmp_path / "none.geojson", [])
        out = made(tmp_path, "--dem", str(dem), "--lakes", str(none))
        z = f1_with_nodata()
        assert_array_equal(read(out / "dem.tif").view(np.uint32), z.view(np.uint32))
        assert lake_rows(record_of(out)) == []

    def test_a_lake_on_no_tile_has_no_level_and_changes_nothing(self, tmp_path: Path) -> None:
        dem = dem_file(tmp_path)
        far = feature(shapely.box(1000, 1000, 1100, 1100), navn="Fjernt")
        out = made(tmp_path, "--dem", str(dem), "--lakes", str(lakes_file(tmp_path, far)))
        assert (row(out)["level_m"], row(out)["cells"], row(out)["rule"]) == (None, 0, "none")
        assert_array_equal(read(out / "dem.tif").view(np.uint32), f1_with_nodata().view(np.uint32))

    def test_nan_heights_are_no_data(self, tmp_path: Path) -> None:
        # A tile with no NoData sentinel: NaN is no data, kept, and no cell.
        z = f1()
        z[node(105, 205)] = np.nan
        folder = folder_of(tmp_path, Piece("n.tif", 5.0, z))
        out = made(tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path)))
        got = read(out / "n.tif")
        assert np.isnan(got[node(105, 205)])
        assert (row(out)["level_m"], row(out)["cells"]) == (F1_LEVEL, 399)


# ---------------------------------------------------------------- test 5: seams (F7)


@pytest.fixture
def f7(tmp_path: Path) -> tuple[Path, Path, Path]:
    folder = folder_of(tmp_path, f7_a(), f7_b())
    lakes = lakes_file(tmp_path)
    return folder, lakes, made(tmp_path, "--dem", str(folder), "--lakes", str(lakes))


class TestSeams:
    """Test 5 (F7) and invariants 2, 3 and 11: each node counted by its owner."""

    def test_the_level_from_each_node_once(self, f7: tuple[Path, Path, Path]) -> None:
        _, _, out = f7
        got = row(out)
        # M13 (every node of every tile): 102.16000366210938, 500, 336; M14: 102.0999984741211.
        assert (got["level_m"], got["cells"], got["cells_used"]) == (F7_LEVEL, 400, 256)

    def test_the_level_equals_the_mosaic_windows(self, f7: tuple[Path, Path, Path]) -> None:
        folder, _, out = f7
        x, y, z = node_values(mosaic_window(folder, (80, 80, 320, 320)))
        inner = inside(F1.buffer(-15), x, y)
        assert int(inner.sum()) == 256
        assert float(np.float32(np.median(z[inner].astype(np.float64)))) == row(out)["level_m"]

    def test_every_lake_cell_on_both_tiles_holds_it_land_keeps_its_own(
        self, f7: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = f7
        a, b = f7_a(), f7_b()
        assert_written(a, read(out / "a.tif"), F7_LEVEL, 300)
        assert_written(b, read(out / "b.tif"), F7_LEVEL, 200)  # M15 leaves b's 60 unowned
        # The 100 overlap land nodes keep a's and b's own, differing, values.
        land = ~inside(F1, *a.xy)[:, 20:25]
        assert int(land.sum()) == 100
        assert (read(out / "a.tif")[:, 20:25][land] != read(out / "b.tif")[:, :5][land]).all()

    def test_the_shore_figures_counted_by_owner_are_the_mosaic_windows(
        self, f7: tuple[Path, Path, Path]
    ) -> None:
        folder, _, out = f7
        ring, under, deepest = oracle_shore(mosaic_window(folder, (60, 60, 340, 340)), F7_LEVEL)
        got = row(out)
        assert (got["ring_nodes"], got["under_nodes"], list(got["deepest_xy"])) == (
            ring, under, list(deepest),
        )  # fmt: skip
        assert ring == 84

    def test_the_record_per_tile(self, f7: tuple[Path, Path, Path]) -> None:
        folder, lakes, out = f7
        tiles = {t["name"]: t for t in dicts_with(record_of(out), TILE_KEYS)}
        assert sorted(tiles) == ["a.tif", "b.tif"]
        assert (tiles["a.tif"]["cells_set"], tiles["b.tif"]["cells_set"]) == (300, 200)
        for name in tiles:
            assert tiles[name]["sha256"] == sha(out / name)
        text = (out / RECORD).read_text()
        assert sha(folder / "a.tif") in text and sha(folder / "b.tif") in text
        assert sha(lakes) in text
        assert record_of(out)["lakes_past_tiles"] == []

    def test_a_second_run_on_the_written_folder_returns_the_level(
        self, f7: tuple[Path, Path, Path]
    ) -> None:
        _, lakes, out = f7
        again = made(out.parent, "--dem", str(out), "--lakes", str(lakes), out="again")
        assert row(again)["level_m"] == F7_LEVEL
        for name in ("a.tif", "b.tif"):
            assert (again / name).read_bytes() == (out / name).read_bytes()

    def test_a_alone_the_lake_past_the_tiles(self, tmp_path: Path) -> None:
        folder = folder_of(tmp_path, f7_a())
        out = made(tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path)))
        got = row(out)
        assert (got["level_m"], got["cells"], got["cells_used"]) == (F7_A_ALONE, 300, 208)
        assert record_of(out)["lakes_past_tiles"] == [0]
        assert_written(f7_a(), read(out / "a.tif"), F7_A_ALONE, 300)


# ---------------------------------------------------------------- test 14: two lattices (F8)


@pytest.fixture
def f8(tmp_path: Path) -> tuple[Path, Path, Path]:
    folder = folder_of(tmp_path, f7_a(), f8_c())
    lakes = lakes_file(tmp_path)
    return folder, lakes, made(tmp_path, "--dem", str(folder), "--lakes", str(lakes))


class TestTwoLattices:
    """Test 14 (R7.3): one level per lake from both lattices; nothing resampled."""

    def test_one_level_from_both_lattices(self, f8: tuple[Path, Path, Path]) -> None:
        _, _, out = f8
        got = row(out)
        # M17 (c's lattice first): 102.44499969482422; M22 (none dropped): 102.55000305175781, 500.
        assert (got["level_m"], got["cells"], got["cells_used"]) == (F8_LEVEL, 400, 272)
        assert len(lake_rows(record_of(out))) == 1

    def test_every_lake_cell_on_both_lattices_holds_it(self, f8: tuple[Path, Path, Path]) -> None:
        _, _, out = f8
        assert_written(f7_a(), read(out / "a.tif"), F8_LEVEL, 300)
        assert_written(f8_c(), read(out / "c.tif"), F8_LEVEL, 200)  # M20: 102.83000183105469

    def test_c_keeps_its_own_lattice(self, f8: tuple[Path, Path, Path]) -> None:
        _, _, out = f8
        m = decode_dem(io.BytesIO((out / "c.tif").read_bytes())).meta
        assert (m.x_min, m.y_max, m.cols, m.rows) == (200.0, 395.0, 20, 40)

    def test_the_record_names_both_lattices_in_rank_order(
        self, f8: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = f8
        first, second = record_of(out)["lattices"]
        assert "a.tif" in json.dumps(first) and 1 in first.values()
        assert "c.tif" in json.dumps(second) and 1 in second.values()

    def test_a_second_run_returns_the_level_bit_for_bit(self, f8: tuple[Path, Path, Path]) -> None:
        _, lakes, out = f8
        again = made(out.parent, "--dem", str(out), "--lakes", str(lakes), out="again")
        assert row(again)["level_m"] == F8_LEVEL

    def test_the_written_folder_reads_through_the_mosaic_per_lattice(
        self, f8: tuple[Path, Path, Path]
    ) -> None:
        _, _, out = f8
        x, _, _ = node_values(mosaic_window(out, (10, 10, 190, 390)))
        assert ((x - 5.0) % 10.0 == 0).all()  # a's lattice: whole tens plus 5
        x, _, _ = node_values(mosaic_window(out, (250, 10, 380, 390)))
        assert (x % 10.0 == 0).all()  # c's lattice
        with pytest.raises(MixedGridError, match="not resampled onto one another"):
            mosaic_window(out, (80, 80, 320, 320))


# ------------------------------------------------ test 15: a crest in an overlap (F9)


class TestCrestInAnOverlap:
    """Test 15 (F9): both tiles holding the crest node raise it."""

    def test_both_tiles_raise_the_node_and_the_mosaic_reads_it(self, tmp_path: Path) -> None:
        folder = folder_of(tmp_path, f7_a(), f7_b())
        fine_dem = write_dem(tmp_path / "fine.tif", f9_fine(), x0=F9_X0, y0=F9_Y0, step=1.0)
        crest = write_features(tmp_path / "crest.geojson", [feature(shapely.Point(225, 55))])
        out = made(
            tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path)),
            "--crest", str(crest), "--crest-dem", str(fine_dem),
        )  # fmt: skip
        a, b = read(out / "a.tif"), read(out / "b.tif")
        assert (f7_a().z[34, 22], f7_b().z[34, 2]) == (
            np.float32(102.36000061035156), np.float32(101.36000061035156),
        )  # fmt: skip
        assert a[34, 22] == np.float32(103.0) and b[34, 2] == np.float32(103.0)
        _, _, z = node_values(mosaic_window(out, (215, 45, 235, 65)))
        assert z[1, 1] == np.float32(103.0)
        crests = sorted(
            tuple(c[k] for k in ("x", "y", "before_m", "fine_max_m", "after_m"))
            for c in dicts_with(record_of(out), CREST_KEYS)
        )
        assert crests == [
            (225.0, 55.0, 101.36000061035156, 103.0, 103.0),
            (225.0, 55.0, 102.36000061035156, 103.0, 103.0),
        ]
        # Every other node as without the crest (invariant 10).
        keep_a = np.ones(a.shape, bool)
        keep_a[34, 22] = False
        lake = inside(F1, *f7_a().xy)
        assert_array_equal(
            a[keep_a & ~lake].view(np.uint32), f7_a().z[keep_a & ~lake].view(np.uint32)
        )


# ------------------------------------------------ test 17: the clip and invalid lakes


class TestClipAndInvalidLakes:
    """Test 17 (R5.2)."""

    def test_a_lake_clipped_to_the_tiles_box_plus_20_m(self, tmp_path: Path) -> None:
        # F7's a alone: F1 runs 55 m past its box. M18 (no margin): 102.1500015258789, 176.
        folder = folder_of(tmp_path, f7_a())
        out = made(tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path)))
        assert (row(out)["level_m"], row(out)["cells_used"]) == (F7_A_ALONE, 208)

    def test_a_lake_that_only_touches_a_box_is_a_line_and_dropped(self, tmp_path: Path) -> None:
        # A lake whose west edge lies on a's box plus 20 m (x 265): the
        # intersection is a line; the lake meets no node and has no level.
        folder = folder_of(tmp_path, f7_a())
        touch = feature(shapely.box(265, 100, 300, 300))
        out = made(tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path, touch)))
        assert (row(out)["level_m"], row(out)["cells"]) == (None, 0)

    def test_an_invalid_lake_is_refused_before_any_tile_is_decoded(self, tmp_path: Path) -> None:
        # The folder holds a tile whose data is cut short: a run that decoded
        # a tile first would fail on it, not on the lakes.
        folder = folder_of(tmp_path, f7_a())
        broken = folder / "z.tif"
        write_dem(broken, np.ones((40, 25), np.float32), x0=1005.0)
        broken.write_bytes(broken.read_bytes()[:1000])
        bow = shapely.Polygon([(100, 100), (300, 300), (300, 100), (100, 300)])
        lakes = lakes_file(
            tmp_path, feature(F1), feature(bow, navn="Sløyfa"), feature(shapely.Polygon(
                [(10, 10), (50, 50), (50, 10), (10, 50)]))
        )  # fmt: skip
        output = refused(tmp_path, "--dem", str(folder), "--lakes", str(lakes), says=("--lakes",))
        assert "feature 1" in output and "feature 2" in output and "feature 0" not in output
        assert output.count("Self-intersection") == 2

    @pytest.mark.parametrize("bad", [float("nan"), float("inf")])
    def test_a_lake_with_a_non_finite_vertex_is_refused(self, tmp_path: Path, bad: float) -> None:
        folder = folder_of(tmp_path, f7_a())
        doc = {
            "type": "FeatureCollection",
            "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::25833"}},
            "features": [{"type": "Feature", "properties": {}, "geometry": {
                "type": "Polygon",
                "coordinates": [[[100, 100], [bad, 100], [200, 200], [100, 100]]],
            }}],
        }  # fmt: skip
        lakes = tmp_path / "lakes.geojson"
        lakes.write_text(json.dumps(doc))
        output = refused(tmp_path, "--dem", str(folder), "--lakes", str(lakes), says=("--lakes",))
        assert "feature 0" in output


# ---------------------------------------------------------------- the refusals (R4.2)


class TestRefusals:
    def test_a_dem_in_degrees(self, tmp_path: Path) -> None:
        dem = tmp_path / "degrees.tif"
        dem.write_bytes(geographic_tile_tiff(np.full((8, 8), 100.0, np.float32)).getvalue())
        lakes = write_features(
            tmp_path / "lakes.geojson",
            [feature(shapely.box(-43.9995, -19.0015, -43.9985, -19.0005))],
            crs="urn:ogc:def:crs:OGC:1.3:CRS84",
        )
        refused(tmp_path, "--dem", str(dem), "--lakes", str(lakes), says=("--dem", "degrees"))

    def test_tiles_in_two_crss(self, tmp_path: Path) -> None:
        folder = folder_of(tmp_path, f7_a())
        write_dem(folder / "z.tif", base()[:5, :5], x0=1005.0, epsg=25832)
        refused(tmp_path, "--dem", str(folder), "--lakes", str(lakes_file(tmp_path)),
                says=("--dem", "CRS"))  # fmt: skip

    def test_a_lakes_file_with_no_crs(self, tmp_path: Path) -> None:
        # A null `crs` member (9.1): a missing one is GeoJSON's WGS 84.
        lakes = lakes_file(tmp_path)
        doc = json.loads(lakes.read_text())
        doc["crs"] = None
        lakes.write_text(json.dumps(doc))
        refused(tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes),
                says=("--lakes", "CRS"))  # fmt: skip

    def test_an_out_folder_holding_a_file(self, tmp_path: Path) -> None:
        (tmp_path / "out").mkdir()
        (tmp_path / "out" / "kept.txt").write_text("kept\n")
        refused(tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes_file(tmp_path)),
                says=("--out",))  # fmt: skip
        assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["kept.txt"]

    def test_an_empty_out_folder_is_used(self, tmp_path: Path) -> None:
        (tmp_path / "out").mkdir()
        out = made(tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes_file(tmp_path)))
        assert (out / "dem.tif").is_file()

    def test_a_new_out_folder_is_made_with_its_parents(self, tmp_path: Path) -> None:
        out = made(
            tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes_file(tmp_path)),
            out="deep/er/out",
        )  # fmt: skip
        assert (out / "dem.tif").is_file() and (out / RECORD).is_file()

    def test_a_symlinked_out_is_refused_not_followed(self, tmp_path: Path) -> None:
        elsewhere = tmp_path / "elsewhere"
        elsewhere.mkdir()
        (tmp_path / "out").symlink_to(elsewhere, target_is_directory=True)
        code, output, _ = run(
            tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes_file(tmp_path))
        )
        assert code == USAGE, output
        said = plain(output)
        assert squashed(f"{tmp_path / 'out'} is a symlink; refusing to follow it") in squashed(said)
        assert "--out" in said
        assert list(elsewhere.iterdir()) == []

    def test_a_symlink_inside_out_is_refused_and_its_target_kept(self, tmp_path: Path) -> None:
        victim = tmp_path / "victim.txt"
        victim.write_text("kept\n")
        (tmp_path / "out").mkdir()
        (tmp_path / "out" / RECORD).symlink_to(victim)
        code, output, out = run(
            tmp_path, "--dem", str(dem_file(tmp_path)), "--lakes", str(lakes_file(tmp_path))
        )
        assert code == USAGE and "--out" in output, output
        assert victim.read_text() == "kept\n"
        assert sorted(p.name for p in out.iterdir()) == [RECORD]


# ---------------------------------------------------------------- test 12: the crest option


def crest_args(
    where: Path, *points: tuple[float, float], fine_epsg: int = 25833
) -> tuple[str, ...]:
    """The base plane with F2 as its one lake, the crest points, and F6's finer model."""
    dem = dem_file(where, base())
    lakes = write_features(where / "lakes.geojson", [feature(F2)])
    crest = write_features(where / "crest.geojson", [feature(shapely.Point(p)) for p in points])
    fine_dem = write_dem(
        where / "fine.tif", fine(), x0=FINE_X0, y0=FINE_Y0, step=1.0, epsg=fine_epsg
    )
    return (
        *("--dem", str(dem), "--lakes", str(lakes)),
        *("--crest", str(crest), "--crest-dem", str(fine_dem)),
    )


class TestCrest:
    def test_the_named_nodes_are_raised_never_lowered(self, tmp_path: Path) -> None:
        out = made(tmp_path, *crest_args(tmp_path, (125, 105), (127.3, 103.9), (145, 95)))
        got, z = read(out / "dem.tif"), base()
        assert got[node(125, 105)] == np.float32(103.0)  # M10 (+-6 m): 110.0
        assert got[node(145, 95)] == np.float32(101.63999938964844)  # M11: 100.694
        assert got[node(135, 105)] == np.float32(101.55999755859375)  # its 110.0 spike unnamed
        cells = inside(F2)
        assert (got[cells] == np.float32(F2_LEVEL)).all()
        rest = ~cells
        rest[node(125, 105)] = False
        assert_array_equal(got[rest].view(np.uint32), z[rest].view(np.uint32))

    def test_the_record_holds_each_crest_node_and_the_hashes(self, tmp_path: Path) -> None:
        out = made(tmp_path, *crest_args(tmp_path, (125, 105), (127.3, 103.9), (145, 95)))
        crests = [tuple(c[k] for k in ("x", "y", "before_m", "fine_max_m", "after_m"))
                  for c in dicts_with(record_of(out), CREST_KEYS)]  # fmt: skip
        assert crests == [
            (125.0, 105.0, 101.45999908447266, 103.0, 103.0),
            (145.0, 95.0, 101.63999938964844, 100.69400024414062, 101.63999938964844),
        ]
        text = (out / RECORD).read_text()
        assert sha(tmp_path / "crest.geojson") in text and sha(tmp_path / "fine.tif") in text

    def test_a_crest_dem_folder_hashes_every_file_in_it(self, tmp_path: Path) -> None:
        args = list(crest_args(tmp_path, (125, 105)))
        folder = tmp_path / "fine"
        folder.mkdir()
        (tmp_path / "fine.tif").rename(folder / "b.tif")
        write_dem(folder / "a.tif", fine()[:, :5], x0=FINE_X0, y0=FINE_Y0, step=1.0)
        args[args.index("--crest-dem") + 1] = str(folder)
        out = made(tmp_path, *args)
        text = (out / RECORD).read_text()
        assert sha(folder / "a.tif") in text and sha(folder / "b.tif") in text

    @pytest.mark.parametrize(
        ("x", "y", "says"),
        [
            (65, 65, ("--crest", "lake")),  # in F2's cell: a crest is land (M12)
            (155, 105, ("--crest-dem", "cover")),  # past the finer model
            (130, 105, ("--crest", "edge")),  # on a cell edge
            (405, 105, ("--crest", "no tile")),  # on no tile
        ],
    )
    def test_a_point_is_refused_naming_it(
        self, tmp_path: Path, x: float, y: float, says: tuple[str, ...]
    ) -> None:
        names_point(refused(tmp_path, *crest_args(tmp_path, (x, y)), says=says), x, y)

    def test_a_point_in_a_lake_cell_the_finer_model_covers_is_refused(self, tmp_path: Path) -> None:
        # M12: a lake over node (125, 105), inside the finer model, so only the
        # lake-cell refusal stops the point; accepted, the run would succeed.
        args = crest_args(tmp_path, (125, 105))
        write_features(
            tmp_path / "lakes.geojson", [feature(F2), feature(shapely.box(112, 92, 138, 118))]
        )
        output = refused(tmp_path, *args, says=("--crest", "lake"))
        names_point(output, 125, 105)
        assert "--crest-dem" not in output

    def test_crest_without_crest_dem(self, tmp_path: Path) -> None:
        args = crest_args(tmp_path, (125, 105))
        refused(tmp_path, *args[: args.index("--crest-dem")], says=("--crest", "--crest-dem"))

    def test_crest_dem_without_crest(self, tmp_path: Path) -> None:
        args = list(crest_args(tmp_path, (125, 105)))
        i = args.index("--crest")
        del args[i : i + 2]
        refused(tmp_path, *args, says=("--crest", "--crest-dem"))

    def test_a_crest_dem_in_another_crs(self, tmp_path: Path) -> None:
        refused(tmp_path, *crest_args(tmp_path, (125, 105), fine_epsg=25832),
                says=("--crest-dem", "CRS"))  # fmt: skip

    def test_a_crest_that_is_not_a_point(self, tmp_path: Path) -> None:
        args = crest_args(tmp_path, (125, 105))
        write_features(
            tmp_path / "crest.geojson", [feature(shapely.LineString([(125, 105), (135, 105)]))]
        )
        refused(tmp_path, *args, says=("--crest", "point"))

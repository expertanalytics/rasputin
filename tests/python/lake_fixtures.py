"""The fixtures of the level-lakes suites: the 40 x 40 grid, the lakes F1-F3,
F4b and F6's finer model, the folders F7-F9, the files the command reads, and
the module under test, imported late so each test fails on its own while it
is missing.

`docs/increments/234-level-lakes.md` (private repository), section 9 and
rounds 4-7. The grid: 40 x 40 nodes 10 m apart, node (r, c) at x = 5 + 10 c,
y = 395 - 10 r, EPSG:25833, z = 100 + 0.01 x + 0.002 y as float32 (a gentle
tilt, so no two cells are equal). The figures were measured before any code
by the design's probes (`234-probes/fixtures.txt`, `crest_fixture.txt`,
`folder_fixture.txt`), from a reference copy of the rule, not from the code
under test.
"""

from __future__ import annotations

import importlib
import json
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt
import shapely
from shapely.geometry.base import BaseGeometry

from tin_engine.io.geotiff_write import encode_geotiff
from tin_engine.io.models import DemTile, RasterMeta, TileFootprint

F32 = npt.NDArray[np.float32]
N, STEP, X0, Y0, EPSG = 40, 10.0, 5.0, 395.0, 25833
UTM33 = "urn:ogc:def:crs:EPSG::25833"
X, Y = np.meshgrid(X0 + STEP * np.arange(N), Y0 - STEP * np.arange(N))

#: F1: a square lake; F2: a lake no node lies 15 m inside; F3's island.
F1 = shapely.box(100, 100, 300, 300)
F2 = shapely.box(52, 52, 78, 78)
ISLAND = shapely.box(180, 180, 220, 220)
F3 = shapely.Polygon(F1.exterior.coords, [ISLAND.exterior.coords])

#: F1's level (float32), and the rule's mutants' (section 9, test 1).
F1_LEVEL = float(np.float32(102.41))
F1_MEAN = 102.7125
F1_ALL_CELLS = float(np.float32(102.88))
F2_LEVEL = float(np.float32(100.78))


def lake_levels() -> Any:
    """`tin_engine.lake_levels`, imported when a test runs."""
    return importlib.import_module("tin_engine.lake_levels")


def meta(
    rows: int = N, cols: int = N, x0: float = X0, y0: float = Y0, step: float = STEP,
    epsg: int = EPSG, nodata: float | None = None,
) -> RasterMeta:  # fmt: skip
    return RasterMeta(
        x_min=x0, y_max=y0, delta_x=step, delta_y=step, cols=cols, rows=rows, epsg=epsg,
        nodata=nodata, nodata_source="absent" if nodata is None else "caller",
        pixel_is_area=False, vertical_unit_assumed=False,
    )  # fmt: skip


def tile(array: npt.ArrayLike, **kwargs: Any) -> DemTile:
    a = np.asarray(array)
    return DemTile(meta=meta(rows=a.shape[0], cols=a.shape[1], **kwargs), array=a)


def plane(x: npt.ArrayLike, y: npt.ArrayLike) -> F32:
    """The tilted plane at nodes (x, y), float32."""
    return (100 + 0.01 * np.asarray(x) + 0.002 * np.asarray(y)).astype(np.float32)


def base() -> F32:
    """The tilted plane on the grid, float32."""
    return plane(X, Y)


def inside(
    geometry: BaseGeometry, x: npt.ArrayLike = X, y: npt.ArrayLike = Y
) -> npt.NDArray[np.bool_]:
    return np.asarray(shapely.contains_xy(geometry, x, y))


def f1_at(x: npt.ArrayLike, y: npt.ArrayLike) -> F32:
    """F1's DEM at nodes (x, y): the plane, a 30 x 30 m hill of +20 m in the
    lake's middle, and a bank of +5 m on the lake's cells within 15 m of its
    outline. A function of position, so a tile on any lattice holds it."""
    x, y = np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    z = plane(x, y)
    z[(abs(x - 200) < 15) & (abs(y - 200) < 15)] += np.float32(20)
    z[inside(F1, x, y) & ~inside(F1.buffer(-15), x, y)] += np.float32(5)
    return z


def f1(hill: bool = True) -> F32:
    """F1's DEM on the grid (with `hill`, the hill and the bank)."""
    return f1_at(X, Y) if hill else base()


def f4b() -> npt.NDArray[np.float64]:
    """F4b: F1 as float64, its 256 nodes 15 m in 100.0 west of x = 200 and 100.1 east."""
    z = f1().astype(np.float64)
    inner = inside(F1.buffer(-15))
    z[inner] = np.where(X[inner] < 200, 100.0, 100.1)
    return z


def level(index: int, level_m: float | None, cells: int = 9, used: int = 9) -> Any:
    """A `LakeLevel` built by hand, for the functions that take levels."""
    rule = "none" if level_m is None else "all"
    return lake_levels().LakeLevel(
        index=index, level_m=level_m, cells=cells, cells_used=used, rule=rule, spread_m=0.0
    )


def node(x: float, y: float) -> tuple[int, int]:
    """The (row, col) of the grid's node at (x, y)."""
    return round((Y0 - y) / STEP), round((x - X0) / STEP)


# ---------------------------------------------------------------- F6: the finer model


def fine() -> F32:
    """F6's finer model: 1 m nodes at x 100.5-149.5, y 119.5-90.5 (50 x 30),
    the plane, a spike of 103.0 at (128.5, 101.5) in node (125, 105)'s cell,
    one of 110.0 at (130.5, 105.5) in node (135, 105)'s, and 1 m off every
    node with x >= 140."""
    fx, fy = np.meshgrid(np.arange(100.5, 150, 1.0), np.arange(119.5, 90, -1.0))
    z = plane(fx, fy)
    z[(fx == 128.5) & (fy == 101.5)] = np.float32(103.0)
    z[(fx == 130.5) & (fy == 105.5)] = np.float32(110.0)
    z[fx >= 140] -= np.float32(1.0)
    return z


FINE_X0, FINE_Y0 = 100.5, 119.5


def fine_tile(**kwargs: Any) -> DemTile:
    return tile(fine(), x0=FINE_X0, y0=FINE_Y0, step=1.0, **kwargs)


# ---------------------------------------------------------------- F7-F9: folders of tiles
#
# F7: tile `a` = the grid's columns 0-24 (x 5-245), tile `b` = columns 20-39
# (x 205-395), all rows; `b` holds F1 - 1.0 (float32) on its overlap columns
# 20-24, F1 elsewhere. F8: `a` as in F7; tile `c` on the half-cell lattice,
# nodes x = 200 + 10 k (k 0-19), F1's formula at its own nodes. F9: F7 with a
# finer model of 1 m nodes over x 200.5-249.5, y 40.5-69.5, the plane, a
# spike of 103.0 at (224.5, 55.5); its crest point (225, 55).


class Piece:
    """One tile of a fixture folder: its name, first node, and heights."""

    def __init__(self, name: str, x0: float, z: F32, y0: float = Y0) -> None:
        self.name, self.x0, self.y0, self.z = name, x0, y0, np.asarray(z, dtype=np.float32)

    @property
    def meta(self) -> RasterMeta:
        rows, cols = self.z.shape
        return meta(rows=rows, cols=cols, x0=self.x0, y0=self.y0)

    @property
    def xy(self) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        rows, cols = self.z.shape
        return np.meshgrid(self.x0 + STEP * np.arange(cols), self.y0 - STEP * np.arange(rows))

    def tile(self) -> DemTile:
        return DemTile(meta=self.meta, array=self.z)

    def footprint(self) -> TileFootprint:
        return TileFootprint(name=self.name, meta=self.meta)


def f7_a(name: str = "a.tif") -> Piece:
    return Piece(name, X0, f1()[:, :25])


def f7_b(name: str = "b.tif") -> Piece:
    z = f1()[:, 20:].copy()
    z[:, :5] -= np.float32(1.0)
    return Piece(name, 205.0, z)


def f8_c(name: str = "c.tif") -> Piece:
    x, y = np.meshgrid(200.0 + STEP * np.arange(20), Y0 - STEP * np.arange(N))
    return Piece(name, 200.0, f1_at(x, y))


#: Section R4.11 and rounds 5-7 (`folder_fixture.txt`).
F7_LEVEL = 102.19999694824219
F7_A_ALONE = 102.25
F8_LEVEL = 102.4800033569336

F9_X0, F9_Y0 = 200.5, 69.5


def f9_fine() -> F32:
    fx, fy = np.meshgrid(F9_X0 + np.arange(50), F9_Y0 - np.arange(30))
    z = plane(fx, fy)
    z[(fx == 224.5) & (fy == 55.5)] = np.float32(103.0)
    return z


# ---------------------------------------------------------------- files


def write_dem(
    path: Path, grid: npt.ArrayLike, x0: float = X0, y0: float = Y0, step: float = STEP,
    epsg: int = EPSG,
) -> Path:  # fmt: skip
    path.write_bytes(encode_geotiff(grid, x0, y0, step, epsg))
    return path


def write_folder(folder: Path, *pieces: Piece) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    for p in pieces:
        write_dem(folder / p.name, p.z, x0=p.x0, y0=p.y0)
    return folder


def feature(geometry: BaseGeometry, **properties: Any) -> dict[str, Any]:
    return {
        "type": "Feature",
        "geometry": shapely.geometry.mapping(geometry),
        "properties": properties,
    }


def write_features(path: Path, features: Sequence[dict[str, Any]], crs: str | None = UTM33) -> Path:
    doc: dict[str, Any] = {"type": "FeatureCollection", "features": list(features)}
    if crs is not None:
        doc["crs"] = {"type": "name", "properties": {"name": crs}}
    path.write_text(json.dumps(doc))
    return path


def dicts_with(doc: Any, keys: set[str]) -> Iterator[dict[str, Any]]:
    """Every object in the JSON `doc`, at any depth, that holds all of `keys`."""
    if isinstance(doc, dict):
        if keys <= doc.keys():
            yield doc
        for value in doc.values():
            yield from dicts_with(value, keys)
    elif isinstance(doc, list):
        for value in doc:
            yield from dicts_with(value, keys)


def lake_rows(doc: Any) -> list[dict[str, Any]]:
    """The record's lake table (`columns`, then `rows`) as one dict per lake."""
    (table,) = [t for t in dicts_with(doc, {"columns", "rows"}) if "level_m" in t["columns"]]
    return [dict(zip(table["columns"], row, strict=True)) for row in table["rows"]]

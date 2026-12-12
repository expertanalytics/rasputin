"""`rasputin catchment --current FILE`: the node-exact outline, and today's command without it.

`docs/increments/219-edge-divide.md` (private repository), sections 3.3 and
5, invariants 4 and 5, and section 8, tests 4 (invariant-critical, mutation
target M8) and 7.

The fixture is fixture G (section 2.7) inside a frame of 10 nodes at 0 m on
every side: 100 x 140 nodes 10 m apart, node (0, 0) at (-100, 890) in
EPSG:25833, heights float32, written as a GeoTIFF by the core's
`encode_geotiff`; the lake the box E 195-1,005, N -5-45 around G's seed nodes
(405 nodes), the seed point (600, 20). Its routing catchment M is 3,425 nodes,
inside the window. Measured before any code (`219-probes/test4_cmd.txt`): at
`--outline-tolerance 20` today's command writes 14 vertices holding 3,419
nodes, 22 A and 28 B against M, with nine record keys; with that outline as
`--current`, the node set is 3,397 nodes (22 out, none in) and its outline 26
vertices after one pass.

Choices beyond the design (listed in the handback): `--current` reads the
command's own output format (a GeoJSON polygon in the DEM's CRS); the record
is the Feature's properties; `nearest_node_m` is the nearest window node's
distance to the written outline, metres.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import shapely

from cli_helpers import invoke, ran
from tin_engine.catchment_core import reduce_ring, upstream
from tin_engine.io.geotiff_write import encode_geotiff
from tin_engine.io.models import DemTile, RasterMeta
from tin_engine.outline import trace

ROWS, COLS, DX, F = 80, 120, 10.0, 10
X0, Y0 = -F * DX, (ROWS - 1 + F) * DX
SEED = (600.0, 20.0)
LAKE = (195.0, -5.0, 1005.0, 45.0)
TODAY_KEYS = {
    "fine_area_m2", "fine_vertices", "nodes", "outline_tolerance_m", "reduced_area_m2",
    "reduced_vertices", "seed", "seed_crs", "windows",
}  # fmt: skip
NEW_KEYS = {
    "node_exact", "nodes_on_wrong_side", "nearest_node_m", "reduce_passes", "keep_points",
    "pinch_nodes", "nodes_moved_in", "nodes_moved_out", "nodes_lost",
}  # fmt: skip


def heights() -> np.ndarray[Any, np.dtype[np.float32]]:
    r, c = np.mgrid[0:ROWS, 0:COLS]
    x, y = c * DX, (ROWS - 1 - r) * DX
    z = 200 - 0.2 * np.abs(y - (400 + 30 * np.sin(2 * np.pi * x / 170))) + 0.01 * x
    framed = np.zeros((ROWS + 2 * F, COLS + 2 * F))
    framed[F:-F, F:-F] = z
    return framed.astype(np.float32)


@pytest.fixture(scope="module")
def g(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    where = tmp_path_factory.mktemp("g219")
    z = heights()
    (where / "g.tif").write_bytes(encode_geotiff(z, X0, Y0, DX, 25833))
    lake = shapely.box(*LAKE)
    (where / "lake.geojson").write_text(json.dumps({
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::25833"}},
        "features": [{"type": "Feature", "properties": {},
                      "geometry": shapely.geometry.mapping(lake)}]}), encoding="utf-8")  # fmt: skip
    rows, cols = z.shape
    r, c = np.mgrid[0:rows, 0:cols]
    xy = np.column_stack([(X0 + c * DX).ravel(), (Y0 - r * DX).ravel()])
    meta = RasterMeta(x_min=X0, y_max=Y0, delta_x=DX, delta_y=DX, cols=cols, rows=rows,
                      epsg=25833, nodata=None, nodata_source="absent", pixel_is_area=False,
                      vertical_unit_assumed=True)  # fmt: skip
    seed = shapely.contains_xy(lake, xy[:, 0], xy[:, 1]).reshape(rows, cols)
    tile = DemTile(meta=meta, array=np.ascontiguousarray(z.astype(np.float64)))
    m = np.asarray(upstream(tile, seed.astype(np.uint8)).mask).reshape(rows, cols).astype(bool)
    return {"where": where, "xy": xy, "m": m, "shape": (rows, cols)}


def command(g: dict[str, Any], out: Path, *more: str) -> list[str]:
    w = g["where"]
    return ["--out", str(out), "--dem", str(w / "g.tif"), "--seed", *map(str, SEED),
            "--seed-crs", "EPSG:25833", "--lakes", str(w / "lake.geojson"),
            "--outline-tolerance", "20", *more]  # fmt: skip


def feature(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert len(data["features"]) == 1
    f: dict[str, Any] = data["features"][0]
    return f


def held(polygon: Any, g: dict[str, Any]) -> np.ndarray[Any, np.dtype[np.bool_]]:
    xy = g["xy"]
    inside: np.ndarray[Any, np.dtype[np.bool_]] = shapely.contains_xy(
        polygon, xy[:, 0], xy[:, 1]).reshape(g["shape"])  # fmt: skip
    return inside


@pytest.fixture(scope="module")
def today(g: dict[str, Any]) -> dict[str, Any]:
    out = g["where"] / "today.geojson"
    ran("catchment", *command(g, out))
    return feature(out) | {"path": out}


@pytest.fixture(scope="module")
def exact(g: dict[str, Any], today: dict[str, Any]) -> dict[str, Any]:
    out = g["where"] / "exact.geojson"
    ran("catchment", *command(g, out, "--current", str(today["path"])))
    return feature(out)


def same_cycle(a: np.ndarray[Any, Any], b: np.ndarray[Any, Any]) -> bool:
    return len(a) == len(b) and any(np.array_equal(np.roll(a, s, axis=0), b) for s in range(len(a)))


class TestOffUnlessAskedFor:
    """Test 4: without --current the command is today's."""

    def test_the_fixture_s_routing_catchment(self, g: dict[str, Any]) -> None:
        assert int(g["m"].sum()) == 3425

    def test_fourteen_vertices_holding_3419_nodes_22_a_and_28_b(
        self, g: dict[str, Any], today: dict[str, Any]
    ) -> None:
        polygon = shapely.geometry.shape(today["geometry"])
        assert len(polygon.exterior.coords) - 1 == 14
        inside, m = held(polygon, g), g["m"]
        assert int(inside.sum()) == 3419
        assert int((inside & ~m).sum()) == 22 and int((~inside & m).sum()) == 28

    def test_the_record_keys_are_exactly_today_s_nine(self, today: dict[str, Any]) -> None:
        assert set(today["properties"]) == TODAY_KEYS

    def test_the_ring_is_reduce_ring_with_the_seed_and_no_clearance(
        self, g: dict[str, Any], today: dict[str, Any]
    ) -> None:
        # The command's fine ring is M's (one window, holes none), in metres
        # from its lower-left corner, as the command reduces it.
        rg = max(trace(g["m"]), key=len)
        fine = np.column_stack([X0 + rg[:, 1] * DX, Y0 - rg[:, 0] * DX])
        o = fine.min(axis=0)
        want = np.asarray(reduce_ring(fine - o, 20.0, np.array([SEED]) - o).ring) + o
        got = np.asarray(shapely.geometry.shape(today["geometry"]).exterior.coords)[:-1]
        assert same_cycle(got, want) or same_cycle(got[::-1], want)

    def test_there_is_no_node_exact_flag(self, g: dict[str, Any]) -> None:
        code, output = invoke("catchment", *command(g, g["where"] / "x.geojson", "--node-exact"))
        assert code == 2
        assert "No such option" in output and "--node-exact" in output
        assert not (g["where"] / "x.geojson").exists()


class TestNodeExactWithCurrent:
    """Test 7: --current today's 14-vertex outline."""

    def test_the_record(self, exact: dict[str, Any]) -> None:
        p = exact["properties"]
        assert set(p) == TODAY_KEYS | NEW_KEYS
        assert p["node_exact"] is True
        counts = ("nodes_on_wrong_side", "nodes_moved_in", "nodes_moved_out", "nodes_lost",
                  "pinch_nodes", "reduce_passes")  # fmt: skip
        assert [p[k] for k in counts] == [0, 0, 22, 0, 0, 1]
        assert all(p[k] is not None for k in NEW_KEYS)
        assert isinstance(p["keep_points"], int) and p["keep_points"] > 0
        assert p["nearest_node_m"] >= 1e-3

    def test_twenty_six_vertices_holding_the_3397_nodes(
        self, g: dict[str, Any], today: dict[str, Any], exact: dict[str, Any]
    ) -> None:
        polygon = shapely.geometry.shape(exact["geometry"])
        assert len(polygon.exterior.coords) - 1 == 26
        inside = held(polygon, g)
        assert int(inside.sum()) == 3397
        before = held(shapely.geometry.shape(today["geometry"]), g)
        assert not (inside & ~before).any()  # nothing outside comes in
        assert not (inside & ~g["m"]).any()  # every node held drains to the lake
        dist = shapely.distance(polygon.exterior, shapely.points(g["xy"]))
        assert float(dist.min()) >= 1e-3
        assert exact["properties"]["nearest_node_m"] == pytest.approx(float(dist.min()), rel=1e-9)

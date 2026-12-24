"""`io.geotiff_write.encode_geotiff`, read back by the core's own reader.

`docs/increments/51-plugin-seam.md`, *3.1 Public tests of the seam*, T9. The
encoder stays public while the suites that exercised it move out, so this
round trip is what keeps it covered.
"""

from __future__ import annotations

import hashlib
import io

import numpy as np
import numpy.typing as npt
import pytest
import tifffile

from geotiff_fixtures import needs_codecs
from tin_engine.io.geotiff import decode_dem
from tin_engine.io.geotiff_write import encode_geotiff


def test_a_float32_grid_reads_back_with_its_origin_step_and_crs() -> None:
    # 4 x 5, distinct values that float32 holds exactly, one negative.
    grid = (np.arange(20, dtype=np.float32).reshape(4, 5) * 1.5 - 3.0).astype(np.float32)
    x0, y0 = 500_000.0, 6_800_000.0  # a UTM 33N easting and northing in Norway
    tile = decode_dem(io.BytesIO(encode_geotiff(grid, x0, y0, 10.0, 25833)))
    assert tile.array.dtype == np.float32
    np.testing.assert_array_equal(tile.array, grid)
    meta = tile.meta
    assert (meta.rows, meta.cols) == (4, 5)
    assert (meta.x_min, meta.y_max) == (x0, y0)
    assert (meta.delta_x, meta.delta_y) == (10.0, 10.0)
    assert (meta.epsg, meta.crs, meta.geographic) == (25833, "EPSG:25833", False)
    assert meta.pixel_is_area is False


# --------------------------- 234: `nodata`, `tile` and `compress` (test 10, invariant 7)
#
# `docs/increments/234-level-lakes.md` (private repository), section 9, test
# 10, and R4.2: with no new argument the encoder writes today's bytes; with
# `tile`, `nodata` and `compress` the core's reader reads the grid back
# equal. "Today's bytes" are those of `_encode_a0eb1adf`, the encoder copied
# verbatim from public master `a0eb1adf`, run on the tifffile installed, so
# the byte test runs on every tifffile version; the digest checks the copy
# itself on the versions it was recorded with.

#: SHA-256 of `encode_geotiff(_GRID_3X4, 500_000, 6_800_000, 10, 25833)` at `a0eb1adf`, by tifffile.
_TODAY = {
    "2026.11.26": "17af3a294c928c73d58de76e9ffe754c4a3c6b327435be952e409122f16605d6",
    "2026.12.12": "17af3a294c928c73d58de76e9ffe754c4a3c6b327435be952e409122f16605d6",
}
_GRID_3X4 = np.arange(12, dtype=np.float32).reshape(3, 4) * np.float32(1.25) - np.float32(2.0)


def _encode_a0eb1adf(grid: npt.ArrayLike, x0: float, y0: float, step: float, epsg: int) -> bytes:
    """`encode_geotiff` as it stood at `a0eb1adf`, verbatim but for the tag constants inlined."""
    keys = [1, 1, 0, 3, 1024, 0, 1, 1, 1025, 0, 1, 2, 3072, 0, 1, epsg]
    tags = [
        (33922, "d", 6, (0.0, 0.0, 0.0, x0, y0, 0.0), True),
        (33550, "d", 3, (step, step, 0.0), True),
        (34735, "H", len(keys), keys, True),
    ]
    stream = io.BytesIO()
    with tifffile.TiffWriter(stream) as writer:
        writer.write(np.asarray(grid, dtype=np.float32), extratags=tags)
    return stream.getvalue()


@pytest.mark.parametrize(
    ("grid", "x0", "y0", "step", "epsg"),
    [
        (_GRID_3X4, 500_000.0, 6_800_000.0, 10.0, 25833),
        (np.full((1, 1), np.nan, dtype=np.float32), 0.0, 0.0, 1.0, 32633),  # one node, NaN
        (np.arange(700, dtype=np.float64).reshape(20, 35) / 3, -12.5, 7.25, 2.5, 3035),  # float64
    ],
)
def test_with_no_new_argument_the_bytes_are_todays(
    grid: np.ndarray, x0: float, y0: float, step: float, epsg: int
) -> None:
    assert encode_geotiff(grid, x0, y0, step, epsg) == _encode_a0eb1adf(grid, x0, y0, step, epsg)


def test_the_copy_of_todays_encoder_is_todays() -> None:
    if tifffile.__version__ not in _TODAY:
        pytest.skip(f"a0eb1adf's digest recorded with tifffile {sorted(_TODAY)}")
    blob = _encode_a0eb1adf(_GRID_3X4, 500_000.0, 6_800_000.0, 10.0, 25833)
    assert hashlib.sha256(blob).hexdigest() == _TODAY[tifffile.__version__]


def test_the_new_arguments_default_to_todays_bytes() -> None:
    today = encode_geotiff(_GRID_3X4, 500_000.0, 6_800_000.0, 10.0, 25833)
    given = encode_geotiff(
        _GRID_3X4, 500_000.0, 6_800_000.0, 10.0, 25833, nodata=None, tile=None, compress=False
    )
    assert given == today


def _tiled_grid() -> np.ndarray:
    # 20 x 35: neither side a multiple of 16, so the last tiles are padded.
    grid = (np.arange(700, dtype=np.float32).reshape(20, 35) * np.float32(0.5)).astype(np.float32)
    grid[0, 0] = grid[7, 34] = grid[19, 17] = np.float32(-32767.0)
    return grid


def test_tiled_with_nodata_reads_back_equal() -> None:
    grid = _tiled_grid()
    blob = encode_geotiff(grid, 500_000.0, 6_800_000.0, 10.0, 25833, nodata=-32767.0, tile=16)
    with tifffile.TiffFile(io.BytesIO(blob)) as tif:
        page = tif.pages[0]
        assert page.is_tiled and (page.tilelength, page.tilewidth) == (16, 16)
        assert int(page.compression) == 1
        assert float(str(page.tags[42113].value).strip("\x00 ")) == -32767.0  # GDAL_NODATA
    tile = decode_dem(io.BytesIO(blob))
    np.testing.assert_array_equal(tile.array, grid)
    meta = tile.meta
    assert (meta.rows, meta.cols, meta.x_min, meta.y_max) == (20, 35, 500_000.0, 6_800_000.0)
    assert (meta.nodata, meta.nodata_source, meta.pixel_is_area) == (-32767.0, "tag", False)


def test_tiled_without_nodata_writes_no_nodata_tag() -> None:
    blob = encode_geotiff(_tiled_grid(), 500_000.0, 6_800_000.0, 10.0, 25833, tile=16)
    with tifffile.TiffFile(io.BytesIO(blob)) as tif:
        assert tif.pages[0].is_tiled and 42113 not in tif.pages[0].tags


@needs_codecs
def test_compressed_is_zlib_with_the_floating_point_predictor_and_reads_back_equal() -> None:
    # R4.2: the model's tiles, zlib (8) with predictor 3; NaN and the sentinel round-trip.
    grid = _tiled_grid()
    grid[3, 3] = np.float32(np.nan)
    blob = encode_geotiff(
        grid, 500_000.0, 6_800_000.0, 10.0, 25833, nodata=-32767.0, tile=16, compress=True
    )
    with tifffile.TiffFile(io.BytesIO(blob)) as tif:
        page = tif.pages[0]
        assert (int(page.compression), int(page.predictor)) == (8, 3)
        assert page.is_tiled and (page.tilelength, page.tilewidth) == (16, 16)
    tile = decode_dem(io.BytesIO(blob))
    np.testing.assert_array_equal(tile.array.view(np.uint32), grid.view(np.uint32))
    assert len(blob) < len(encode_geotiff(grid, 500_000.0, 6_800_000.0, 10.0, 25833, tile=16))

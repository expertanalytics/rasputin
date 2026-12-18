"""A GeoTIFF encoder for a height grid: array in, bytes out, through tifffile.

Point-registered (PixelIsPoint): node (0, 0), row 0 the northernmost, lies at
(x0, y0); float32, uncompressed and one strip unless asked otherwise. Pure: no
path, no file.
"""

from __future__ import annotations

import io
from importlib.metadata import PackageNotFoundError, version
from typing import Any

import numpy as np
import numpy.typing as npt
import tifffile

_TIEPOINT, _SCALE, _GEOKEYS, _NODATA = 33922, 33550, 34735, 42113


def can_compress() -> bool:
    """Whether tifffile's own encoder tables hold `compress`'s zlib and
    floating-point predictor (the predictor needs the `codecs` extra)."""
    tiff = tifffile.TIFF
    return (
        tifffile.PREDICTOR.FLOATINGPOINT in tiff.PREDICTORS
        and tifffile.COMPRESSION.ADOBE_DEFLATE in tiff.COMPRESSORS
    )


def codec_versions() -> dict[str, str | None]:
    """The installed tifffile and imagecodecs versions; None for one absent."""

    def of(name: str) -> str | None:
        try:
            return version(name)
        except PackageNotFoundError:
            return None

    return {"tifffile": of("tifffile"), "imagecodecs": of("imagecodecs")}


def encode_geotiff(
    grid: npt.ArrayLike, x0: float, y0: float, step: float, epsg: int, *,
    nodata: float | None = None, tile: int | None = None, compress: bool = False,
) -> bytes:  # fmt: skip
    """`grid` as a float32 GeoTIFF in the projected CRS `epsg`, nodes `step`
    apart; with `nodata`, that value in `GDAL_NODATA`; with `tile`, in square
    tiles of that side (a multiple of 16); with `compress`, zlib with the
    floating-point predictor (tifffile needs the `codecs` extra for it)."""
    # GeoKey directory: version 1.1.0, three keys: projected model, PixelIsPoint, the EPSG code.
    keys = [1, 1, 0, 3, 1024, 0, 1, 1, 1025, 0, 1, 2, 3072, 0, 1, epsg]
    tags: list[tuple[int, str, int, Any, bool]] = [
        (_TIEPOINT, "d", 6, (0.0, 0.0, 0.0, x0, y0, 0.0), True),
        (_SCALE, "d", 3, (step, step, 0.0), True),
        (_GEOKEYS, "H", len(keys), keys, True),
    ]
    if nodata is not None:
        tags.append((_NODATA, "s", 0, f"{nodata:.17g}", True))
    options: dict[str, Any] = {} if tile is None else {"tile": (tile, tile)}
    if compress:
        options.update(compression="zlib", predictor=3)
    stream = io.BytesIO()
    with tifffile.TiffWriter(stream) as writer:
        writer.write(np.asarray(grid, dtype=np.float32), extratags=tags, **options)
    return stream.getvalue()

"""`rasputin level-lakes` without the `codecs` extra: refused at the start.

`docs/increments/234-level-lakes.md` (private repository), the code review of
PR A at d0637c1b, blocking point 1: the command writes zlib with the
floating-point predictor, which tifffile writes only with `imagecodecs`; without
it the command read every tile, then died with a raw `KeyError` at the first
write. It must refuse before reading any tile, naming the extra and its install
line, exit 2, no traceback, nothing written.

This file does not skip when `imagecodecs` is installed: it makes it absent.
As `test_mcp_cli.py` does for the `mcp` extra, it plants `None` for the
package in `sys.modules`; as `test_stats.py` does, it does so in a fresh
interpreter before anything imports tifffile, because tifffile builds its codec
tables once, at import. So the child sees exactly a normal install without the
extra, whichever of the two (the package or tifffile's tables) the check reads.

The tiles are written uncompressed, readable without the extra. The garbage
tile is not a TIFF at all: a run that opened any tile's header before the check
would refuse on it, naming the tile, not the extra.

Choices beyond the design (in the handback): exit 2; the message holds
"codecs" and the install line `pip install 'rasputin[codecs]'` (either quote);
`--out` is not created.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from cli_helpers import plain, squashed
from lake_fixtures import F1, f7_a, f7_b, feature, write_features, write_folder

USAGE = 2

#: Run in the child: imagecodecs blocked first, then the command through
#: Typer's runner; prints the exit code, the exception's type and the output.
CHILD = """\
import json, sys
sys.modules["imagecodecs"] = None
from typer.testing import CliRunner
from tin_engine.cli import app
result = CliRunner(env={"NO_COLOR": "1", "TERM": "dumb", "COLUMNS": "200"}).invoke(
    app, sys.argv[1:]
)
print(json.dumps({
    "code": result.exit_code,
    "exception": type(result.exception).__name__ if result.exception else None,
    "codecs_loaded": "imagecodecs" in sys.modules and sys.modules["imagecodecs"] is not None,
    "output": result.output,
}))
"""


def run_without_codecs(*args: str) -> dict[str, object]:
    result = subprocess.run(
        [sys.executable, "-c", CHILD, *args], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, result.stderr
    doc: dict[str, object] = json.loads(result.stdout.splitlines()[-1])
    assert doc["codecs_loaded"] is False, doc
    return doc


@pytest.mark.parametrize("garbage", [False, True], ids=["healthy-tiles", "a-garbage-tile"])
def test_level_lakes_refuses_at_the_start_without_the_codecs_extra(
    tmp_path: Path, garbage: bool
) -> None:
    folder = write_folder(tmp_path / "tiles", f7_a(), f7_b())
    if garbage:
        (folder / "z.tif").write_bytes(b"not a tiff at all")
    lakes = write_features(tmp_path / "lakes.geojson", [feature(F1, vatnlnr=101, navn="F")])
    out = tmp_path / "out"
    doc = run_without_codecs(
        "level-lakes", "--dem", str(folder), "--lakes", str(lakes), "--out", str(out)
    )
    output = str(doc["output"])
    assert (doc["code"], doc["exception"]) == (USAGE, "SystemExit"), doc
    assert "Traceback" not in output and "KeyError" not in output, output
    assert "codecs" in plain(output), output
    assert re.search(r"pipinstall(['\"])rasputin\[codecs\]\1", squashed(output)), output
    assert "z.tif" not in output, output
    assert not out.exists(), sorted(p.name for p in out.iterdir())

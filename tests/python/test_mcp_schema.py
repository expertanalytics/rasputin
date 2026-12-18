"""Increment 37, T1 to T3: each tool's schema is derived from its Typer command.

`docs/increments/37-mcp-server.md`, sections 5, 6.3 and 9. `derive(app)`
reads the click parameters of every command and gives, per command, a tool
name, a Pydantic model (extra forbidden) and the way back to argv; the schema
is the model's JSON Schema. T1 and T2 use a toy app with no kernel behind it,
one parameter per row of section 5's type table; T3 derives the real app and
compares each schema with the command's own parameters at test time, so the
schema and the CLI cannot drift apart unnoticed.

Per-property ``title`` (Pydantic's, from the field name) is ignored in every
comparison: it carries nothing the name does not.
"""

from __future__ import annotations

import enum
import json
from pathlib import Path
from typing import Annotated, Any

import pytest

pytest.importorskip("mcp")

import typer
from pydantic import BaseModel, ValidationError

from mcp_driver import tool_names
from tin_engine.cli import app
from tin_engine.mcp import schema as mcp_schema

# ---------------------------------------------------------------- the toy app


class Mode(enum.StrEnum):
    fast = "fast"
    slow = "slow"


def toy_app() -> typer.Typer:
    """Two commands covering section 5's type table, and the server's own command."""
    toy = typer.Typer()

    @toy.command()
    def make_thing(
        name: Annotated[str, typer.Argument(help="What to make.")],
        count: Annotated[int, typer.Option("--count", help="How many.")] = 3,
        level: Annotated[int, typer.Option("--level", min=1, max=5, help="One to five.")] = 2,
        ratio: Annotated[float, typer.Option("--ratio", help="A share.")] = 0.5,
        binary: Annotated[bool, typer.Option("--binary/--ascii", help="Binary or text.")] = True,
        box: Annotated[
            tuple[float, float, float, float] | None,
            typer.Option("--box", help="XMIN YMIN XMAX YMAX."),
        ] = None,
        near: Annotated[tuple[Path, float] | None, typer.Option("--near", help="FILE N.")] = None,
        tag: Annotated[list[str] | None, typer.Option("--tag", help="Repeatable.")] = None,
        mode: Annotated[Mode, typer.Option("--mode", help="A choice.")] = Mode.fast,
        note: Annotated[str | None, typer.Option("--note", help="Optional text.")] = None,
        where: Annotated[Path, typer.Option("--where", help="A path.")] = Path("here"),
    ) -> None:
        """Make a thing.

        The second paragraph is not the description.
        """

    @toy.command()
    def plain() -> None:
        """No parameters at all."""

    @toy.command()
    def mcp() -> None:
        """The server's own command: not a tool."""

    return toy


NUMBER = {"type": "number"}
STRING = {"type": "string"}
#: Section 5's type table, one property per row, as JSON Schema without ``title``.
EXPECTED_PROPERTIES: dict[str, dict[str, Any]] = {
    "name": {**STRING, "description": "What to make."},
    "count": {"type": "integer", "default": 3, "description": "How many."},
    "level": {
        "type": "integer", "minimum": 1, "maximum": 5, "default": 2, "description": "One to five.",
    },
    "ratio": {**NUMBER, "default": 0.5, "description": "A share."},
    "binary": {"type": "boolean", "default": True, "description": "Binary or text."},
    "box": {
        "anyOf": [
            {"type": "array", "prefixItems": [NUMBER] * 4, "minItems": 4, "maxItems": 4},
            {"type": "null"},
        ],
        "default": None,
        "description": "XMIN YMIN XMAX YMAX.",
    },
    "near": {
        "anyOf": [
            {"type": "array", "prefixItems": [STRING, NUMBER], "minItems": 2, "maxItems": 2},
            {"type": "null"},
        ],
        "default": None,
        "description": "FILE N.",
    },
    "tag": {
        "anyOf": [{"type": "array", "items": STRING}, {"type": "null"}],
        "default": None,
        "description": "Repeatable.",
    },
    "mode": {
        "enum": ["fast", "slow"], "type": "string", "default": "fast", "description": "A choice.",
    },
    "note": {"anyOf": [STRING, {"type": "null"}], "default": None, "description": "Optional text."},
    "where": {**STRING, "default": "here", "description": "A path."},
}  # fmt: skip


def without_titles(properties: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {
        name: {k: v for k, v in prop.items() if k != "title"} for name, prop in properties.items()
    }


def derived(application: typer.Typer) -> dict[str, Any]:
    """`derive(app)` by tool name."""
    return {d.tool_name: d for d in mcp_schema.derive(application)}


def click_command(application: typer.Typer, tool_name: str) -> Any:
    return typer.main.get_command(application).commands[tool_name.replace("_", "-")]


def z_unit_refused(model: type[BaseModel], value: str | None) -> bool:
    """Whether validation names `z_unit`; the other fields are left out, so they may fail too."""
    try:
        model.model_validate({"z_unit": value})
    except ValidationError as error:
        return any(e["loc"] == ("z_unit",) for e in error.errors())
    return False


# ---------------------------------------------------------------- T1


class TestSchemaFromAToyApp:
    def test_one_tool_per_command_named_with_underscores_and_the_server_excluded(self) -> None:
        tools = derived(toy_app())
        assert list(tools) == ["make_thing", "plain"]
        assert tools["make_thing"].tool().name == "make_thing"

    def test_every_row_of_the_type_table(self) -> None:
        schema = derived(toy_app())["make_thing"].tool().input_schema
        assert schema["type"] == "object"
        assert "title" not in schema
        assert schema["additionalProperties"] is False
        assert schema["required"] == ["name"]
        assert without_titles(schema["properties"]) == EXPECTED_PROPERTIES

    def test_a_command_without_parameters(self) -> None:
        schema = derived(toy_app())["plain"].tool().input_schema
        assert schema["properties"] == {}
        assert schema.get("required", []) == []
        assert schema["additionalProperties"] is False

    def test_the_description_is_the_docstrings_first_paragraph(self) -> None:
        tools = derived(toy_app())
        assert tools["make_thing"].tool().description == "Make a thing."
        assert tools["plain"].tool().description == "No parameters at all."

    @pytest.mark.parametrize(
        "arguments",
        [
            pytest.param({}, id="missing required argument"),
            pytest.param({"name": "a", "box": [1.0, 2.0, 3.0]}, id="tuple of the wrong arity"),
            pytest.param({"name": "a", "count": "many"}, id="wrong type"),
            pytest.param({"name": "a", "bogus": 1}, id="unknown key"),
            pytest.param({"name": "a", "mode": "medium"}, id="outside the choice"),
            pytest.param({"name": "a", "level": 6}, id="above the range"),
        ],
    )
    def test_the_model_refuses_what_the_cli_would(self, arguments: dict[str, Any]) -> None:
        model = derived(toy_app())["make_thing"].model
        with pytest.raises(ValidationError):
            model.model_validate(arguments)


# ---------------------------------------------------------------- T2


class TestArgvRoundTrip:
    @pytest.mark.parametrize(
        ("arguments", "argv"),
        [
            pytest.param({"name": "a"}, ["make-thing", "--", "a"], id="only set keys appear"),
            pytest.param(
                {"name": "a", "binary": False},
                ["make-thing", "--ascii", "--", "a"],
                id="false flag",
            ),
            pytest.param(
                {"name": "a", "binary": True}, ["make-thing", "--binary", "--", "a"], id="true flag"
            ),
            pytest.param(
                {"name": "a", "box": [1.5, 2.5, 3.5, 4.5]},
                ["make-thing", "--box", "1.5", "2.5", "3.5", "4.5", "--", "a"],
                id="a tuple expands",
            ),
            pytest.param(
                {"name": "a", "near": ["lines.geojson", 2.5]},
                ["make-thing", "--near", "lines.geojson", "2.5", "--", "a"],
                id="a path-and-number tuple",
            ),
            pytest.param(
                {"name": "a", "tag": ["x", "y"]},
                ["make-thing", "--tag", "x", "--tag", "y", "--", "a"],
                id="a list repeats the option",
            ),
            pytest.param(
                {"mode": "slow", "count": 7, "name": "a"},
                ["make-thing", "--count", "7", "--mode", "slow", "--", "a"],
                id="the command's parameter order, not the caller's",
            ),
            pytest.param(
                {"name": "a", "where": "there/x.vtk"},
                ["make-thing", "--where", "there/x.vtk", "--", "a"],
                id="a path is passed as given",
            ),
        ],
    )
    def test_argv_is_the_command_line_the_arguments_mean(
        self, arguments: dict[str, Any], argv: list[str]
    ) -> None:
        tool = derived(toy_app())["make_thing"]
        assert tool.argv(tool.model.model_validate(arguments)) == argv

    def test_a_command_without_parameters_is_its_name(self) -> None:
        tool = derived(toy_app())["plain"]
        assert tool.argv(tool.model.model_validate({})) == ["plain"]


# ---------------------------------------------------- 72, R1 and R2: positionals after --


def positional_app() -> typer.Typer:
    """A flag and an option that a flag-like positional value could pose as, and the three
    shapes a positional can take: optional, two values, variadic."""
    toy = typer.Typer()

    @toy.command()
    def pos(
        first: Annotated[str | None, typer.Argument()] = None,
        pair: Annotated[tuple[str, str] | None, typer.Argument()] = None,
        rest: Annotated[list[str] | None, typer.Argument()] = None,
        refresh: Annotated[bool, typer.Option("--refresh")] = False,
        cache: Annotated[str | None, typer.Option("--cache")] = None,
    ) -> None:
        """Positionals of every shape."""

    @toy.command()
    def other() -> None:
        """Keeps `pos` a subcommand."""

    return toy


def parsed_back(tool: Any, arguments: dict[str, Any]) -> tuple[list[str], dict[str, Any]]:
    """The argv the arguments give, and what click itself parses that argv to."""
    argv: list[str] = tool.argv(tool.model.model_validate(arguments))
    context = tool.command.make_context(argv[0], argv[1:])
    return argv, context.params


class TestR1PositionalsAfterTheDelimiter:
    """`docs/increments/72-mcp-hardening.md`, section 1.1: options first, then ``--``, then
    the positional values, so a value that starts with ``-`` stays a value."""

    def test_a_flag_like_value_stays_the_positional_and_sets_no_flag(self) -> None:
        argv, params = parsed_back(
            derived(positional_app())["pos"], {"first": "--refresh", "refresh": False}
        )
        assert argv == ["pos", "--", "--refresh"]
        assert params["first"] == "--refresh"
        assert params["refresh"] is False

    def test_a_two_value_positional_stays_a_tuple_and_sets_no_option(self) -> None:
        argv, params = parsed_back(
            derived(positional_app())["pos"], {"first": "f", "pair": ["--cache", "x"]}
        )
        assert argv == ["pos", "--", "f", "--cache", "x"]
        assert params["pair"] == ("--cache", "x")
        assert params["cache"] is None

    def test_the_variadic_positional_is_a_list_of_strings_in_the_schema(self) -> None:
        rest = derived(positional_app())["pos"].tool().input_schema["properties"]["rest"]
        assert {"type": "array", "items": STRING} in rest["anyOf"], rest

    def test_each_item_of_a_variadic_positional_is_one_word(self) -> None:
        argv, params = parsed_back(
            derived(positional_app())["pos"],
            {"first": "f", "pair": ["p", "q"], "rest": ["-a", "b"]},
        )
        assert argv == ["pos", "--", "f", "p", "q", "-a", "b"]
        assert tuple(params["rest"]) == ("-a", "b")
        assert params["refresh"] is False and params["cache"] is None

    def test_options_come_first_then_the_delimiter_then_the_positionals(self) -> None:
        arguments = {
            "rest": ["--refresh"], "cache": "--x", "first": "-f", "refresh": True,
            "pair": ["--cache", "y"],
        }  # fmt: skip
        argv, params = parsed_back(derived(positional_app())["pos"], arguments)
        assert argv == [
            "pos", "--refresh", "--cache", "--x", "--", "-f", "--cache", "y", "--refresh",
        ]  # fmt: skip
        assert (params["first"], params["pair"], tuple(params["rest"])) == (
            "-f", ("--cache", "y"), ("--refresh",),
        )  # fmt: skip
        assert (params["refresh"], params["cache"]) == (True, "--x")

    def test_no_positional_set_no_delimiter(self) -> None:
        argv, params = parsed_back(derived(positional_app())["pos"], {"refresh": True})
        assert argv == ["pos", "--refresh"]
        assert params["refresh"] is True and params["first"] is None


#: The core app's positional of each command that has one, as the probe's
#: parameter scan found them, and the options a call must set beside it.
REAL_POSITIONALS = [
    pytest.param("fetch", "source", {}, id="fetch"),
    pytest.param("fetch_stations", "source", {"out_dir": "stations"}, id="fetch_stations"),
    pytest.param("palette", "name", {}, id="palette"),
    pytest.param("gml_to_gpkg", "source", {"out": "x.gpkg"}, id="gml_to_gpkg"),
]


class TestR2TheRealPositionals:
    @pytest.mark.parametrize(("name", "positional", "required"), REAL_POSITIONALS)
    def test_a_flag_like_value_is_the_positional_and_every_other_option_its_default(
        self, name: str, positional: str, required: dict[str, Any]
    ) -> None:
        tool = derived(app)[name]
        argv, params = parsed_back(tool, {positional: "--refresh", **required})
        assert argv[-2:] == ["--", "--refresh"], argv
        assert str(params[positional]) == "--refresh"  # Typer >= 0.29 parses a Path
        context = tool.command.make_context(argv[0], argv[1:])
        for param in tool.command.params:
            if param.param_type_name == "option" and param.name not in required:
                assert params[param.name] == param.get_default(context), (param.name, argv)

    def test_the_scan_finds_these_positionals_and_no_others(self) -> None:
        found = {
            (name, p.name)
            for name, d in derived(app).items()
            for p in d.command.params
            if p.param_type_name == "argument"
        }
        assert found == {(p.values[0], p.values[1]) for p in REAL_POSITIONALS}


# ---------------------------------------------------------------- T3

#: The ten commands an agent is offered, as tool names, in the order of
#: `rasputin --help` (`mcp` is the server). Their parameter
#: counts are not pinned: the test below holds each schema's properties equal
#: to the command's own click parameters, which implies the count, and a
#: pinned count would turn red on every merge that adds a CLI option without
#: saying anything about the schema.
TOOL_NAMES = [
    "mesh", "level_lakes", "palette", "catchment", "network_catchment", "station_catchments",
    "fetch", "fetch_stations", "sources", "gml_to_gpkg", "version",
]  # fmt: skip

#: Section 3's snapshots of five `mesh` properties, without ``title``.
MESH_SNAPSHOTS: dict[str, dict[str, Any]] = {
    "bbox": {
        "anyOf": [
            {"maxItems": 4, "minItems": 4, "prefixItems": [NUMBER] * 4, "type": "array"},
            {"type": "null"},
        ],
        "default": None,
    },
    "tolerance_near": {
        "anyOf": [
            {"maxItems": 2, "minItems": 2, "prefixItems": [STRING, NUMBER], "type": "array"},
            {"type": "null"},
        ],
        "default": None,
        "description": "Hold the mesh to N metres on these lines (.geojson, .gpkg or .gml). "
        "Needs --tolerance-ramp.",
    },
    "binary": {
        "default": True,
        "description": "Binary files, small and fast; --ascii writes text you can read.",
        "type": "boolean",
    },
    "snap_spacing": {
        "default": 0.001,
        "description": "Snap grid spacing for the noder, in the input's units.",
        "type": "number",
    },
}

RUN_RESULT_FIELDS = {
    "command",
    "exit_code",
    "seconds",
    "outputs",
    "stdout",
    "stderr",
    "record",
    "stats",
}


class TestTheRealApp:
    def test_the_seven_commands_in_the_clis_order(self) -> None:
        tools = derived(app)
        assert list(tools) == tool_names(app)
        assert list(tools) == TOOL_NAMES

    def test_no_drift_from_the_click_parameters(self) -> None:
        tools = derived(app)
        for name, d in tools.items():
            params = {p.name for p in click_command(app, name).params}
            assert set(d.tool().input_schema["properties"]) == params, name

    def test_mesh_requires_out_and_dem_and_matches_the_snapshots(self) -> None:
        schema = derived(app)["mesh"].tool().input_schema
        assert set(schema["required"]) == {"out", "dem"}
        assert schema["additionalProperties"] is False
        properties = without_titles(schema["properties"])
        bbox = properties["bbox"].pop("description")
        assert "snapped outward to the DEM's nodes" in bbox, bbox
        assert {k: properties[k] for k in MESH_SNAPSHOTS} == MESH_SNAPSHOTS

    @pytest.mark.parametrize("name", ["mesh", "fetch", "sources"])
    def test_every_bbox_names_its_crs(self, name: str) -> None:
        """`docs/increments/114-bbox-crs.md`, test 7: `bbox_crs` beside each
        `bbox`, optional in the schema (click knows no pairing), the pairing
        in both descriptions."""
        properties = without_titles(derived(app)[name].tool().input_schema["properties"])
        crs = properties["bbox_crs"]
        assert crs["anyOf"] == [STRING, {"type": "null"}], crs
        assert crs["default"] is None, crs
        said = " ".join(crs["description"].split())
        assert "Never assumed" in said and "Required with --bbox." in said, said
        assert "EPSG:4326 is longitude and latitude in degrees" in said, said
        assert "--bbox-crs" in properties["bbox"]["description"], properties["bbox"]

    def test_the_mesh_out_crs_no_longer_frames_the_bbox(self) -> None:
        properties = derived(app)["mesh"].tool().input_schema["properties"]
        said = " ".join(properties["out_crs"]["description"].split())
        assert "--bbox is then in this CRS" not in said, said

    def test_mesh_edges_and_out_edges_say_what_they_are(self) -> None:
        """`docs/increments/111-one-land-cover-map.md`, section 3: `--edges`
        (repeatable) says "which borders and lines the mesh must follow";
        `--out-edges` says "write the mesh's edges to this PLY". `features`
        is gone (its snapshot with it)."""
        properties = without_titles(derived(app)["mesh"].tool().input_schema["properties"])
        edges = properties["edges"]
        assert edges["anyOf"] == [{"items": STRING, "type": "array"}, {"type": "null"}], edges
        assert edges["default"] is None
        assert "which borders and lines the mesh must follow" in edges["description"].lower(), edges
        assert (
            "write the mesh's edges to this ply" in properties["out_edges"]["description"].lower()
        )
        assert "features" not in properties

    def test_an_integer_range_carries_its_minimum(self) -> None:
        connections = derived(app)["fetch"].tool().input_schema["properties"]["connections"]
        assert {k: connections[k] for k in ("type", "minimum", "default")} == {
            "type": "integer", "minimum": 1, "default": 8,
        }  # fmt: skip

    def test_t9_threads_and_memory_budget_derive_from_the_cli(self) -> None:
        """Increment 38, T9: the two options reach the `mesh`, `catchment` and
        `station_catchments` tools through the derived schema; `argv` puts
        them on the command line as the CLI's words. The `minimum: 0` bound
        is kept: a bound of zero is a bound (`schema.py` dropped every falsy
        bound before 38, the one `mcp/` line the increment changes)."""
        tools = derived(app)
        for name in ("mesh", "catchment", "station_catchments"):
            properties = tools[name].tool().input_schema["properties"]
            threads, budget = properties["threads"], properties["memory_budget"]
            assert threads["default"] is None, name
            assert {"type": "integer", "minimum": 0} in threads["anyOf"], name
            assert {"type": "null"} in threads["anyOf"], name
            assert budget["default"] is None and {"type": "string"} in budget["anyOf"], name
        mesh = tools["mesh"]
        with_threads = mesh.model.model_validate({"out": "x.vtk", "dem": ["d.tif"], "threads": 3})
        assert mesh.argv(with_threads)[-2:] == ["--threads", "3"]
        with_budget = mesh.model.model_validate(
            {"out": "x.vtk", "dem": ["d.tif"], "memory_budget": "8G"}
        )
        assert mesh.argv(with_budget)[-2:] == ["--memory-budget", "8G"]
        with pytest.raises(ValidationError):
            mesh.model.model_validate({"out": "x.vtk", "dem": ["d.tif"], "threads": -1})

    @pytest.mark.parametrize("name", ["mesh", "catchment", "station_catchments"])
    def test_z_unit_admits_the_three_spellings_and_null(self, name: str) -> None:
        """Increment 48, T3: the schema lists the spellings, and the model holds to them."""
        tool = derived(app)[name]
        branches = tool.tool().input_schema["properties"]["z_unit"].get("anyOf", [])
        strings = [b for b in branches if b.get("type") == "string"]
        listed = {v for b in strings for v in b.get("enum", [b.get("const")])}
        assert listed == {"m", "ft", "us-ft"}, branches
        assert {"type": "null"} in branches, branches
        assert [s for s in ("m", "ft", "us-ft", None) if z_unit_refused(tool.model, s)] == []
        assert all(z_unit_refused(tool.model, s) for s in ("furlong", "M", "us_ft"))

    def test_the_whole_tool_list_stays_small(self) -> None:
        # 25,395 bytes measured for the commands of `cli.app` with the triangle
        # budget's `--triangles`, `--max-triangles` and `--rms` (increment 104)
        # and `mesh --reservoirs` (increment 105; 16,575 at section 3). The bound
        # is about 20 % above the measure, rounded up to a thousand, as 20,000 was
        # above 16,575: room for help text to grow. `level-lakes` (increment 234)
        # brings 30,632 to 31,400 on @tester's scratch reference, whose help is
        # one short line per option; the real help is estimated at 900 bytes
        # more, and the bound is again about 20 % above, rounded up.
        size = sum(len(json.dumps(d.tool().input_schema)) for d in mcp_schema.derive(app))
        assert size < 39_000, size

    def test_descriptions_and_annotations(self) -> None:
        tools = {name: d.tool() for name, d in derived(app).items()}
        assert tools["version"].description == (
            "Print the installed rasputin version, then whether it is bounds-checked."
        )
        version = tools["version"].annotations
        assert version is not None
        assert (version.read_only_hint, version.idempotent_hint) == (True, True)
        listing = tools["sources"].annotations
        assert listing is not None
        assert (listing.read_only_hint, listing.idempotent_hint) == (True, True)
        assert listing.open_world_hint is False
        for name in ("fetch", "fetch_stations"):
            annotations = tools[name].annotations
            assert annotations is not None and annotations.open_world_hint is True, name
        for name, tool in tools.items():
            assert tool.annotations is not None and tool.annotations.destructive_hint is False, name

    def test_every_tool_declares_the_run_result_as_its_output(self) -> None:
        for d in mcp_schema.derive(app):
            output = d.tool().output_schema
            assert output is not None, d.tool_name
            assert set(output["properties"]) >= RUN_RESULT_FIELDS, d.tool_name


# ---------------------------------------------------------------- 57, T8b: output paths


def writing_app() -> typer.Typer:
    """One command per way a parameter can name an output path, and one that names none.

    `docs/increments/57-vector-sources.md`, section 4.6: a path parameter
    declared ``writable=True`` is an output path; `DerivedCommand.writes`
    returns the values the caller set on one, so the server can fence them.
    """
    toy = typer.Typer()

    @toy.command()
    def save(
        target: Annotated[Path, typer.Argument(writable=True, help="Positional output.")],
        out: Annotated[Path | None, typer.Option("--out", writable=True)] = None,
        many: Annotated[list[Path] | None, typer.Option("--many", writable=True)] = None,
        report: Annotated[
            Path | None, typer.Option("--report", writable=True, allow_dash=True)
        ] = None,
        dashless: Annotated[Path | None, typer.Option("--dashless", writable=True)] = None,
        kept: Annotated[Path, typer.Option("--kept", writable=True)] = Path("default.out"),
        read: Annotated[Path | None, typer.Option("--read")] = None,
        text: Annotated[str | None, typer.Option("--text")] = None,
    ) -> None:
        """Save things."""

    @toy.command()
    def other() -> None:
        """Writes nothing."""

    return toy


def writes_of(tool: Any, arguments: dict[str, Any]) -> list[tuple[str, str]]:
    result: list[tuple[str, str]] = tool.writes(tool.model.model_validate(arguments))
    return result


#: Section 4.6's table: every (tool, argument) whose path is an output. The list
#: is the test's, not the code's, so a newly marked or unmarked option is a
#: visible edit here.
WRITABLE = {
    ("mesh", "out"), ("mesh", "out_edges"), ("mesh", "stats"), ("mesh", "record_path"),
    ("level_lakes", "out"),
    ("palette", "out"),
    ("catchment", "out"),
    ("network_catchment", "out"),
    ("station_catchments", "out_dir"),
    ("fetch_stations", "out_dir"),
    ("fetch", "cache"),
    ("gml_to_gpkg", "out"),
}  # fmt: skip


class TestT8bWritesFromAToyApp:
    def test_each_set_output_value_in_the_clis_order(self) -> None:
        save = derived(writing_app())["save"]
        got = writes_of(save, {
            "target": "t.txt", "out": "o.vtk", "many": ["m1.ply", "m2.ply"],
            "report": "r.md", "dashless": "d.md", "kept": "k.out",
        })  # fmt: skip
        assert got == [
            ("target", "t.txt"), ("out", "o.vtk"), ("many", "m1.ply"), ("many", "m2.ply"),
            ("report", "r.md"), ("dashless", "d.md"), ("kept", "k.out"),
        ]  # fmt: skip

    def test_an_unset_output_with_a_default_is_its_default(self) -> None:
        # The child writes to the default when the caller leaves it unset, so
        # the default is an output; an unset one defaulting to None is not.
        save = derived(writing_app())["save"]
        assert writes_of(save, {"target": "t.txt"}) == [
            ("target", "t.txt"),
            ("kept", "default.out"),
        ]

    def test_a_dash_is_skipped_only_where_the_parameter_allows_one(self) -> None:
        save = derived(writing_app())["save"]
        got = writes_of(save, {"target": "t.txt", "report": "-", "dashless": "-"})
        assert got == [("target", "t.txt"), ("dashless", "-"), ("kept", "default.out")]

    def test_a_path_not_marked_writable_and_a_string_are_not_outputs(self) -> None:
        save = derived(writing_app())["save"]
        got = writes_of(save, {"target": "t.txt", "read": "in.tif", "text": "words"})
        assert got == [("target", "t.txt"), ("kept", "default.out")]

    def test_a_command_with_no_output_writes_nothing(self) -> None:
        assert writes_of(derived(writing_app())["other"], {}) == []


class TestT8bWritesOnTheRealApp:
    def test_the_writable_paths_are_section_4_6s_table(self) -> None:
        # Read the attribute, not the class: Typer ships its own click copy,
        # whose path type is no subclass of `click.Path`.
        marked = {
            (name, p.name)
            for name, d in derived(app).items()
            for p in d.command.params
            if getattr(mcp_schema._type(p), "writable", False)
        }
        assert marked == WRITABLE

    def test_the_marked_text_options_are_paths_that_allow_a_dash(self) -> None:
        mesh = click_command(app, "mesh")
        for name in ("stats", "record_path"):
            (param,) = [p for p in mesh.params if p.name == name]
            kind = mcp_schema._type(param)
            assert kind.writable and kind.allow_dash, name

    def test_no_tool_has_an_out_parent_argument(self) -> None:
        for name, d in derived(app).items():
            assert "out_parent" not in d.tool().input_schema["properties"], name

    def test_mesh_writes_skip_stats_dash_and_the_read_only_cache(self) -> None:
        mesh = derived(app)["mesh"]
        got = writes_of(mesh, {
            "out": "x.vtk", "dem": ["d.tif"], "stats": "-", "cache": "tiles",
            "out_edges": "e.ply", "record_path": "r.json",
        })  # fmt: skip
        assert sorted(got) == [("out", "x.vtk"), ("out_edges", "e.ply"), ("record_path", "r.json")]

    def test_fetch_cache_is_an_output(self) -> None:
        assert writes_of(derived(app)["fetch"], {"source": "s", "cache": "tiles"}) == [
            ("cache", "tiles")
        ]

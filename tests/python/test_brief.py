"""`tools/brief.py`: the fixed part of a brief (h9, tests 1 to 9).

Spec: `docs/increments/h9-spawn-briefs.md` §3.1, §3.1a, §3.2 and §3.3. The
script is run from the fixture's copy (`brief_fixtures.make_brief_repo`), from the
main checkout, with a temporary `HOME` holding the transcript and
`CLAUDE_CODE_SESSION_ID` set; linked worktrees A, B and C stand beside it. The
block's format is checked against `brief_fixtures`, which writes §3.2 a second
time from the design's text.

One in-process test (read-only is derived) loads the fixture's copy and calls
its `main(argv)`, so `WRITES` can be changed for the run; see the handback.
"""

from __future__ import annotations

import json
import re
from datetime import datetime
from pathlib import Path
from typing import Any

import pytest

from brief_fixtures import (
    BRIEF,
    COMMON,
    NEEDS_INCREMENT,
    PERSONAS,
    PHRASES,
    absorbed,
    assistant,
    collapsed,
    expected_hash,
    head_of,
    human,
    load_path,
    make_brief_repo,
    parse_block,
    run_brief,
    tool_result,
    write_transcript,
)
from harness_fixtures import REAL, add_worktree, git

# h17 §4b: a harness test; CI runs it in the `harness` job, not the product legs.
pytestmark = pytest.mark.harness

INCREMENT = "docs/increments/x.md"
STAMP = "2026-10-04T06:12:00.000Z"


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    root = make_brief_repo(tmp_path.resolve() / "repo")
    write(root, INCREMENT, "# x\n\nStatus: design.\n\nNothing to quote here.\n")
    return root


@pytest.fixture
def home(tmp_path: Path, repo: Path) -> Path:
    place = tmp_path.resolve() / "home"
    write_transcript(place, repo, [human("Go ahead with the red step.", STAMP)])
    return place


@pytest.fixture
def trees(tmp_path: Path, repo: Path) -> dict[str, Path]:
    """Worktrees A, B and C of the fixture, each on its own branch.

    Each gets its own uncommitted copy of INCREMENT, as the main checkout has:
    --increment is resolved against --worktree (§3.1, §12 point 1), so a tree
    without it would be refused for that reason before the rule a test names.
    """
    base = tmp_path.resolve()
    made = {name: add_worktree(repo, base / name, f"wt-{name.lower()}") for name in "ABC"}
    for tree in made.values():
        write(tree, INCREMENT, (repo / INCREMENT).read_text())
    return made


def write(repo: Path, relative: str, text: str) -> Path:
    path = repo / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def args_for(persona: str, repo: Path, *extra: str) -> list[str]:
    """The minimal valid arguments for `persona` in the main checkout."""
    base = [persona, "--worktree", str(repo), "--beside", "none"]
    if persona in NEEDS_INCREMENT:
        base += ["--increment", INCREMENT]
    return [*base, *extra]


def ok(repo: Path, home: Path, *args: str) -> str:
    result = run_brief(repo, home, *args)
    assert result.returncode == 0, f"exit {result.returncode}; stderr: {result.stderr}"
    return result.stdout


def refused(repo: Path, home: Path, *args: str, says: str) -> str:
    """Exit 2, no block, and `says` (the reason brief.py writes) in stderr.

    `says` is required: a refusal checked by exit code alone passes for any
    reason, including one raised before the rule the test names.
    """
    result = run_brief(repo, home, *args)
    assert result.returncode == 2, (
        f"exit {result.returncode}, not 2; stdout: {result.stdout}; stderr: {result.stderr}"
    )
    assert "<<<BRIEF" not in result.stdout, "a refusal printed a block"
    assert says in result.stderr, f"the refusal does not say {says!r}; stderr: {result.stderr}"
    return result.stderr


def line_starting(text: str, prefix: str) -> str:
    found = [line for line in text.splitlines() if line.startswith(prefix)]
    assert len(found) == 1, f"{len(found)} lines start with {prefix!r} in:\n{text}"
    return found[0]


# ---------------------------------------------------------------- 1. shape


@pytest.mark.parametrize("persona", PERSONAS)
def test_1_the_block_has_the_header_and_end_lines_with_one_hash(
    repo: Path, home: Path, persona: str
) -> None:
    block = parse_block(ok(repo, home, *args_for(persona, repo)))
    assert block.persona == persona
    assert block.end_hash == block.hash
    assert block.worktree == str(repo.resolve())
    assert Path(block.worktree).is_absolute()
    assert block.head == head_of(repo)


@pytest.mark.parametrize("persona", PERSONAS)
def test_1_the_hash_is_block_hash_over_the_body(repo: Path, home: Path, persona: str) -> None:
    block = parse_block(ok(repo, home, *args_for(persona, repo)))
    assert block.hash == expected_hash(persona, block.worktree, block.head, block.body)
    brief = load_path(repo / BRIEF, "h9_brief_hash")
    assert brief.block_hash(persona, block.worktree, block.head, block.body) == block.hash


def test_1_the_worktree_is_printed_absolute_and_resolved(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    roundabout = trees["A"] / ".." / trees["A"].name
    block = parse_block(ok(repo, home, "tester", "--worktree", str(roundabout),
                           "--beside", "none", "--increment", INCREMENT))  # fmt: skip
    assert block.worktree == str(trees["A"].resolve())
    assert block.head == head_of(trees["A"])


def test_1_two_runs_in_the_same_second_give_the_same_block(repo: Path, home: Path) -> None:
    """A read-only persona's: a writer's brief makes its note file (3.6), so the next is -2."""
    args = args_for("reviewer", repo)
    for _ in range(5):
        before = datetime.now().strftime("%H%M%S")
        first, second = ok(repo, home, *args), ok(repo, home, *args)
        if datetime.now().strftime("%H%M%S") == before:
            assert first == second
            return
    pytest.fail("could not run brief.py twice within one second in five tries")


# ---------------------------------------------------------------- 2. template


@pytest.mark.parametrize("persona", PERSONAS)
def test_2_the_block_holds_the_templates_phrases_filled_in(
    repo: Path, home: Path, persona: str
) -> None:
    body = collapsed(parse_block(ok(repo, home, *args_for(persona, repo))).body)
    for phrase in PHRASES:
        assert collapsed(phrase) in body, f"{phrase!r} missing"
    assert f".claude/agents/{persona}.md from disk" in body
    assert f"You are @{persona}." in body
    assert str(repo.resolve()) in body
    assert "$" not in body, "an unfilled template variable"
    note = re.search(  # h16 T3: <persona>-<worktree directory>-<HHMMSS>.md
        rf"{re.escape(str(repo.resolve()))}/\.claude/current-task/{persona}-repo-\d{{6}}\.md",
        body,
    )
    assert note is not None, "the note file is not in the block"
    if persona in NEEDS_INCREMENT:
        assert INCREMENT in body
    else:
        assert "none named" in body


def test_2_an_unknown_template_variable_is_an_error_not_a_blank(repo: Path, home: Path) -> None:
    template = repo / COMMON
    assert template.exists(), f"{COMMON} is missing from the copy"
    template.write_text(template.read_text() + "\nAlso $nonesuch here.\n")
    result = run_brief(repo, home, *args_for("tester", repo))
    assert result.returncode != 0
    assert "<<<BRIEF" not in result.stdout


# ---------------------------------------------------------------- 3. increment lines


def increment_text(body_matches: int, review: str | None) -> str:
    """Status line; `body_matches` matching body lines; an optional ## Review section."""
    lines = ["# Increment x", "", "Status: designed, round 2.", ""]
    words = ("invariant-critical", "mutation", "@perf", "acceptance run", "tools/bench.py")
    for i in range(body_matches):
        lines.append(f"Body line {i} names the {words[i % len(words)]} rule.")
    lines += ["", "An ordinary line.", "", "## Next section", "", "Plain text."]
    if review is not None:
        lines += ["", "## Review", "", review]
    return "\n".join(lines) + "\n"


REVIEW = (
    "**Round 1.** Verdict: CHANGES REQUESTED. The mutation round is missing.\n\n"
    "**Round 2.** Verdict: APPROVED. All closed."
)


def quoted(output: str) -> list[str]:
    return [line for line in output.splitlines() if re.match(r"^  \d+: ", line)]


def test_3_the_status_line_and_body_lines_are_quoted(repo: Path, home: Path) -> None:
    text = increment_text(2, REVIEW)
    write(repo, INCREMENT, text)
    output = ok(repo, home, *args_for("tester", repo))
    assert "Status: designed, round 2." in output
    numbered = {n + 1: line.strip() for n, line in enumerate(text.splitlines())}
    expected = [f"  {n}: {line}" for n, line in numbered.items() if line.startswith("Body line")]
    assert quoted(output) == expected  # the review's "mutation" line is not quoted
    assert "Review rounds" not in output  # reviews.jsonl names no branch
    assert f"From {INCREMENT}" in output


def test_3_at_most_eight_lines_then_a_count(repo: Path, home: Path) -> None:
    write(repo, INCREMENT, increment_text(10, REVIEW))
    output = ok(repo, home, *args_for("tester", repo))
    assert len(quoted(output)) == 8
    assert "  ... 2 more; read them in the file" in output.splitlines()


# ---------------------------------------------------------------- 4. increment required


@pytest.mark.parametrize("persona", NEEDS_INCREMENT)
def test_4_an_increment_is_required_for_tester_developer_reviewer(
    repo: Path, home: Path, persona: str
) -> None:
    refused(repo, home, persona, "--worktree", str(repo), "--beside", "none",
            says=f"@{persona} needs --increment")  # fmt: skip
    refused(repo, home, persona, "--worktree", str(repo), "--beside", "none",
            "--increment", "docs/increments/missing.md",
            says="--increment docs/increments/missing.md does not exist")  # fmt: skip


def test_4_architect_may_name_an_increment_that_does_not_exist_yet(repo: Path, home: Path) -> None:
    output = ok(repo, home, "architect", "--worktree", str(repo), "--beside", "none",
                "--increment", "docs/increments/new.md")  # fmt: skip
    assert "docs/increments/new.md (new: you create it)" in output


@pytest.mark.parametrize("persona", ["perf", "orchestrator"])
def test_4_perf_and_orchestrator_need_no_increment(repo: Path, home: Path, persona: str) -> None:
    output = ok(repo, home, persona, "--worktree", str(repo), "--beside", "none")
    assert not any(line.startswith("From ") for line in output.splitlines())


def test_4_an_unknown_persona_is_refused(repo: Path, home: Path) -> None:
    refused(repo, home, "general-purpose", "--worktree", str(repo), "--beside", "none",
            says="general-purpose is not a persona")  # fmt: skip


# ---------------------------------------------------------------- 5. worktree


def test_5_a_directory_that_is_not_a_checkout_is_refused(
    repo: Path, home: Path, tmp_path: Path
) -> None:
    plain = tmp_path / "plain"
    plain.mkdir()
    refused(repo, home, "tester", "--worktree", str(plain),
            "--beside", "none", "--increment", INCREMENT,
            says=f"{plain} is not the top of a checkout")  # fmt: skip


def test_5_a_subdirectory_of_a_checkout_is_refused(repo: Path, home: Path) -> None:
    """§3.1: `rev-parse --show-toplevel` must resolve to the path itself."""
    refused(repo, home, "tester", "--worktree", str(repo / "docs"), "--beside", "none",
            "--increment", INCREMENT,
            says=f"{repo / 'docs'} is not the top of a checkout")  # fmt: skip


def test_5_a_path_with_whitespace_is_refused(repo: Path, home: Path, tmp_path: Path) -> None:
    spaced = add_worktree(repo, tmp_path.resolve() / "a b", "wt-spaced")
    refused(repo, home, "tester", "--worktree", str(spaced), "--beside", "none",
            "--increment", INCREMENT, says="contains whitespace")  # fmt: skip


def test_5_the_main_checkout_is_accepted(repo: Path, home: Path) -> None:
    assert parse_block(ok(repo, home, *args_for("tester", repo))).worktree == str(repo.resolve())


# ---------------------------------------------------------------- 6. concurrency


def concurrency(output: str) -> str:
    """The Concurrency part, its lines joined (the generated text may wrap)."""
    lines = output.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("Concurrency:"))
    end = next(i for i, line in enumerate(lines[start:], start) if line.startswith("Write limit:"))
    return collapsed(" ".join(lines[start:end]))


def run_as(persona: str, worktree: Path, *beside: str, extra: tuple[str, ...] = ()) -> list[str]:
    args = [persona, "--worktree", str(worktree), "--increment", INCREMENT, *extra]
    for entry in beside:
        args += ["--beside", entry]
    return args


def test_6_beside_none_runs_alone(repo: Path, home: Path) -> None:
    assert concurrency(ok(repo, home, *args_for("tester", repo))) == "Concurrency: you run alone."


def test_6_beside_is_required(repo: Path, home: Path) -> None:
    refused(repo, home, "tester", "--worktree", str(repo), "--increment", INCREMENT,
            says="the following arguments are required: --beside")  # fmt: skip


def test_6_none_with_another_entry_is_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    refused(repo, home, *run_as("developer", trees["B"], "none", f"tester:{trees['A']}"),
            says="--beside none goes alone, not with other --beside entries")  # fmt: skip


@pytest.mark.parametrize(
    ("entry", "says"),
    [
        ("tester", "--beside tester: give <persona>:<worktree>"),
        ("tester:{missing}", "{missing} is not the top of a checkout"),
        ("nobody:{A}", "--beside nobody:{A}: give <persona>:<worktree>"),
    ],
)
def test_6_a_malformed_beside_entry_is_refused(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path, entry: str, says: str
) -> None:
    places = {"missing": tmp_path / "missing", "A": trees["A"]}
    text = entry.format(**places)
    refused(repo, home, *run_as("developer", trees["B"], text), says=says.format(**places))


def test_6_beside_one_writer_names_it_and_allows_a_build(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    line = concurrency(ok(repo, home, *run_as("developer", trees["B"], f"tester:{trees['A']}")))
    assert f"@tester (writer, in {trees['A'].resolve()})" in line
    assert "At most three writers run at once" in line
    assert "You may build C++ in this run." in line


def test_6_no_build_says_so(repo: Path, home: Path, trees: dict[str, Path]) -> None:
    args = run_as("developer", trees["B"], f"tester:{trees['A']}", extra=("--no-build",))
    line = concurrency(ok(repo, home, *args))
    assert "You may not build C++ in this run." in line
    assert "You may build" not in line


@pytest.mark.parametrize(
    ("persona", "where", "beside"),
    [
        ("reviewer", "C", ("tester:A", "developer:B")),
        ("developer", "B", ("tester:A", "reviewer:C")),
    ],
)
def test_6_a_read_only_persona_runs_beside_two_writers(
    repo: Path,
    home: Path,
    trees: dict[str, Path],
    persona: str,
    where: str,
    beside: tuple[str, ...],
) -> None:
    entries = [f"{e.split(':')[0]}:{trees[e.split(':')[1]]}" for e in beside]
    line = concurrency(ok(repo, home, *run_as(persona, trees[where], *entries)))
    if persona == "developer":
        assert f"@reviewer (read-only, in {trees['C'].resolve()})" in line
    else:
        assert f"@developer (writer, in {trees['B'].resolve()})" in line
    assert "read-only agents do not count toward the three" in line


def test_6_two_read_only_entries_beside_two_writers(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    args = run_as("developer", trees["B"], f"tester:{trees['A']}",
                  f"reviewer:{trees['C']}", f"reviewer:{d}")  # fmt: skip
    line = concurrency(ok(repo, home, *args))
    assert f"@reviewer (read-only, in {d.resolve()})" in line


# Ola's ruling of 2026-12-16: agents that only read and write, briefed with
# --no-build, may work beside a timed @perf run; areas.json records the flag,
# and an agent without that record counts as one that may build.

MAY_BUILD = "may build or run tests beside a timed @perf run"
LIGHT_ONLY = "no builds, test runs, model runs or other heavy computing"


@pytest.mark.parametrize("persona", ["tester", "reviewer"])
def test_6_rule_1_beside_a_timed_run_a_brief_needs_no_build(
    repo: Path, home: Path, trees: dict[str, Path], persona: str
) -> None:
    ok(repo, home, *run_as("perf", trees["A"], "none"))
    args = run_as(persona, trees["B"], f"perf:{trees['A']}")
    refused(repo, home, *args, says="add --no-build")
    line = concurrency(ok(repo, home, *args, "--no-build"))
    assert f"@perf (writer, timed run, in {trees['A'].resolve()})" in line, line
    assert LIGHT_ONLY in line, line
    assert "light reading, searching and writing are fine" in line, line
    assert "Hand back tests you write as not run" in line, line


@pytest.mark.parametrize("flags", [(), ("--no-build",)])
def test_6_a_timed_perf_runs_only_beside_agents_recorded_as_no_build(
    repo: Path, home: Path, trees: dict[str, Path], flags: tuple[str, ...]
) -> None:
    ok(repo, home, *run_as("developer", trees["A"], "none", extra=flags))
    for beside in (f"developer:{trees['A']}", "none"):  # none: the record still names it
        args = run_as("perf", trees["B"], beside)
        if flags:
            line = concurrency(ok(repo, home, *args))
            assert beside == "none" or "This run is timed" in line, line
        else:
            said = refused(repo, home, *args, says=MAY_BUILD)
            assert str(trees["A"].resolve()) in said, said


def test_6_an_agent_without_a_record_counts_as_one_that_may_build(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *run_as("reviewer", trees["C"], "none", extra=("--no-build",)))
    refused(repo, home, *run_as("perf", trees["B"], f"reviewer:{trees['C']}"), says=MAY_BUILD)


def test_6_no_build_alone_carries_the_limits_its_record_claims(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("developer", trees["A"], "none", extra=("--no-build",))
    assert LIGHT_ONLY in concurrency(ok(repo, home, *args))


def test_6_perfs_own_no_build_bars_no_model_runs(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    a, b = (("--area", f"docs/benchmarks/{name}") for name in "ab")
    args = run_as("perf", trees["A"], "none", extra=("--no-build", *a))
    line = concurrency(ok(repo, home, *args))
    assert "You may not build C++ in this run." in line, line
    assert "model runs" not in line, line
    args = run_as("perf", trees["B"], f"perf:{trees['A']}", extra=b)
    refused(repo, home, *args, says=MAY_BUILD)


def test_6_three_writers_stays_the_limit_beside_a_timed_run(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    args = run_as("architect", trees["C"], f"perf:{trees['A']}", f"tester:{trees['B']}",
                  f"developer:{d}", extra=("--no-build",))  # fmt: skip
    refused(repo, home, *args, says="at most three writers run at once")


def test_6_perf_alone_says_who_may_join_it(repo: Path, home: Path) -> None:
    output = ok(repo, home, "perf", "--worktree", str(repo), "--beside", "none")
    assert concurrency(output) == (
        "Concurrency: you run alone; only agents that just read and write may join a timed run."
    )


# Ola's rulings of 2026-10-27 and 2026-11-02 (perf.md §2): an untimed @perf
# run, marked by --untimed, counts as one writer within the writer limit.


def test_6_untimed_perf_runs_beside_one_writer(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("perf", trees["B"], f"developer:{trees['A']}", extra=("--untimed",))
    line = concurrency(ok(repo, home, *args))
    assert f"@developer (writer, in {trees['A'].resolve()})" in line, line
    assert "untimed" in line, line
    assert "This run is timed" not in line, line


def test_6_perf_beside_a_writer_without_untimed_is_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    refused(repo, home, *run_as("perf", trees["B"], f"developer:{trees['A']}"), says=MAY_BUILD)
    refused(repo, home, *run_as("perf", trees["B"], f"reviewer:{trees['C']}"),
            says="brief @perf with --untimed")  # fmt: skip


def test_6_untimed_perf_beside_three_writers_is_refused(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    args = run_as("perf", trees["C"], f"tester:{trees['A']}", f"developer:{trees['B']}",
                  f"architect:{d}", extra=("--untimed",))  # fmt: skip
    refused(repo, home, *args, says="at most three writers run at once")


# An untimed @perf run may also have read-only agents beside it; rule 4 (a
# read-only agent shares no writer's worktree, perf's included) still holds.


@pytest.mark.parametrize(
    ("persona", "where", "beside"),
    [
        ("perf", "B", ("developer:A", "reviewer:C")),
        ("reviewer", "C", ("perf:B", "developer:A")),
    ],
)
def test_6_untimed_perf_runs_beside_a_writer_and_a_reader(
    repo: Path,
    home: Path,
    trees: dict[str, Path],
    persona: str,
    where: str,
    beside: tuple[str, ...],
) -> None:
    entries = [f"{e.split(':')[0]}:{trees[e.split(':')[1]]}" for e in beside]
    if persona != "perf":  # the running @perf's own brief says it is untimed
        ok(repo, home, *run_as("perf", trees["B"], "none", extra=("--untimed",)))
    extra = ("--untimed",) if persona == "perf" else ()
    line = concurrency(ok(repo, home, *run_as(persona, trees[where], *entries, extra=extra)))
    assert f"@developer (writer, in {trees['A'].resolve()})" in line, line
    if persona == "perf":
        assert f"@reviewer (read-only, in {trees['C'].resolve()})" in line, line
        assert "This run is untimed." in line, line
    else:
        assert f"@perf (writer, untimed run, in {trees['B'].resolve()})" in line, line
    assert "This run is timed" not in line, line


# Stage timing: a running @perf marks each stage with `brief.py stage <worktree>
# timed|untimed`, recorded on its areas.json entry; a brief beside it reads the
# mark, and an entry without one counts as timed.


def stage(repo: Path, home: Path, tree: Path, mark: str) -> None:
    ok(repo, home, "stage", str(tree), mark)


def test_stage_a_running_perf_counts_as_timed_until_marked(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *run_as("perf", trees["B"], "none"))
    beside_perf = run_as("developer", trees["A"], f"perf:{trees['B']}")
    refused(repo, home, *beside_perf, says="add --no-build")
    stage(repo, home, trees["B"], "untimed")
    line = concurrency(ok(repo, home, *beside_perf))
    assert f"@perf (writer, untimed run, in {trees['B'].resolve()})" in line, line
    ok(repo, home, *beside_perf, "--no-build")
    stage(repo, home, trees["B"], "timed")
    refused(repo, home, *beside_perf, says="add --no-build")


@pytest.mark.parametrize("mark", ["untimed", "timed"])
def test_stage_a_target_in_another_repository_reads_the_perfs_mark(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path, mark: str
) -> None:
    """2026-12-10: the @perf's entry is in its own repository's areas.json, not
    the target's; an untimed mark lets the brief through, a timed one asks for --no-build."""
    other = tmp_path.resolve() / "other"
    other.mkdir()
    for step in (("init", "-q", "-b", "master"), ("commit", "-q", "--allow-empty", "-m", "root")):
        git(other, "-c", "user.email=t@example.invalid", "-c", "user.name=T", *step)
    ok(repo, home, *run_as("perf", trees["B"], "none", extra=(f"--{mark}",) * (mark == "untimed")))
    args = ["architect", "--worktree", str(other), "--beside", f"perf:{trees['B']}"]
    if mark == "timed":
        refused(repo, home, *args, says="add --no-build")
        ok(repo, home, *run_as("developer", trees["A"], f"perf:{trees['B']}",
                               extra=("--no-build",)))  # fmt: skip
        ok(repo, home, "perf", "--worktree", str(other), "--beside", f"developer:{trees['A']}")
    else:
        assert f"@perf (writer, untimed run, in {trees['B']})" in concurrency(ok(repo, home, *args))


def test_stage_untimed_is_claimed_only_by_perfs_own_brief(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("developer", trees["A"], f"perf:{trees['B']}", extra=("--untimed",))
    refused(repo, home, *args, says="--untimed marks a @perf brief")


def test_stage_without_a_running_perf_is_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    refused(repo, home, "stage", str(trees["B"]), "untimed", says="no running @perf in")
    ok(repo, home, *run_as("perf", trees["B"], "none"))
    refused(repo, home, "stage", str(trees["B"]), "later", says="timed|untimed")


def test_stage_timed_is_refused_while_an_agent_that_may_build_runs(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *run_as("perf", trees["B"], "none", extra=("--untimed",)))
    ok(repo, home, *run_as("developer", trees["A"], f"perf:{trees['B']}"))
    said = refused(repo, home, "stage", str(trees["B"]), "timed", says=MAY_BUILD)
    assert str(trees["A"].resolve()) in said, said
    stage(repo, home, trees["B"], "untimed")
    ok(repo, home, *run_as("developer", trees["A"], f"perf:{trees['B']}", extra=("--no-build",)))
    said = ok(repo, home, "stage", str(trees["B"]), "timed")
    assert "read-only agents and other repositories are not checked" in said, said


def test_6_untimed_perf_runs_beside_a_reader_alone(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("perf", trees["B"], f"reviewer:{trees['C']}", extra=("--untimed",))
    line = concurrency(ok(repo, home, *args))
    assert f"@reviewer (read-only, in {trees['C'].resolve()})" in line, line


def test_6_untimed_perf_reader_sharing_perfs_worktree_is_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("perf", trees["B"], f"developer:{trees['A']}", f"reviewer:{trees['B']}",
                  extra=("--untimed",))  # fmt: skip
    shared = trees["B"].resolve()
    refused(repo, home, *args, says=f"@reviewer is read-only and shares {shared} with a writer")


def test_6_untimed_perf_beside_three_writers_and_a_reader_is_refused(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    e = add_worktree(repo, tmp_path.resolve() / "E", "wt-e")
    args = run_as("perf", trees["C"], f"tester:{trees['A']}", f"developer:{trees['B']}",
                  f"architect:{d}", f"reviewer:{e}", extra=("--untimed",))  # fmt: skip
    refused(repo, home, *args, says="at most three writers run at once")


def test_6_three_writers_run_at_once(repo: Path, home: Path, trees: dict[str, Path]) -> None:
    args = run_as("architect", trees["C"], f"tester:{trees['A']}", f"developer:{trees['B']}")
    assert "At most three writers run at once" in concurrency(ok(repo, home, *args))


def test_6_rule_2_at_most_three_writers(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    args = run_as("architect", trees["C"], f"tester:{trees['A']}", f"developer:{trees['B']}",
                  f"orchestrator:{d}")  # fmt: skip
    refused(repo, home, *args, says="at most three writers run at once")


def test_6_rule_3_two_writers_in_one_worktree(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    refused(repo, home, *run_as("developer", trees["A"], f"tester:{trees['A']}"),
            says="two writers share one worktree")  # fmt: skip


@pytest.mark.parametrize(
    ("persona", "beside"), [("reviewer", "developer"), ("developer", "reviewer")]
)
def test_6_rule_4_a_reader_shares_no_worktree_with_a_writer(
    repo: Path, home: Path, trees: dict[str, Path], persona: str, beside: str
) -> None:
    shared = trees["A"].resolve()
    refused(repo, home, *run_as(persona, trees["A"], f"{beside}:{trees['A']}"),
            says=f"@reviewer is read-only and shares {shared} with a writer")  # fmt: skip


def test_6_read_only_is_derived_from_an_empty_write_limit(
    repo: Path, home: Path, trees: dict[str, Path], capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:  # fmt: skip
    """With `orchestrator` given no write limit, it counts as read-only: beside two
    writers it is accepted and named read-only. `main(argv)` is assumed (handback)."""
    monkeypatch.setenv("HOME", str(home))
    brief = load_path(repo / BRIEF, "h9_brief_derived")
    original: Any = brief.WRITES["orchestrator"]
    monkeypatch.setitem(brief.WRITES, "orchestrator", type(original)())
    argv = ["orchestrator", "--worktree", str(trees["C"]), "--beside", f"tester:{trees['A']}",
            "--beside", f"developer:{trees['B']}"]  # fmt: skip
    try:
        code = brief.main(argv)
    except SystemExit as stop:
        code = stop.code
    out = capsys.readouterr()
    assert code in (0, None), out.err
    assert "read-only agents do not count toward the three" in collapsed(out.out)


# ---------------------------------------------------------------- 7. Ola


def with_turns(repo: Path, home: Path, *entries: dict[str, Any]) -> None:
    write_transcript(home, repo, list(entries))


def test_7_a_quotation_from_a_human_turn_is_printed_collapsed_with_its_time(
    repo: Path, home: Path
) -> None:
    with_turns(repo, home, human("Ok.  Read only agents should be allowed\n even when two agents "
                                "are working.", "2026-10-04T05:40:00.000Z"))  # fmt: skip
    output = ok(repo, home, *args_for("tester", repo),
                "--ola", "Read only agents  should be allowed even\nwhen two agents")  # fmt: skip
    assert "Ola, verbatim" in output
    assert (
        '"Read only agents should be allowed even when two agents" (2026-10-04T05:40:00.000Z)'
        in output
    )


@pytest.mark.parametrize("entry", [assistant, tool_result])
def test_7_a_quotation_found_only_outside_human_turns_is_refused(
    repo: Path, home: Path, entry: Any
) -> None:
    with_turns(
        repo, home, human("Something else.", STAMP), entry("turn off fused multiply-add", STAMP)
    )
    refused(repo, home, *args_for("tester", repo), "--ola", "turn off fused multiply-add",
            says="--ola 'turn off fused multiply-add' is not in any human turn")  # fmt: skip


def test_7_a_quotation_in_an_absorbed_queued_prompt_is_found(repo: Path, home: Path) -> None:
    with_turns(
        repo, home, human("Start.", STAMP), absorbed("yes to stage 1", "2026-10-04T06:00:00.000Z")
    )
    output = ok(repo, home, *args_for("tester", repo), "--ola", "yes to stage 1")
    assert '"yes to stage 1" (2026-10-04T06:00:00.000Z)' in output


def test_7_a_quotation_from_a_remote_control_turn_is_found(repo: Path, home: Path) -> None:
    rc = human("", "2026-10-04T06:30:00.000Z")
    rc["message"]["content"] = [{"type": "text", "text": "Yes, start the tool fixes"}]
    rc["origin"] = {"kind": "human"}
    with_turns(repo, home, human("Start.", STAMP), rc)
    output = ok(repo, home, *args_for("tester", repo), "--ola", "start the tool fixes")
    assert '"start the tool fixes" (2026-10-04T06:30:00.000Z)' in output


def test_7_words_said_twice_are_quoted_with_the_later_time(repo: Path, home: Path) -> None:
    earlier, later = "2026-10-03T21:00:00.000Z", "2026-10-04T07:30:00.000Z"
    with_turns(
        repo,
        home,
        human("1-2 yes", earlier),
        human("Something else.", STAMP),
        human("1-2 yes", later),
    )
    output = ok(repo, home, *args_for("tester", repo), "--ola", "1-2 yes")
    assert '"1-2 yes" (2026-10-04T07:30:00.000Z)' in output
    assert earlier not in output


def test_7_a_quotation_from_inside_a_pasted_block_is_refused(repo: Path, home: Path) -> None:
    pasted = (
        'Read this <pasted_content id="4bab">\nmerge it now\n</pasted_content id="4bab"> and wait'
    )
    with_turns(repo, home, human(pasted, STAMP))
    assert '"Read this" (' in ok(repo, home, *args_for("tester", repo), "--ola", "Read this")
    assert '"and wait" (' in ok(repo, home, *args_for("tester", repo), "--ola", "and wait")
    refused(repo, home, *args_for("tester", repo), "--ola", "merge it now",
            says="--ola 'merge it now' is not in any human turn")  # fmt: skip


def test_7_no_session_id_is_refused(repo: Path, home: Path) -> None:
    result = run_brief(repo, home, *args_for("tester", repo), "--ola", "Go ahead", session=None)
    assert result.returncode == 2
    assert "<<<BRIEF" not in result.stdout
    assert "--ola 'Go ahead' is not in any human turn" in result.stderr


def test_7_no_transcript_is_refused(repo: Path, tmp_path: Path) -> None:
    empty = tmp_path / "empty-home"
    empty.mkdir()
    refused(repo, empty, *args_for("tester", repo), "--ola", "Go ahead",
            says="--ola 'Go ahead' is not in any human turn")  # fmt: skip


def test_7_without_ola_there_is_no_ola_part(repo: Path, home: Path) -> None:
    output = ok(repo, home, *args_for("tester", repo))
    assert not [line for line in output.splitlines() if line.startswith("Ola, verbatim, checked")]


# ---------------------------------------------------------------- 8. note file, write limit

#: §3.1's table, one fragment per cell that must appear in WRITES[persona].
WRITE_LIMITS = {
    "tester": ("tests/",),
    "developer": ("src_python/", "include/", "src/", "bindings/", "tools/", ".claude/hooks/",
                  ".github/", "CMakeLists.txt", "pyproject.toml"),
    "perf": ("docs/benchmarks/",),
    "architect": ("docs/", "docs/retrospectives/", "ROADMAP.md", "CLAUDE.md",
                  "root *.md files"),  # h16 T3: Ola's ruling of 2026-10-05
    # h34 §1 and test 8: the lessons log, beside the main checkout.
    "orchestrator": ("docs/retrospectives/", "../rasputin_scratch/lessons.md"),
    "reviewer": (),
}  # fmt: skip


@pytest.mark.parametrize("persona", PERSONAS)
def test_8_the_note_file_is_named_under_the_main_checkout_and_made_for_a_writer(
    repo: Path, home: Path, trees: dict[str, Path], persona: str
) -> None:
    """3.6: a writer's note file is made at brief time, so its area entry lives
    until the spawner deletes it; a reader's is named and not made."""
    args = [persona, "--worktree", str(trees["A"]), "--beside", "none"]
    if persona in NEEDS_INCREMENT:
        args += ["--increment", INCREMENT]
    output = ok(repo, home, *args)
    pattern = rf"{re.escape(str(repo.resolve()))}/\.claude/current-task/{persona}-A-(\d{{6}})\.md"
    found = re.search(pattern, output)
    assert found is not None, "the note path is not under the main checkout"
    made = (repo / ".claude" / "current-task" / f"{persona}-A-{found.group(1)}.md").exists()
    assert made == bool(WRITE_LIMITS[persona])
    assert not (trees["A"] / ".claude" / "current-task").exists()


@pytest.mark.parametrize("persona", PERSONAS)
def test_8_writes_holds_the_designs_table(repo: Path, persona: str) -> None:
    brief = load_path(repo / BRIEF, f"h9_brief_writes_{persona}")
    assert set(brief.WRITES) == set(PERSONAS)
    limit = brief.WRITES[persona]
    for fragment in WRITE_LIMITS[persona]:
        assert fragment in str(limit), f"{fragment} missing from WRITES[{persona!r}]"
    assert bool(limit) == bool(WRITE_LIMITS[persona])


@pytest.mark.parametrize("persona", PERSONAS)
def test_8_the_write_limit_line_states_writes(repo: Path, home: Path, persona: str) -> None:
    line = line_starting(ok(repo, home, *args_for(persona, repo)), "Write limit:")
    assert line.endswith("and your note file.")
    for fragment in WRITE_LIMITS[persona]:
        assert fragment in line
    if persona == "reviewer":
        others = {f for fragments in WRITE_LIMITS.values() for f in fragments}
        assert not [f for f in others if f in line], line


def test_8_architects_write_limit_names_root_markdown_files(repo: Path, home: Path) -> None:
    """h16 T3: Ola ruled on 2026-10-05 that @architect edits root Markdown files."""
    line = line_starting(ok(repo, home, *args_for("architect", repo)), "Write limit:")
    assert "root *.md files" in line, line


# ------------------------------------------------ h16 T3: note names that cannot collide


class _Frozen(datetime):
    """The clock brief.py reads, stopped at 09:42:30."""

    @classmethod
    def now(cls, tz: Any = None) -> _Frozen:
        return cls(2026, 10, 5, 9, 42, 30, tzinfo=tz)


NOTE = re.compile(r"/\.claude/current-task/(\S+?\.md)")


@pytest.fixture
def frozen_brief(
    repo: Path, home: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> Any:
    """The fixture's copy of brief.py in process, its clock frozen; returns a
    function giving the note file's name for a brief of @architect in a worktree."""
    monkeypatch.setenv("HOME", str(home))
    brief = load_path(repo / BRIEF, "h16_brief_frozen")
    monkeypatch.setattr(brief, "datetime", _Frozen)
    # `import findings` may bind another checkout's copy; the search log is the fixture's.
    monkeypatch.setattr(brief.findings, "ROOT", repo)

    def note_for(worktree: Path) -> str:
        try:
            code = brief.main(["architect", "--worktree", str(worktree), "--beside", "none"])
        except SystemExit as stop:
            code = stop.code
        out = capsys.readouterr()
        assert code in (0, None), out.err
        found = NOTE.findall(out.out)
        assert len(set(found)) == 1, f"not one note file in:\n{out.out}"
        return str(found[0])

    return note_for


@pytest.fixture
def h15_h16(tmp_path: Path, repo: Path) -> tuple[Path, Path]:
    """Two worktrees named as the two that collided on 2026-10-05."""
    base = tmp_path.resolve()
    return (add_worktree(repo, base / "h15-ci", "worktree-h15-ci"),
            add_worktree(repo, base / "h16", "worktree-h16"))  # fmt: skip


def test_t3_the_note_name_holds_persona_worktree_and_time(
    frozen_brief: Any, h15_h16: tuple[Path, Path]
) -> None:
    assert frozen_brief(h15_h16[1]) == "architect-h16-094230.md"


def test_t3_two_briefs_in_one_second_in_two_worktrees_name_different_files(
    repo: Path, frozen_brief: Any, h15_h16: tuple[Path, Path]
) -> None:
    first = frozen_brief(h15_h16[0])
    (repo / ".claude" / "current-task" / first).unlink()  # 3.6: else the two areas overlap
    second = frozen_brief(h15_h16[1])
    assert first == "architect-h15-ci-094230.md"
    assert second == "architect-h16-094230.md"


def test_t3_an_existing_note_file_gets_a_numbered_name(
    repo: Path, frozen_brief: Any, h15_h16: tuple[Path, Path]
) -> None:
    tasks = repo / ".claude" / "current-task"
    tasks.mkdir(parents=True)
    (tasks / "architect-h16-094230.md").write_text("taken\n")
    assert frozen_brief(h15_h16[1]) == "architect-h16-094230-2.md"
    (tasks / "architect-h16-094230-2.md").write_text("taken\n")
    assert frozen_brief(h15_h16[1]) == "architect-h16-094230-3.md"
    assert (tasks / "architect-h16-094230.md").read_text() == "taken\n"


def test_t3_the_same_worktree_in_the_same_second_gets_a_new_file_once_it_exists(
    frozen_brief: Any, h15_h16: tuple[Path, Path]
) -> None:
    """3.6: a writer's brief makes its note file, so a second brief numbers its own."""
    assert frozen_brief(h15_h16[1]) == "architect-h16-094230.md"
    assert frozen_brief(h15_h16[1]) == "architect-h16-094230-2.md"


# ---------------------------------------------------------------- 9. hash


def test_9_any_change_to_body_persona_worktree_or_head_changes_the_hash(repo: Path) -> None:
    brief = load_path(repo / BRIEF, "h9_brief_hash9")
    head = head_of(repo)
    base = brief.block_hash("tester", str(repo), head, "line one\nline two")
    other_head = "f" * 40 if head != "f" * 40 else "e" * 40
    for changed in (
        brief.block_hash("tester", str(repo), head, "line one\nline twO"),
        brief.block_hash("developer", str(repo), head, "line one\nline two"),
        brief.block_hash("tester", str(repo / "x"), head, "line one\nline two"),
        brief.block_hash("tester", str(repo), other_head, "line one\nline two"),
    ):
        assert changed != base
    assert base == expected_hash("tester", str(repo), head, "line one\nline two")


def test_9_trailing_spaces_and_crlf_do_not_change_the_hash(repo: Path, home: Path) -> None:
    brief = load_path(repo / BRIEF, "h9_brief_hash9b")
    text = ok(repo, home, *args_for("tester", repo))
    pasted = "\r\n".join(line + "  \t" for line in text.splitlines())
    [block] = brief.find_blocks(pasted)
    assert brief.check(block, repo) is None


def test_9_one_changed_character_is_caught_by_check(repo: Path, home: Path) -> None:
    brief = load_path(repo / BRIEF, "h9_brief_hash9c")
    text = ok(repo, home, *args_for("tester", repo))
    edited = text.replace("the files win", "the files lose", 1)
    assert edited != text
    [block] = brief.find_blocks(edited)
    reason = brief.check(block, repo)
    assert reason is not None and "edited" in reason


def test_9_the_block_is_made_at_the_worktrees_head(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    git(trees["A"], "commit", "-q", "--allow-empty", "-m", "moved")
    block = parse_block(ok(repo, home, "tester", "--worktree", str(trees["A"]), "--beside", "none",
                           "--increment", INCREMENT))  # fmt: skip
    assert block.head == head_of(trees["A"]) != head_of(repo)


# ---------------------------------------------------- §12 point 1: the increment's checkout
#
# §3.1 as ruled after code review round 1: a relative --increment is resolved
# against --worktree, not against the checkout running brief.py; an absolute
# one is used as given; the block shows the path as given. `trees` gives each
# worktree its own copy of INCREMENT; a test that needs it absent removes it.


def test_12_the_block_quotes_the_worktrees_copy_of_the_increment(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    write(
        repo, INCREMENT, "# x\n\nStatus: main's status.\n\nMain's line names the mutation rule.\n"
    )
    write(
        trees["A"],
        INCREMENT,
        "# x\n\nStatus: the branch's status.\n\nThe branch's line names the @perf rule.\n",
    )
    output = ok(repo, home, "tester", "--worktree", str(trees["A"]), "--beside", "none",
                "--increment", INCREMENT)  # fmt: skip
    assert "Status: the branch's status." in output
    assert "  5: The branch's line names the @perf rule." in output.splitlines()
    assert "main's status" not in output.lower()
    assert "Main's line" not in output
    assert f"From {INCREMENT}" in output  # the path as given


def test_12_a_file_only_in_the_worktree_is_accepted_for_tester(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    only = "docs/increments/branch-only.md"
    write(trees["A"], only, "# y\n\nStatus: only on the branch.\n")
    assert not (repo / only).exists()
    output = ok(repo, home, "tester", "--worktree", str(trees["A"]), "--beside", "none",
                "--increment", only)  # fmt: skip
    assert "Status: only on the branch." in output


def test_12_for_architect_a_file_missing_from_the_worktree_is_new(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    (trees["A"] / INCREMENT).unlink()
    assert (repo / INCREMENT).exists()
    output = ok(repo, home, "architect", "--worktree", str(trees["A"]), "--beside", "none",
                "--increment", INCREMENT)  # fmt: skip
    assert f"{INCREMENT} (new: you create it)" in output


def test_12_a_file_in_the_main_checkout_only_is_refused_for_tester(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    """The converse of the branch-only case: master's copy does not stand in."""
    (trees["A"] / INCREMENT).unlink()
    assert (repo / INCREMENT).exists()
    refused(repo, home, "tester", "--worktree", str(trees["A"]), "--beside", "none",
            "--increment", INCREMENT, says=f"--increment {INCREMENT} does not exist")  # fmt: skip


def test_12_an_absolute_increment_is_used_as_given(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    elsewhere = write(
        tmp_path.resolve() / "elsewhere", "inc.md", "# z\n\nStatus: from elsewhere.\n"
    )
    write(trees["A"], "inc.md", "# z\n\nStatus: the worktree's inc.\n")
    output = ok(repo, home, "tester", "--worktree", str(trees["A"]), "--beside", "none",
                "--increment", str(elsewhere))  # fmt: skip
    assert "Status: from elsewhere." in output
    assert "the worktree's inc" not in output
    assert f"From {elsewhere}" in output


# ---------------------------------------------------------------- h29 §3.1
#
# docs/increments/h29-review-rules.md §4 test 1: the reviewer's block demands
# the one line `.claude/hooks/record_review.py` records, after the write limit;
# no other persona's block carries it.

REVIEW_FORMAT = (
    "`Review: <APPROVED | APPROVED WITH WORDINGS | CHANGES REQUESTED> "
    "<40-hex sha of the head you reviewed>`"
)


@pytest.mark.parametrize("persona", PERSONAS)
def test_h29_1_only_the_reviewer_block_demands_the_review_line(
    repo: Path, home: Path, persona: str
) -> None:
    brief = load_path(repo / BRIEF, f"h29_brief_{persona}")
    line = getattr(brief, "REVIEW_LINE", None)
    assert isinstance(line, str), f"{BRIEF} has no REVIEW_LINE constant"
    assert REVIEW_FORMAT in line, line
    body = collapsed(parse_block(ok(repo, home, *args_for(persona, repo))).body)
    if persona == "reviewer":
        assert collapsed(line) in body, body
        assert body.index(collapsed(line)) > body.index("Write limit:"), body
    else:
        assert collapsed(line) not in body, body
        assert "`Review:" not in body, body


# ---------------------------------------------------------------- h34 test 10, the fast lane
#
# docs/increments/h34-lean-process.md section 3: `--lane fast` is accepted for
# `developer` only; it needs no `--increment`, and its write limit adds
# `tests/`, since one developer writes the test and the fix. Without the flag
# nothing changes.

FAST = ("--lane", "fast")


def test_h34_10_a_fast_lane_developer_needs_no_increment(repo: Path, home: Path) -> None:
    output = ok(repo, home, "developer", "--worktree", str(repo), "--beside", "none", *FAST)
    assert not any(line.startswith("From ") for line in output.splitlines()), output


def test_h34_10_the_fast_lane_developer_write_limit_adds_tests(repo: Path, home: Path) -> None:
    output = ok(repo, home, "developer", "--worktree", str(repo), "--beside", "none", *FAST)
    line = line_starting(output, "Write limit:")
    assert "tests/" in line, line
    for fragment in WRITE_LIMITS["developer"]:
        assert fragment in line, line
    assert line.endswith("and your note file."), line


#: Rule text is fast-lane work: the fast lane's write limit names the rule files too.
RULE_FILES = ("CLAUDE.md", ".claude/ files ending in .md", "docs/increments/README.md")


def test_the_fast_lane_developer_write_limit_adds_the_rule_files(repo: Path, home: Path) -> None:
    output = ok(repo, home, "developer", "--worktree", str(repo), "--beside", "none", *FAST)
    line = line_starting(output, "Write limit:")
    for fragment in RULE_FILES:
        assert fragment in line, line


def test_h34_10_without_the_flag_the_developer_write_limit_has_no_tests(
    repo: Path, home: Path
) -> None:
    line = line_starting(ok(repo, home, *args_for("developer", repo)), "Write limit:")
    assert "tests/" not in line, line
    for fragment in RULE_FILES:
        assert fragment not in line, line


def test_h34_10_without_the_flag_a_developer_still_needs_an_increment(
    repo: Path, home: Path
) -> None:
    refused(repo, home, "developer", "--worktree", str(repo), "--beside", "none",
            says="@developer needs --increment")  # fmt: skip


@pytest.mark.parametrize("persona", [p for p in PERSONAS if p != "developer"])
def test_h34_10_the_fast_lane_is_refused_for_any_other_persona(
    repo: Path, home: Path, persona: str
) -> None:
    """The reason is pinned, not just the flag: argparse's own refusal of an
    unknown option also names `--lane fast`."""
    refused(repo, home, *args_for(persona, repo, *FAST), says="--lane fast is for @developer only")


# ------------------------------------------------ pipe 3.6: three writers, never on the same files
# Each writer's brief records (persona, worktree, branch, item, area) in
# `<git common dir>/areas.json`. The area is what the branch changes against
# its base, plus, before its first commit, the write limit narrowed by --area.


SAME = "would write the same files: "


def areas(repo: Path) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = json.loads((repo / ".git" / "areas.json").read_text())
    return entries


def area_brief(tree: Path, *area: str, persona: str = "developer", item: str = "") -> list[str]:
    args = [persona, "--worktree", str(tree), "--beside", "none"]
    args += ["--lane", "fast"] if persona == "developer" else []
    args += ["--untimed"] if persona == "perf" else []  # a timed one minds who may build
    args += ["--increment", INCREMENT] if persona in ("tester", "reviewer") else []
    return [*args, *(["--item", item] if item else []), *(["--area", *area] if area else [])]


def note_of(output: str, repo: Path) -> Path:
    found = NOTE.search(output)
    assert found is not None, output
    return repo / ".claude" / "current-task" / found.group(1)


def test_areas_a_writer_is_recorded_with_its_area(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    output = ok(repo, home, *area_brief(trees["A"], "tools/brief.py", "tests/", item="x"))
    (entry,) = areas(repo)
    assert entry["persona"] == "developer"
    assert entry["worktree"] == str(trees["A"].resolve())
    assert entry["branch"] == "wt-a"
    assert entry["item"] == "x"
    assert set(entry["area"]) == {"tools/brief.py", "tests/"}
    assert note_of(output, repo).is_file()
    assert sorted(p.name for p in (repo / ".git").glob("areas*")) == ["areas.json"]


def test_areas_a_reader_is_not_recorded(repo: Path, home: Path, trees: dict[str, Path]) -> None:
    ok(repo, home, *area_brief(trees["A"], persona="reviewer"))
    assert not (repo / ".git" / "areas.json").exists() or areas(repo) == []


def test_areas_an_overlapping_writer_is_refused_naming_both(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/", item="first"))
    said = refused(repo, home, *area_brief(trees["B"], "tools/brief.py", item="second"),
                   says=f"{SAME}tools/brief.py")  # fmt: skip
    for name in (str(trees["A"].resolve()), str(trees["B"].resolve()), "first", "second"):
        assert name in said, said
    assert len(areas(repo)) == 1


def test_areas_disjoint_writers_run_together(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    ok(repo, home, *area_brief(trees["B"], "src/"))
    ok(repo, home, *area_brief(trees["C"], "src_python/"))  # src/ is no prefix of src_python/
    assert len(areas(repo)) == 3


def test_areas_without_area_the_write_limit_is_the_area(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"]))
    refused(repo, home, *area_brief(trees["B"], "tools/x.py"), says=f"{SAME}tools/x.py")
    ok(repo, home, *area_brief(trees["C"], persona="perf"))  # docs/benchmarks/


def test_areas_an_area_outside_the_write_limit_is_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    refused(repo, home, *area_brief(trees["A"], "src/", persona="tester"),
            says="--area src/ is outside the write limit")  # fmt: skip


def test_areas_an_entry_is_dropped_when_its_note_file_is_gone(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    note_of(ok(repo, home, *area_brief(trees["A"], "tools/")), repo).unlink()
    ok(repo, home, *area_brief(trees["B"], "tools/"))
    assert [e["worktree"] for e in areas(repo)] == [str(trees["B"].resolve())]


def test_areas_an_entry_is_dropped_when_its_worktree_is_gone(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    git(repo, "worktree", "remove", "--force", str(trees["A"]))
    ok(repo, home, *area_brief(trees["B"], "tools/"))


def test_areas_a_new_brief_in_the_same_worktree_replaces_its_entry(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    assert len(areas(repo)) == 1


def test_areas_the_branch_diff_is_read_again_on_each_check(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    write(trees["A"], "src/x.cpp", "int x;\n")
    git(trees["A"], "add", "src/x.cpp")
    git(trees["A"], "commit", "-q", "-m", "x")
    refused(repo, home, *area_brief(trees["B"], "src/x.cpp"), says=f"{SAME}src/x.cpp")


def test_areas_a_fourth_running_writer_is_refused(
    repo: Path, home: Path, trees: dict[str, Path], tmp_path: Path
) -> None:
    ok(repo, home, *area_brief(trees["A"], "tools/"))
    ok(repo, home, *area_brief(trees["B"], "src/"))
    ok(repo, home, *area_brief(trees["C"], persona="tester"))
    d = add_worktree(repo, tmp_path.resolve() / "D", "wt-d")
    refused(repo, home, *area_brief(d, "include/"), says="at most three writers run at once")


def private_tree(repo: Path, place: Path, branch: str) -> Path:
    """A worktree on `branch` from `private/master`, a remote master with no history
    in common with the fixture's, made once, and set as the branch's upstream (as
    `tools/new_worktree.py <name> --from private/master` does)."""
    if not git(repo, "remote").strip():
        scratch = place.parent / "private-scratch"
        git(repo, "worktree", "add", "-q", "--detach", str(scratch))
        git(scratch, "switch", "-q", "--orphan", "private-root")
        for relative in ("tools/old.py", "src/old.cpp", "src_python/old.py"):
            write(scratch, relative, "old\n")
        git(scratch, "add", "-A")
        git(scratch, "commit", "-q", "-m", "private root")
        git(repo, "remote", "add", "private", str(scratch))
        git(repo, "update-ref", "refs/remotes/private/master", "private-root")
        git(repo, "worktree", "remove", "--force", str(scratch))
    git(repo, "worktree", "add", "-q", "-b", branch, str(place), "private/master")
    git(place, "branch", "-q", "--set-upstream-to=private/master")
    return place


def commit_file(tree: Path, relative: str) -> None:
    write(tree, relative, "new\n")
    git(tree, "add", relative)
    git(tree, "commit", "-q", "-m", relative)


def test_areas_the_base_is_the_branchs_upstream_when_it_has_one(
    repo: Path, home: Path, tmp_path: Path
) -> None:
    """A private-repo worktree shares no history with master: its area is its own
    commits against its upstream, not the whole private tree or the write limit."""
    p = private_tree(repo, tmp_path.resolve() / "P", "wt-p")
    q = private_tree(repo, tmp_path.resolve() / "Q", "wt-q")
    commit_file(p, "tools/p.py")
    commit_file(q, "src/q.cpp")
    ok(repo, home, *area_brief(p))
    ok(repo, home, *area_brief(q))
    assert {e["branch"]: e["area"] for e in areas(repo)} == {
        "wt-p": ["tools/p.py"],
        "wt-q": ["src/q.cpp"],
    }


def test_areas_the_refusal_names_at_most_ten_paths(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    files = [f"tools/f{n}.py" for n in range(12)]
    ok(repo, home, *area_brief(trees["A"], *files))
    said = refused(repo, home, *area_brief(trees["B"], "tools/"), says="and 2 more")
    assert sum(f in said for f in files) == 10, said


def test_areas_a_pushed_branchs_base_is_its_remotes_master(
    repo: Path, home: Path, tmp_path: Path
) -> None:
    """After a push, the upstream is the branch's own remote copy; the area still
    counts every commit since the remote's master, pushed ones included."""
    p = private_tree(repo, tmp_path.resolve() / "P", "wt-p")
    commit_file(p, "tools/p.py")
    git(repo, "update-ref", "refs/remotes/private/wt-p", "wt-p")
    git(p, "branch", "-q", "--set-upstream-to=private/wt-p")
    commit_file(p, "src/p.cpp")
    ok(repo, home, *area_brief(p))
    assert [e["area"] for e in areas(repo)] == [["src/p.cpp", "tools/p.py"]]


BENCH = "docs/benchmarks/2026-11-03/other-acceptance/run.json"


def test_areas_a_probe_beside_a_branch_carrying_committed_benchmarks_passes(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    """2026-11-03: a branch's committed benchmark files are not its tester's to
    write, and a probe writes only its own folder; neither refuses the other."""
    commit_file(trees["A"], BENCH)
    commit_file(trees["A"], "tests/test_x.py")
    ok(repo, home, *area_brief(trees["B"], persona="perf"))
    ok(repo, home, *area_brief(trees["A"], persona="tester"))
    ok(repo, home, *area_brief(trees["B"], "docs/benchmarks/2026-11-03/probe/", persona="perf"))
    assert len(areas(repo)) == 2


def test_areas_two_writers_on_one_committed_file_are_refused(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    commit_file(trees["A"], "tests/test_x.py")
    ok(repo, home, *area_brief(trees["A"], persona="tester"))
    refused(repo, home, *area_brief(trees["B"], "tests/test_x.py"), says=f"{SAME}tests/test_x.py")
    probe = "docs/benchmarks/2026-11-03/probe/"
    ok(repo, home, *area_brief(trees["C"], probe, persona="perf"))
    refused(repo, home, *area_brief(trees["B"], f"{probe}r.json", persona="perf"),
            says=f"{SAME}{probe}r.json")  # fmt: skip


# ---------------------------------------------------------------- settled results first


@pytest.mark.parametrize("args", [("architect",), ("perf", "--probe")])
def test_findings_a_design_or_probe_brief_needs_a_recent_search(
    repo: Path, home: Path, args: tuple[str, ...]
) -> None:
    (repo / ".git" / "findings-searches.jsonl").unlink()
    refused(repo, home, *args_for(args[0], repo, *args[1:]), says="tools/findings.py search")


def test_findings_other_briefs_need_no_search(repo: Path, home: Path) -> None:
    (repo / ".git" / "findings-searches.jsonl").unlink()
    ok(repo, home, *args_for("tester", repo))


def test_findings_a_recent_search_lets_a_design_brief_through(repo: Path, home: Path) -> None:
    ok(repo, home, *args_for("architect", repo))


def test_findings_a_worktree_in_another_repository_reads_the_main_search_log(
    repo: Path, home: Path, tmp_path: Path
) -> None:
    """`findings.py search` logs beside the store of the repository holding tools/."""
    other = tmp_path.resolve() / "other"
    other.mkdir()
    for step in (("init", "-q", "-b", "master"), ("commit", "-q", "--allow-empty", "-m", "root")):
        git(other, "-c", "user.email=t@example.invalid", "-c", "user.name=T", *step)
    args = ["architect", "--worktree", str(other), "--beside", "none"]
    ok(repo, home, *args)
    (repo / ".git" / "findings-searches.jsonl").unlink()
    refused(repo, home, *args, says="tools/findings.py search")


# ---------------------------------------------------------------- the worktree's own rule

LOCAL = ".claude/briefs/local.md"
RULE = "A rule of this tree: read only what the task names, at a cost of $5."


def without_time(output: str) -> str:
    """The body with the note file's clock time out, so two runs compare."""
    return re.sub(r"-\d{6}\.md", "-TIME.md", parse_block(output).body)


def test_local_the_worktrees_file_is_in_the_block_and_the_hash_holds(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    args = run_as("reviewer", trees["A"], "none")
    before = without_time(ok(repo, home, *args))
    write(trees["A"], LOCAL, f"{RULE}\n\n")
    printed = ok(repo, home, *args)
    assert RULE in without_time(printed)
    assert without_time(printed).replace(f"{RULE}\n", "") == before
    block = parse_block(printed)
    assert block.hash == expected_hash("reviewer", block.worktree, block.head, block.body)
    brief = load_path(repo / BRIEF, "brief_local_rule")
    assert brief.check(brief.find_blocks(printed)[0], repo) is None


@pytest.mark.parametrize("persona", PERSONAS)
def test_local_every_persona_carries_the_file(repo: Path, home: Path, persona: str) -> None:
    write(repo, LOCAL, RULE)
    assert RULE in parse_block(ok(repo, home, *args_for(persona, repo))).body


def test_local_stands_before_the_quoted_lines_so_they_do_not_claim_it(
    repo: Path, home: Path
) -> None:
    write(repo, LOCAL, RULE)
    with_turns(repo, home, human("Go ahead.", STAMP))
    body = parse_block(ok(repo, home, *args_for("tester", repo, "--ola", "Go ahead."))).body
    heading = "Ola, verbatim, checked"  # the template names "Ola, verbatim" too
    assert body.index(RULE) < body.index(f"From {INCREMENT}") < body.index(heading)


def test_local_absent_the_block_ends_at_its_fixed_lines(repo: Path, home: Path) -> None:
    body = parse_block(ok(repo, home, *args_for("orchestrator", repo))).body
    assert body.splitlines()[-1].startswith("Write limit: ")


def test_local_an_empty_file_leaves_the_block_unchanged(repo: Path, home: Path) -> None:
    args = args_for("reviewer", repo)
    before = without_time(ok(repo, home, *args))
    write(repo, LOCAL, "\n  \n")
    assert without_time(ok(repo, home, *args)) == before


def test_local_only_the_briefed_worktree_counts(
    repo: Path, home: Path, trees: dict[str, Path]
) -> None:
    """The file of the checkout running brief.py, or of another tree, does not travel."""
    write(repo, LOCAL, RULE)
    write(trees["A"], LOCAL, RULE)
    args = run_as("reviewer", trees["B"], "none")
    assert RULE not in parse_block(ok(repo, home, *args)).body


# ---------------------------------------------------------------- two refusals agents keep hitting
#
# lessons.md, entry "night" of 2026-11-29: amends in a compound or piped line,
# and foreground waits, one an `until ! pgrep -f` that matches itself. The block
# names the one amend form .claude/hooks/guard_push.py accepts, and how to wait.


@pytest.mark.parametrize("persona", PERSONAS)
def test_the_block_names_the_amend_form_the_guard_accepts(
    repo: Path, home: Path, persona: str
) -> None:
    body = collapsed(parse_block(ok(repo, home, *args_for(persona, repo))).body)
    forms = [f for f in re.findall(r"`([^`]*)`", body) if "--amend" in f]
    assert len(forms) == 1, f"the block names {len(forms)} amend forms: {forms}"
    command = forms[0].replace("<absolute path>", str(repo))
    assert "<" not in command, f"a placeholder other than <absolute path>: {forms[0]}"
    guard = load_path(REAL / ".claude" / "hooks" / "guard_push.py", f"amend_guard_{persona}")
    assert guard.unpushed_amend(command, None), f"the guard refuses {command!r}"
    assert not guard.unpushed_amend(f"{command} | tail -3", None)


@pytest.mark.parametrize("persona", PERSONAS)
def test_the_block_says_a_wait_is_on_a_pid_never_pgrep(
    repo: Path, home: Path, persona: str
) -> None:
    body = collapsed(parse_block(ok(repo, home, *args_for(persona, repo))).body)
    assert "run_in_background" in body
    assert "PID" in body
    assert "never `pgrep -f`" in body

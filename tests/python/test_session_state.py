"""The recap `tools/session_state.py` opens every round with (retrospective rule 5).

Rule 5 (docs/retrospectives/2026-09-27-increments-14-to-20b.md): every new
round or increment opens with a structured recap and a roadmap reminder,
generated from files on disk. These tests pin the four parts of that recap:
the last thing landed, what is in flight, the decisions waiting on Ola, and the
next three ROADMAP items. `tools/` is not a package, so the module is loaded
from its path.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path
from types import ModuleType

import pytest

import harness_fixtures

# h17 §4b: a harness test; CI runs it in the `harness` job, not the product legs.
pytestmark = pytest.mark.harness

TOOL = Path(__file__).resolve().parents[2] / "tools" / "session_state.py"


def _load() -> ModuleType:
    spec = importlib.util.spec_from_file_location("session_state", TOOL)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


session_state = _load()

ROADMAP = """\
# Roadmap

| # | What it is | Status | Record |
|---|---|---|---|
| 1 | Predicates | shipped (`d0946bc`) | `docs/increments/01-predicates.md` |
| 5d | The corner graze | designed, **unscheduled** | `docs/increments/05d.md` |
| 9 | Gallery output | designed | `docs/increments/09.md` |
| 20 | Quality start | landed with 20b as interim | `docs/increments/20.md` |
| 20c | Soft quality criterion | to design | `docs/increments/20.md` |
| 21 | Mosaic | planned | none |
| 22 | Sizing field | planned | none |

## Not a table row

| 99 | a pipe-bearing line outside the table | designed | x |
"""


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True
    ).stdout


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """A repository with master, one merge into it, and a branch ahead of it."""
    _git(tmp_path, "init", "-q", "-b", "master")
    _git(tmp_path, "config", "user.email", "t@example.invalid")
    _git(tmp_path, "config", "user.name", "T")
    _git(tmp_path, "commit", "-q", "--allow-empty", "-m", "root")
    _git(tmp_path, "checkout", "-q", "-b", "feature")
    _git(tmp_path, "commit", "-q", "--allow-empty", "-m", "feature work")
    _git(tmp_path, "checkout", "-q", "master")
    _git(tmp_path, "merge", "-q", "--no-ff", "feature", "-m", "Merge pull request #1 feature")
    _git(tmp_path, "checkout", "-q", "-b", "next")
    _git(tmp_path, "commit", "-q", "--allow-empty", "-m", "red: next suite")
    _git(tmp_path, "commit", "-q", "--allow-empty", "-m", "green: next impl")
    return tmp_path


def test_roadmap_next_skips_shipped_landed_and_unscheduled_rows() -> None:
    rows = session_state.roadmap_next(ROADMAP)
    assert [row.split(":")[0] for row in rows] == ["9", "20c", "21"]


def test_roadmap_next_keeps_the_status_so_the_reader_can_judge_it() -> None:
    assert session_state.roadmap_next(ROADMAP)[1] == ("20c: Soft quality criterion [to design]")


def test_roadmap_next_honours_n_and_ignores_rows_outside_the_first_table() -> None:
    rows = session_state.roadmap_next(ROADMAP, n=10)
    assert [row.split(":")[0] for row in rows] == ["9", "20c", "21", "22"]


def test_roadmap_next_on_a_file_without_a_table_is_empty() -> None:
    assert session_state.roadmap_next("# Roadmap\n\nNo table yet.\n") == []


def test_last_landed_is_the_newest_merge_reachable_from_head(repo: Path) -> None:
    landed = session_state.last_landed(repo)
    assert landed.endswith("Merge pull request #1 feature")
    assert "green: next impl" not in landed


def test_last_landed_without_a_merge_says_so(tmp_path: Path) -> None:
    _git(tmp_path, "init", "-q", "-b", "master")
    _git(
        tmp_path,
        "-c",
        "user.email=t@e.invalid",
        "-c",
        "user.name=T",
        "commit",
        "-q",
        "--allow-empty",
        "-m",
        "root",
    )
    assert session_state.last_landed(tmp_path) == "(no merge commit reachable from HEAD)"


def test_in_flight_names_the_branch_and_its_commits_ahead_of_base(repo: Path) -> None:
    lines = session_state.in_flight(repo, base="master")
    assert lines[0] == "branch next, 2 commit(s) ahead of master"
    assert [line.split(" ", 1)[1] for line in lines[1:]] == [
        "green: next impl",
        "red: next suite",
    ]


def test_in_flight_with_an_unknown_base_reports_rather_than_raises(repo: Path) -> None:
    lines = session_state.in_flight(repo, base="no-such-branch")
    assert lines == ["branch next (base no-such-branch not found)"]


def test_default_base_prefers_the_remote_branch_when_it_exists(repo: Path) -> None:
    # A local master lags the remote one after a PR merged on GitHub; counting
    # "ahead of master" against it lists already-merged commits as in flight.
    _git(repo, "update-ref", "refs/remotes/origin/master", "master")
    assert session_state.default_base(repo) == "origin/master"


def test_default_base_falls_back_to_local_master(repo: Path) -> None:
    assert session_state.default_base(repo) == "master"


# ------------------------------------------------ unattended mode in the recap
#
# h3 U1, T18 (docs/increments/h3-unattended-u1.md §3.8, §4). The copy of the
# script runs in a temporary repository (harness_fixtures), so its state dir is
# that repository's `.git/harness` and the real queue is never read.


@pytest.fixture
def harness_repo(tmp_path: Path) -> Path:
    return harness_fixtures.make_repo(tmp_path / "repo")


def _recap(repo: Path) -> list[str]:
    result = harness_fixtures.run_script(repo, "tools/session_state.py", "")
    assert result.returncode == 0, result.stderr
    return result.stdout.splitlines()


def _header(lines: list[str]) -> list[str]:
    """The lines printed before `== recap ==`."""
    return lines[: lines.index("== recap ==")]


def _queue_entry(n: int) -> dict[str, object]:
    return {
        "at": f"2026-09-30T{n:02d}:00:00+00:00",
        "branch": "feat",
        "cwd": "/r",
        "agent_type": None,
        "agent_id": None,
        "hook": "guard_push",
        "act": f"cmd-{n:02d}",
        "why": "w",
    }


def _write_queue(repo: Path, entries: list[str]) -> None:
    path = harness_fixtures.queue_path(repo)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(line + "\n" for line in entries))


def test_recap_while_unattended_opens_with_the_until(harness_repo: Path) -> None:
    until = harness_fixtures.flag_on(harness_repo)
    assert _header(_recap(harness_repo)) == [
        f"UNATTENDED until {until:%Y-%m-%d %H:%M} UTC. Guarded acts are refused and queued: "
        "record each with python3 tools/questions.py add --act and continue."
    ]


def test_recap_with_a_broken_flag_opens_with_the_failure(harness_repo: Path) -> None:
    harness_fixtures.flag_broken(harness_repo, "not-json")
    [line] = _header(_recap(harness_repo))
    assert line.startswith("UNATTENDED FLAG UNREADABLE (")
    assert line.endswith("): every guarded act is refused. Ola: python3 tools/away.py --back.")


def test_recap_with_an_expired_flag_says_the_mode_ended(harness_repo: Path) -> None:
    harness_fixtures.flag_expired(harness_repo)
    [line] = _header(_recap(harness_repo))
    assert line.startswith("Unattended mode ended at ")
    assert line.endswith(". Ola: python3 tools/away.py --back prints and archives the queue.")


def test_recap_while_attended_has_no_header_and_no_harness_sections(harness_repo: Path) -> None:
    lines = _recap(harness_repo)
    assert _header(lines) == []
    assert not any(line.startswith("Queued while unattended") for line in lines)
    assert "Uncommitted rule-file changes:" not in lines


def test_recap_shows_the_newest_ten_queue_lines_after_waiting_on_ola(
    harness_repo: Path,
) -> None:
    _write_queue(harness_repo, [json.dumps(_queue_entry(n)) for n in range(12)])
    lines = _recap(harness_repo)
    waiting = next(i for i, line in enumerate(lines) if line.startswith("Waiting on Ola:"))
    at = lines.index("Queued while unattended (12):")
    assert at > waiting
    shown = lines[at + 1 : at + 11]
    assert [line.rsplit(" ", 1)[1] for line in shown] == [f"cmd-{n:02d}" for n in range(2, 12)]
    assert shown[-1] == "  2026-09-30T11:00:00+00:00 feat guard_push main: cmd-11"
    assert lines[at + 11] == "  ... 2 older"
    assert not any("cmd-00" in line or "cmd-01" in line for line in lines)


def test_recap_counts_unreadable_queue_lines(harness_repo: Path) -> None:
    _write_queue(harness_repo, [json.dumps(_queue_entry(1)), "{not json"])
    lines = _recap(harness_repo)
    assert "Queued while unattended (1):" in lines or "Queued while unattended (2):" in lines
    assert "  (1 unreadable lines)" in lines


@pytest.mark.parametrize("branch", ["null", "missing"])
def test_recap_prints_a_null_or_missing_branch_as_no_branch_and_never_none(
    harness_repo: Path, branch: str
) -> None:
    # §3.8 (review 1): the same text `away.py --back` groups such entries under.
    entry = {key: value for key, value in _queue_entry(3).items() if key != "branch"}
    if branch == "null":
        entry["branch"] = None
    _write_queue(harness_repo, [json.dumps(entry)])
    lines = _recap(harness_repo)
    at = lines.index("Queued while unattended (1):")
    assert lines[at + 1] == "  2026-09-30T03:00:00+00:00 (no branch) guard_push main: cmd-03"
    assert not any("None" in line for line in lines)


def test_recap_has_no_uncommitted_rule_file_section(harness_repo: Path) -> None:
    # §3.8 (review 1): the scan moved to U3, so a modified rule file is not listed.
    (harness_repo / "CLAUDE.md").write_text("# changed here\n")
    lines = _recap(harness_repo)
    assert "Uncommitted rule-file changes:" not in lines
    # h8 §3.6 puts the size table, with a CLAUDE.md row, after "Next on
    # ROADMAP.md:"; the scan this guards against printed before it.
    before_roadmap = lines[: lines.index("Next on ROADMAP.md:")]
    assert not any(line.endswith(" CLAUDE.md") for line in before_roadmap)


# ------------------------------------------------ T21: a broken harness
#
# §3.8 (review 1): a harness fault costs the recap one header line, never the
# recap. The queue section is omitted; everything else prints; exit 0.

UNKNOWN_TAIL = (
    "): the recap could not read the flag or the queue. Guarded acts may be refused; "
    "record each refusal with python3 tools/questions.py add --act and continue."
)


def _break_harness(repo: Path, how: str) -> None:
    module = repo / "tools" / "harness_mode.py"
    if how == "missing":
        module.unlink()
    else:
        with module.open("a") as out:
            out.write('\n\ndef read_mode(*a, **k):\n    raise RuntimeError("planted")\n')


@pytest.mark.parametrize("how", ["missing", "raising"])
def test_recap_with_a_broken_harness_says_so_and_prints_the_rest(
    harness_repo: Path, how: str
) -> None:
    harness_fixtures.flag_on(harness_repo)
    _write_queue(harness_repo, [json.dumps(_queue_entry(1))])
    _ask(harness_repo, _question(1, "May I push?"))
    _break_harness(harness_repo, how)

    lines = _recap(harness_repo)

    if how == "missing":
        assert lines[0].startswith("UNATTENDED STATE UNKNOWN (ModuleNotFoundError: ")
        assert lines[0].endswith(UNKNOWN_TAIL)
    else:
        assert lines[0] == f"UNATTENDED STATE UNKNOWN (RuntimeError: planted{UNKNOWN_TAIL}"
    assert lines[1] == "== recap =="
    waiting = next(i for i, line in enumerate(lines) if line.startswith("Waiting on Ola:"))
    assert lines[waiting + 1] == "  1. May I push? Default: no."
    assert "Next on ROADMAP.md:" in lines
    assert not any(line.startswith("Queued while unattended") for line in lines)


# ------------------------------------------------ the load-the-skills line
#
# docs/increments/h36-rule-cut.md §3, tests 5-8: the line right after
# `== recap ==` tells the main session which skills to load, by the mode the
# recap read; away-mode joins dispatch whenever the guards refuse.

DISPATCH_ONLY = "Main session: load the dispatch skill before your first act."
DISPATCH_AND_AWAY = "Main session: load the dispatch and away-mode skills before your first act."


def _after_recap_heading(lines: list[str]) -> str:
    return lines[lines.index("== recap ==") + 1]


def test_the_skills_line_with_no_flag_names_dispatch_only(harness_repo: Path) -> None:
    assert _after_recap_heading(_recap(harness_repo)) == DISPATCH_ONLY


def test_the_skills_line_while_unattended_names_dispatch_and_away_mode(
    harness_repo: Path,
) -> None:
    harness_fixtures.flag_on(harness_repo)
    assert _after_recap_heading(_recap(harness_repo)) == DISPATCH_AND_AWAY


def test_the_skills_line_with_an_unreadable_flag_names_dispatch_and_away_mode(
    harness_repo: Path,
) -> None:
    harness_fixtures.flag_broken(harness_repo, "not-json")
    assert _after_recap_heading(_recap(harness_repo)) == DISPATCH_AND_AWAY


def test_the_skills_line_after_the_window_ended_names_dispatch_only(harness_repo: Path) -> None:
    harness_fixtures.flag_expired(harness_repo)
    assert _after_recap_heading(_recap(harness_repo)) == DISPATCH_ONLY


@pytest.mark.parametrize("how", ["missing", "raising"])
def test_the_skills_line_with_the_state_unknown_names_dispatch_only(
    harness_repo: Path, how: str
) -> None:
    # §3: "otherwise (off, ended, or state unknown)"; the flag is on underneath.
    harness_fixtures.flag_on(harness_repo)
    _break_harness(harness_repo, how)
    assert _after_recap_heading(_recap(harness_repo)) == DISPATCH_ONLY


def test_the_skills_line_keeps_last_landed_right_after_it(harness_repo: Path) -> None:
    lines = _recap(harness_repo)
    assert lines[lines.index("== recap ==") + 2].startswith("Last landed: ")


# ================================================================ h8
#
# docs/increments/h8-window-and-recap.md §3.1-§3.7 and test plan §6. Fixture
# repositories are made under `tmp_path.resolve()`, so the paths git prints
# (realpaths, /private/var on macOS) and the ones the tests build agree.


def _tasks(checkout: Path) -> Path:
    tasks = checkout / ".claude" / "current-task"
    tasks.mkdir(parents=True, exist_ok=True)
    return tasks


# ---------------------------------------------------------------- test 2, §3.1


@pytest.fixture
def forest(tmp_path: Path) -> tuple[Path, Path, Path]:
    """A main checkout, a worktree inside it and one outside it."""
    root = tmp_path.resolve()
    main = harness_fixtures.make_repo(root / "main")
    inside = harness_fixtures.add_worktree(main, main / ".claude" / "worktrees" / "w1", "w1")
    outside = harness_fixtures.add_worktree(main, root / "elsewhere" / "w2", "w2")
    return main, inside, outside


def test_main_checkout_is_the_main_path_from_anywhere(forest: tuple[Path, Path, Path]) -> None:
    main, inside, outside = forest
    for start in (main, inside, outside):
        assert session_state.main_checkout(start).resolve() == main.resolve()


def test_outside_a_repository_the_main_checkout_is_the_given_path(tmp_path: Path) -> None:
    plain = tmp_path.resolve() / "plain"
    plain.mkdir()
    assert session_state.main_checkout(plain) == plain


def test_a_bare_repository_is_its_own_main_checkout(tmp_path: Path) -> None:
    bare = tmp_path.resolve() / "bare.git"
    subprocess.run(
        ["git", "init", "-q", "--bare", str(bare)], check=True, env=harness_fixtures.clean_env()
    )
    assert session_state.main_checkout(bare) == bare


# ------------------------------------------------ the questions waiting on Ola


def _question(n: int, text: str, kind: str = "question", state: str = "open") -> dict[str, object]:
    """A record as `tools/questions.py` stores it; written directly, so no check runs."""
    return {"id": f"q{n}", "kind": kind, "text": text, "default": "no", "choices": [],
            "item": None, "source": "main", "state": state, "words": None,
            "at": "2026-10-28T05:00:00+00:00"}  # fmt: skip


def _store(checkout: Path) -> Path:
    common = harness_fixtures.git(checkout, "rev-parse", "--path-format=absolute",
                                  "--git-common-dir")  # fmt: skip
    return Path(common.strip()) / "questions.jsonl"


def _ask(checkout: Path, *records: dict[str, object]) -> None:
    with _store(checkout).open("a") as out:
        out.writelines(json.dumps(r) + "\n" for r in records)


def test_the_recap_lists_the_open_questions_numbered_as_the_question_tool_does(
    harness_repo: Path,
) -> None:
    _ask(
        harness_repo,
        _question(1, "Keep the slow case?"),
        _question(2, "Push it?", "act"),
        _question(3, "Answered?", state="answered"),
        _question(4, "Took the metre.", "taken"),
    )
    lines = _recap(harness_repo)
    assert _block(lines, "Waiting on Ola:") == [
        "1. Keep the slow case? Default: no.",
        "2. Push it? Default: no.",
        "3. Taken: Took the metre. Veto by number.",
    ]


def test_the_recap_writes_nothing_to_the_question_store(harness_repo: Path) -> None:
    _ask(harness_repo, _question(1, "Took the metre.", "taken"))
    before = _store(harness_repo).read_text()
    _recap(harness_repo)
    assert _store(harness_repo).read_text() == before
    assert not _store(harness_repo).with_name("questions-shown.json").exists()


def test_the_recap_with_no_open_question_says_so(harness_repo: Path) -> None:
    _ask(harness_repo, _question(1, "Answered?", state="answered"))
    lines = _recap(harness_repo)
    assert "Waiting on Ola: (no open question)" in lines


def test_the_recap_with_a_broken_question_tool_prints_one_line_and_the_rest(
    harness_repo: Path,
) -> None:
    (harness_repo / "tools" / "questions.py").write_text('raise RuntimeError("planted")\n')
    lines = _recap(harness_repo)
    assert _block(lines, "Waiting on Ola:") == ["(unavailable: RuntimeError: planted)"]
    assert "Next on ROADMAP.md:" in lines


def test_the_recap_run_from_a_worktree_reads_the_shared_store_and_the_main_task_files(
    forest: tuple[Path, Path, Path],
) -> None:
    main, inside, _ = forest
    _ask(main, _question(1, "Keep the slow case?"))
    (_tasks(main) / "tester-w1-101010.md").write_text("ask: the main checkout's note\n")
    (_tasks(inside) / "developer-w1-121212.md").write_text("ask: the worktree's own note\n")
    lines = _recap(inside)
    assert _block(lines, "Waiting on Ola:") == ["1. Keep the slow case? Default: no."]
    assert "ask: the main checkout's note" in lines
    assert "ask: the worktree's own note" not in lines


def test_a_session_md_gets_no_special_place(harness_repo: Path) -> None:
    (_tasks(harness_repo) / "session.md").write_text("NOW: n\nRulings: x\n")
    lines = _recap(harness_repo)
    assert "session.md format:" not in lines
    assert "== .claude/current-task/session.md ==" not in lines
    assert any(line.startswith("-- session.md (") for line in lines)


def _block(lines: list[str], heading: str) -> list[str]:
    """The indented lines under `heading`, stripped."""
    at = lines.index(heading)
    block = []
    for line in lines[at + 1 :]:
        if not line.startswith("  "):
            break
        block.append(line.strip())
    return block


# ---------------------------------------------------------------- test 5, §3.5
#
# The wrapper line as observed (§3.5): a shell that sources a snapshot under
# ~/.claude/shell-snapshots/ and evals the command.

JOBS = "Running Bash-tool jobs, any session (Claude Code shell wrappers):"
NOT_RECOGNISED = "(wrapper format not recognised)"


def wrapper(command: str) -> str:
    return (
        "/bin/zsh -c source /Users/o/.claude/shell-snapshots/snapshot-zsh-1-ab.sh 2>/dev/null"
        " || true && setopt NO_EXTENDED_GLOB 2>/dev/null || true && "
        f"eval '{command}' < /dev/null && pwd -P >| /tmp/claude-1a2b-cwd"
    )


def ps_line(pid: int, ppid: int, etime: str, command: str) -> str:
    """One line of `ps -e -ww -o pid=,ppid=,etime=,command=`."""
    return f"{pid:5} {ppid:5} {etime:>11} {command}"


PS_TEXT = "\n".join(
    [
        ps_line(1, 0, "10-01:02:03", "/sbin/launchd"),
        ps_line(48413, 58828, "09:41", wrapper("pytest   tests/python")),
        ps_line(48420, 48413, "09:40", "/usr/bin/python3 -m pytest tests/python"),
        ps_line(52736, 58828, "1-02:03:04", wrapper("sleep 600")),
        ps_line(52800, 58828, "00:01", "/bin/zsh -c eval 'no snapshot here' < /dev/null"),
        ps_line(52801, 58828, "00:01", "/bin/zsh -c source /x/.claude/shell-snapshots/s.sh"),
        ps_line(58828, 1, "2-00:00:00", "/opt/homebrew/bin/claude --resume"),
    ]
)


def test_background_jobs_lists_wrapper_lines_with_pid_etime_and_command() -> None:
    assert session_state.background_jobs(PS_TEXT, set()) == [
        "pid 48413, running 09:41: pytest tests/python",
        "pid 52736, running 1-02:03:04: sleep 600",
    ]


def test_background_jobs_skips_excluded_pids() -> None:
    assert session_state.background_jobs(PS_TEXT, {48413}) == [
        "pid 52736, running 1-02:03:04: sleep 600"
    ]


def test_background_jobs_cuts_a_long_command_to_100_characters() -> None:
    command = "echo " + "x" * 150
    text = ps_line(700, 1, "00:05", wrapper(command))
    assert session_state.background_jobs(text, set()) == [
        f"pid 700, running 00:05: {command[:100]}"
    ]


def test_background_jobs_takes_the_command_to_the_end_of_an_unterminated_line() -> None:
    text = ps_line(
        701, 1, "00:05", "/bin/zsh -c source /u/.claude/shell-snapshots/s.sh && eval 'sleep 5 && ls"
    )
    assert session_state.background_jobs(text, set()) == ["pid 701, running 00:05: sleep 5 && ls"]


def test_background_jobs_shows_four_then_how_many_more() -> None:
    text = "\n".join(ps_line(800 + n, 1, "00:05", wrapper(f"job {n}")) for n in range(6))
    assert session_state.background_jobs(text, set()) == [
        *(f"pid {800 + n}, running 00:05: job {n}" for n in range(4)),
        "... 2 more",
    ]


def test_background_jobs_of_an_empty_listing_is_empty() -> None:
    assert session_state.background_jobs("", set()) == []


HOOK_LAUNCHER = '/bin/sh -c python3 "$CLAUDE_PROJECT_DIR/tools/session_state.py"'
SELF = "/usr/bin/python3 /r/tools/session_state.py"


@pytest.mark.parametrize(
    ("ancestors", "verdict"),
    [
        ([SELF, wrapper("python3 x.py"), "/opt/homebrew/bin/claude"], "confirmed"),
        ([wrapper("x"), "claude --resume"], "confirmed"),
        # §8.7: a recognised wrapper confirms the format even with no Claude Code above it.
        ([SELF, wrapper("x"), "/sbin/launchd"], "confirmed"),
        ([SELF, "/bin/zsh -c run it some new way", "/usr/local/bin/claude"], "drift"),
        ([SELF, "bash -c x", "claude.exe"], "drift"),
        ([SELF, HOOK_LAUNCHER, "/opt/homebrew/bin/claude"], "unknown"),
        ([SELF, "/bin/zsh -l", "/Applications/iTerm.app/Contents/MacOS/iTerm2"], "unknown"),
        ([SELF, "/bin/zsh -c make", "/sbin/launchd"], "unknown"),
        # It stops at the first Claude Code process: a shell above it is not looked at.
        ([SELF, "/opt/homebrew/bin/claude", "/bin/zsh -c other"], "unknown"),
        ([], "unknown"),
    ],
)  # fmt: skip
def test_wrapper_check(ancestors: list[str], verdict: str) -> None:
    assert session_state.wrapper_check(ancestors) == verdict


def _fake_ps(tmp_path: Path, script: str) -> Path:
    """A directory holding an executable `ps` that runs `script` under /bin/sh."""
    bin_dir = tmp_path / "fake-bin"
    bin_dir.mkdir(exist_ok=True)
    ps = bin_dir / "ps"
    ps.write_text("#!/bin/sh\n" + script)
    ps.chmod(0o755)
    return bin_dir


def _recap_with(repo: Path, bin_dir: Path) -> list[str]:
    """The recap with `bin_dir` first on PATH, so `ps` is the fake."""
    env = harness_fixtures.clean_env()
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    result = subprocess.run(
        [sys.executable, str(repo / "tools" / "session_state.py")],
        input="",
        capture_output=True,
        text=True,
        cwd=repo,
        env=env,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    return result.stdout.splitlines()


def test_the_recap_lists_a_running_wrapper_by_its_pid(harness_repo: Path, tmp_path: Path) -> None:
    # Real processes through the real `ps`, filtered to this test's own wrapper
    # so other sessions' jobs on the machine cannot crowd it past the cap.
    real_ps = shutil.which("ps")
    assert real_ps is not None
    marker = f"h8-test-{os.getpid()}-{time.monotonic_ns()}"
    bin_dir = _fake_ps(
        tmp_path,
        f'"{real_ps}" "$@" | awk -v m="{marker}" '
        "'index($0, \"/.claude/shell-snapshots/\") == 0 || index($0, m) > 0'\n",
    )
    job = subprocess.Popen(
        ["/bin/sh", "-c", f": /x/.claude/shell-snapshots/{marker}.sh"
         " && eval 'sleep 60' < /dev/null && pwd -P >| /dev/null"],
        start_new_session=True,
    )  # fmt: skip
    try:
        lines = _recap_with(harness_repo, bin_dir)
    finally:
        job.kill()
        job.wait()
    block = _block(lines, JOBS)
    assert len(block) == 1, block
    assert block[0].startswith(f"pid {job.pid}, running ")
    assert block[0].endswith(": sleep 60")


def test_the_recap_places_the_jobs_after_in_flight_and_before_waiting_on_ola(
    harness_repo: Path, tmp_path: Path
) -> None:
    lines = _recap_with(harness_repo, _fake_ps(tmp_path, "exit 0\n"))
    assert (
        lines.index("In flight:")
        < lines.index(JOBS)
        < lines.index("Waiting on Ola: (no open question)")
    )
    assert _block(lines, JOBS) == ["(none)"]


def test_the_recap_says_when_ps_fails_and_prints_the_rest(
    harness_repo: Path, tmp_path: Path
) -> None:
    lines = _recap_with(harness_repo, _fake_ps(tmp_path, "echo 'ps: planted' >&2\nexit 1\n"))
    [shown] = _block(lines, JOBS)
    assert shown.startswith("(could not list: ")
    assert "Next on ROADMAP.md:" in lines
    assert TASKS in lines


SELF_LINE = "/usr/bin/python3 tools/session_state.py"
TASKS = "== .claude/current-task/ =="


def _printf(pid: int | str, ppid: int, etime: str, command: str) -> str:
    """A shell line printing one `ps` line; pid `$PPID` is the recap's own pid."""
    return f'printf "%5d %5d %11s %s\\n" {pid} {ppid} {etime} {shlex.quote(command)}\n'


def test_the_recap_says_the_wrapper_format_drifted_instead_of_none(
    harness_repo: Path, tmp_path: Path
) -> None:
    # The recap's parent is a `zsh -c` of another shape under `claude`: drift.
    script = (
        _printf('"$PPID"', 900002, "00:01", SELF_LINE)
        + _printf(900002, 900003, "00:05", "/bin/zsh -c run it some new way")
        + _printf(900003, 1, "01:00", "/opt/homebrew/bin/claude")
    )
    lines = _recap_with(harness_repo, _fake_ps(tmp_path, script))
    assert _block(lines, JOBS) == [NOT_RECOGNISED]


def test_the_recap_under_the_hook_launcher_says_none(harness_repo: Path, tmp_path: Path) -> None:
    script = (
        _printf('"$PPID"', 900002, "00:01", SELF_LINE)
        + _printf(900002, 900003, "00:01", HOOK_LAUNCHER)
        + _printf(900003, 1, "01:00", "/opt/homebrew/bin/claude")
    )
    lines = _recap_with(harness_repo, _fake_ps(tmp_path, script))
    assert _block(lines, JOBS) == ["(none)"]


def test_the_recap_does_not_list_its_own_wrapper(harness_repo: Path, tmp_path: Path) -> None:
    # The recap's parent is a recognised wrapper under `claude`: confirmed, and
    # the parent is an ancestor, so it is excluded; another session's job is listed.
    script = (
        _printf('"$PPID"', 900002, "00:01", SELF_LINE)
        + _printf(900002, 900003, "00:01", wrapper("python3 tools/session_state.py"))
        + _printf(900004, 900003, "00:09", wrapper("sleep 600"))
        + _printf(900003, 1, "01:00", "/opt/homebrew/bin/claude")
    )
    lines = _recap_with(harness_repo, _fake_ps(tmp_path, script))
    assert _block(lines, JOBS) == ["pid 900004, running 00:09: sleep 600"]


# ---------------------------------------------------------------- test 9, §3.6


def _sized_repo(repo: Path) -> None:
    (repo / ".claude" / "agents").mkdir(parents=True)
    (repo / ".claude" / "agents" / "tester.md").write_text("test " * 8)
    retro = repo / "docs" / "retrospectives" / "2026-10-01-first.md"
    retro.parent.mkdir(parents=True)
    retro.write_text("# Retro\n")
    harness_fixtures.git(repo, "add", "-A")
    harness_fixtures.git(repo, "commit", "-q", "-m", "rule files and a retrospective")
    (repo / "CLAUDE.md").write_text("# rules\n" + "more " * 12)
    harness_fixtures.git(repo, "commit", "-q", "-am", "grow CLAUDE.md")


def test_the_recap_prints_the_size_table_last(harness_repo: Path) -> None:
    assert (harness_repo / "tools" / "rule_sizes.py").exists(), "rule_sizes.py is not copied"
    _sized_repo(harness_repo)
    lines = _recap(harness_repo)
    heading = next(i for i, line in enumerate(lines) if line.startswith("Rule text in words"))
    assert heading > lines.index("Next on ROADMAP.md:")
    assert heading < lines.index(TASKS)
    assert lines[heading].startswith("Rule text in words, change since 2026-10-01-first.md (")
    assert f"  {14:5} {'+12':>6} CLAUDE.md" in lines
    assert f"  {8:5} {'0':>6} .claude/agents/tester.md" in lines


def test_the_recap_with_a_broken_size_module_prints_one_line_and_the_rest(
    harness_repo: Path,
) -> None:
    (harness_repo / "tools" / "rule_sizes.py").write_text('raise RuntimeError("planted")\n')
    lines = _recap(harness_repo)
    unavailable = [line for line in lines if "(size table unavailable: " in line]
    assert len(unavailable) == 1
    assert "planted" in unavailable[0]
    assert not any(line.startswith("Rule text in words") for line in lines)
    assert lines.index("Next on ROADMAP.md:") < lines.index(unavailable[0])
    assert TASKS in lines


# ---------------------------------------------------------------- test 11, §3.6
#
# The four sections h8 adds or widens, at their caps, fit 3,000 characters
# together. Each block runs from its heading to the line before the next
# section's heading, newlines included, so the fixture's transcripts and
# ROADMAP.md do not enter the sum.

BUDGET = 3000
RULE_GLOBS = (".claude/agents/*.md", ".claude/skills/**/*.md")


def _copy_real_rule_files(repo: Path) -> int:
    """The real checkout's rule files at their paths; how many."""
    real = harness_fixtures.REAL
    paths = [real / p for p in ("CLAUDE.md", ".claude/REQUIRED-READING.md",
                                "docs/increments/README.md")]  # fmt: skip
    for pattern in RULE_GLOBS:
        paths += sorted(real.glob(pattern))
    for source in paths:
        target = repo / source.relative_to(real)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    return len(paths)


def _blocks(lines: list[str]) -> dict[str, str]:
    """The text of each budgeted section, heading to the next heading."""
    starts = {
        "jobs": lines.index(JOBS),
        "waiting": next(i for i, line in enumerate(lines) if line.startswith("Waiting on Ola:")),
        "sizes": next(i for i, line in enumerate(lines) if line.startswith("Rule text in words")),
    }
    ends = {
        "jobs": starts["waiting"],
        "waiting": next(
            i for i, line in enumerate(lines)
            if i > starts["waiting"]
            and (line.startswith(("Pipes", "Queued while")) or line == "Next on ROADMAP.md:")
        ),
        "sizes": lines.index(TASKS),
    }  # fmt: skip
    return {k: "".join(line + "\n" for line in lines[starts[k] : ends[k]]) for k in starts}


def test_the_sections_fit_the_budget_at_their_caps(tmp_path: Path) -> None:
    root = tmp_path.resolve()
    main = harness_fixtures.make_repo(root / "main")
    files = _copy_real_rule_files(main)
    retro = main / "docs" / "retrospectives" / "2026-10-01-first.md"
    retro.parent.mkdir(parents=True, exist_ok=True)
    retro.write_text("# Retro\n")
    harness_fixtures.git(main, "add", "-A")
    harness_fixtures.git(main, "commit", "-q", "-m", "real rule files and a retrospective")
    # 30 open questions of 240 characters.
    _ask(main, *(_question(k, f"{k:02d} " + "a" * 236 + "?") for k in range(30)))
    # 15 wrapper processes whose eval'd commands are 300 characters long.
    command = "sleep 600; : " + "c" * (300 - 13)
    script = "".join(_printf(100000 + k, 1, "10-02:03:04", wrapper(command)) for k in range(15))
    lines = _recap_with(main, _fake_ps(tmp_path, script))

    blocks = _blocks(lines)

    assert _block(lines, JOBS)[-1] == "... 11 more"
    assert len(_block(lines, JOBS)) == 5
    waiting = _block(lines, "Waiting on Ola:")
    assert len(waiting) == 6 and waiting[-1] == "... 25 more"
    assert all(line.endswith("...") and len(line) <= 163 for line in waiting[:5])
    assert len(blocks["sizes"].splitlines()) >= files + 2
    total = sum(len(text) for text in blocks.values())
    assert total <= BUDGET, {k: len(v) for k, v in blocks.items()}


def test_a_long_question_is_shown_cut_to_160_characters(harness_repo: Path) -> None:
    text = "b" * 239 + "?"
    _ask(harness_repo, _question(1, text))
    [shown] = _block(_recap(harness_repo), "Waiting on Ola:")
    assert len(shown) == 160
    assert shown == f"1. {text} Default: no."[:157] + "..."


# ---------------------------------------------------------------------------
# T7 (h40 detached-runs) -- the recap's new detached-run reader.
#
# The increment (h40 lines 246-249) adds ONE small read-only reader to the
# recap: a "Detached runs:" block that reports each detached job's state over a
# run-dir root, in the same "a fault costs one line, not a crash" style the
# recap already uses for reap and questions. These red tests pin that reader by
# the function name `session_state.detached_lines(root)` -- a choice beyond the
# design (the design names the behaviour, not the symbol); ARCHITECT RULING
# NEEDED on the name before green. They fail now because the function and its
# `detach` dependency (`tools/detach.py`) do not exist yet.
# ---------------------------------------------------------------------------


def _detached_manifest(name: str, *, pid: int, host: str, done_marker: str) -> dict:
    return {
        "name": name,
        "pid": pid,
        "pgid": pid,
        "cmd": ["python3", "tools/bench.py", "run"],
        "cwd": "/abs/worktree/root",
        "started": "2026-11-02T10:46:00Z",
        "host": host,
        "stdout": f"{name}.stdout",
        "stderr": f"{name}.stderr",
        "done_marker": done_marker,
        "state": "running",
    }


def test_t7_recap_reader_lists_one_done_and_one_failed(tmp_path: Path) -> None:
    session_state = _load()
    # Read the real host the reader will compare against via detach's own
    # reader, so the test and the tool agree on the host string.
    detach_tool = Path(__file__).resolve().parents[2] / "tools" / "detach.py"
    spec = importlib.util.spec_from_file_location("detach", detach_tool)
    assert spec is not None and spec.loader is not None, "tools/detach.py does not exist yet"
    detach = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(detach)
    this_host = detach.this_host()

    root = tmp_path / "benchmarks"
    root.mkdir()
    # One done: marker present and parses.
    (root / "a.detached.json").write_text(
        json.dumps(
            _detached_manifest("a", pid=2147480000, host=this_host, done_marker="a.done.json")
        )
    )
    (root / "a.done.json").write_text('{"ok": true}')
    # One failed: no done-marker, pid long gone.
    (root / "b.detached.json").write_text(
        json.dumps(
            _detached_manifest("b", pid=2147480001, host=this_host, done_marker="b.done.json")
        )
    )

    lines = session_state.detached_lines(root)

    assert any(line.startswith("done a") for line in lines), lines
    assert any(line.startswith("failed b") for line in lines), lines
    assert len(lines) == 2, lines


def test_t7_malformed_manifest_costs_one_line_not_a_crash(tmp_path: Path) -> None:
    session_state = _load()
    root = tmp_path / "benchmarks"
    root.mkdir()
    (root / "bad.detached.json").write_text("{ this is not json")
    # The recap's standing fault policy: a fault is one line, never a traceback.
    lines = session_state.detached_lines(root)
    assert len(lines) == 1, lines
    assert "could not" in lines[0].lower() or "unavailable" in lines[0].lower(), lines


# T7b -- the USER-VISIBLE recap block, not just the function. The function
# tests above call detached_lines() directly, which is why a green function
# could hide a recap that never calls it. These run the recap as the harness
# does and pin the "Detached runs:" header and its lines in the real output
# (default root: the newest docs/benchmarks/<date>/ under the main checkout,
# the resolved Q1 default).


def _benchmarks_day(repo: Path, day: str = "2026-11-02") -> Path:
    """A `docs/benchmarks/<day>/` run dir under the fixture's main checkout."""
    root = repo / "docs" / "benchmarks" / day
    root.mkdir(parents=True)
    return root


def _detached_block(lines: list[str]) -> list[str]:
    """The indented lines under the recap's 'Detached runs:' header."""
    start = next(i for i, line in enumerate(lines) if line.startswith("Detached runs"))
    body = []
    for line in lines[start + 1 :]:
        if not line.startswith("  "):
            break
        body.append(line.strip())
    return body


def test_t7b_recap_shows_the_detached_runs_block_when_a_manifest_exists(
    harness_repo: Path,
) -> None:
    this_host = harness_fixtures.detach_host(harness_repo)
    root = _benchmarks_day(harness_repo)
    (root / "a.detached.json").write_text(
        json.dumps(
            _detached_manifest("a", pid=2147480000, host=this_host, done_marker="a.done.json")
        )
    )
    (root / "a.done.json").write_text('{"ok": true}')
    (root / "b.detached.json").write_text(
        json.dumps(
            _detached_manifest("b", pid=2147480001, host=this_host, done_marker="b.done.json")
        )
    )
    lines = _recap(harness_repo)
    assert any(line.startswith("Detached runs") for line in lines), lines
    body = _detached_block(lines)
    assert any(line.startswith("done a") for line in body), body
    assert any(line.startswith("failed b") for line in body), body


def test_t7b_recap_with_no_run_dir_says_none(harness_repo: Path) -> None:
    lines = _recap(harness_repo)
    assert _detached_block(lines) == ["(none)"], lines


def test_t7b_recap_degrades_to_one_line_on_a_malformed_manifest(harness_repo: Path) -> None:
    root = _benchmarks_day(harness_repo)
    (root / "bad.detached.json").write_text("{ not json")
    lines = _recap(harness_repo)
    # The whole recap still runs (exit 0 in _recap) and the block is one line.
    body = _detached_block(lines)
    assert len(body) == 1, body
    assert "could not" in body[0].lower() or "unavailable" in body[0].lower(), body


# ---------------------------------------------------------------- human_turns
#
# Shapes copied from a real transcript: a turn sent over Remote Control is a
# list of text blocks with origin.kind "human"; a skill's text is a list marked
# isMeta; a task notification is a plain string with its own origin.kind.


def _turns(tmp_path: Path, *entries: dict[str, object]) -> list[str]:
    path = tmp_path / "abcdef12-session.jsonl"
    path.write_text("".join(json.dumps(e) + "\n" for e in entries))
    return [text for _, _, text in session_state.human_turns(path)]


def _user(content: object, **extra: object) -> dict[str, object]:
    entry: dict[str, object] = {"type": "user", "message": {"role": "user", "content": content}}
    return {**entry, "timestamp": "2026-10-04T05:40:00.000Z", **extra}


HUMAN = {"origin": {"kind": "human"}, "promptSource": "queued", "turnOrigin": "human"}


def test_human_turns_reads_a_plain_string_turn(tmp_path: Path) -> None:
    assert _turns(tmp_path, _user("Start  the\nrun", origin={"kind": "human"})) == ["Start the run"]


def test_human_turns_reads_the_text_blocks_of_a_remote_control_turn(tmp_path: Path) -> None:
    rc = _user(
        [{"type": "text", "text": "Use the question"}, {"type": "text", "text": "tool"}], **HUMAN
    )
    assert _turns(tmp_path, rc) == ["Use the question tool"]


@pytest.mark.parametrize(
    "entry",
    [
        _user([{"type": "tool_result", "tool_use_id": "t1", "content": "rc text"}]),
        _user([{"type": "text", "text": "<system-reminder>\nrc text\n</system-reminder>"}]),
        _user([{"type": "text", "text": "Base directory for this skill: rc text"}], isMeta=True),
        _user("<system-reminder>rc text</system-reminder>", isMeta=True),
        _user(
            "<task-notification>\nrc text\n</task-notification>",
            origin={"kind": "task-notification"},
        ),
        _user("Another Claude session sent a message: rc text", origin={"kind": "peer"}),
        _user("rc text", origin={"kind": "peer"}),
        {
            "type": "queue-operation",
            "reason": "absorbed_mid_turn",
            "content": '<agent-message from="a1">rc text</agent-message>',
        },
        _user("This session is being continued: rc text", isCompactSummary=True),
        {
            "type": "queue-operation",
            "reason": "absorbed_mid_turn",
            "content": '<cross-session-message from="uds:s">rc text</cross-session-message>',
        },
        _user("<bash-stdout>rc text</bash-stdout><bash-stderr></bash-stderr>", **HUMAN),
        _user("<bash-stderr>rc text</bash-stderr>", **HUMAN),
        _user([{"type": "text", "text": "[Request interrupted by user]"}], **HUMAN),
        _user([{"type": "text", "text": "[Request interrupted by user for tool use]"}], **HUMAN),
        _user("The coordinator sent a message: rc text", **HUMAN),
        _user("[SYSTEM NOTIFICATION - rc text]", **HUMAN),
    ],
    ids=[
        "tool-result",
        "reminder-block",
        "skill-text",
        "reminder-string",
        "task-notification",
        "agent-message",
        "agent-origin",
        "absorbed-agent-message",
        "compact-summary",
        "absorbed-cross-session-message",
        "bash-stdout",
        "bash-stderr",
        "interrupt-note",
        "interrupt-note-tool-use",
        "coordinator-message",
        "system-notification",
    ],
)
def test_human_turns_skips_what_ola_did_not_type(tmp_path: Path, entry: dict[str, object]) -> None:
    assert _turns(tmp_path, entry) == []


def test_human_turns_keeps_a_bang_command_ola_typed(tmp_path: Path) -> None:
    assert _turns(tmp_path, _user("<bash-input>git status</bash-input>", **HUMAN)) == [
        "<bash-input>git status</bash-input>"
    ]


def test_human_turns_keeps_words_typed_after_an_interrupt(tmp_path: Path) -> None:
    note = {"type": "text", "text": "[Request interrupted by user]"}
    rc = _user([note, {"type": "text", "text": "sorry, continue"}], **HUMAN)
    assert _turns(tmp_path, rc) == ["sorry, continue"]


def test_own_words_leaves_out_a_pasted_block_and_keeps_the_words_around_it(
    tmp_path: Path,
) -> None:
    pasted = (
        'Look at this <pasted_content id="4bab">\nUse the tool\n</pasted_content id="4bab">'
        " and fix it"
    )
    [text] = _turns(tmp_path, _user([{"type": "text", "text": pasted}], **HUMAN))
    own = session_state.own_words(text)
    assert "Look at this" in own and "and fix it" in own
    assert "Use the tool" not in own and "this and" not in own
    assert "Use" not in session_state.own_words('<pasted_content id="1">Use the tool')


def test_own_words_keeps_the_words_between_two_pasted_blocks() -> None:
    # The closing tag repeats the opening id, as in a real transcript.
    two = (
        '<pasted_content id="4bab">\nA\n</pasted_content id="4bab">\nmine\n'
        '<pasted_content id="9f2c">\nB\n</pasted_content id="9f2c">\nalso mine'
    )
    own = session_state.own_words(two)
    assert "mine" in own and "also mine" in own
    assert "A" not in own and "B" not in own
    # A closing tag with another id does not end the block.
    assert "x" not in session_state.own_words('<pasted_content id="1">\n</pasted_content id="2"> x')

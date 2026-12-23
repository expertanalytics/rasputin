#!/usr/bin/env python3
"""Print the round recap, then what the previous session was in the middle of.

The recap (retrospective rule 5, Ola): the last thing landed, what is in
flight, running Bash-tool jobs, the questions waiting on Ola (from the store
`tools/questions.py` keeps), the next three ROADMAP items and the rule-text
size table -- all read from files on disk, git and `ps`, so it is the same
whoever runs it (docs/increments/h8-window-and-recap.md §3). The task files are
the main checkout's, found from the common git dir, so a session started inside
a worktree sees them too.

Then it answers one question: when a session starts cold or resumes after a
context loss, what was actually being asked? Reads `.claude/current-task/` (the in-flight
asks, one file per subagent) and the
predecessor session transcript under ~/.claude/projects/, including prompts the
user queued and the harness absorbed mid-turn -- which is where a lost
instruction hides, because such a prompt never appears as a normal user turn.

A user entry whose content is a list (a Remote Control turn, or one carrying an
image) is read from its text blocks; an image alone is still dropped, silently.

Tested: tests/python/test_session_state.py covers the recap functions and
human_turns on entry shapes copied from real transcripts. The current-task
reader is untested, and every defect in it so far was found by hand. Cover the
input classes that actually bit, since two of them nobody guessed: FIFO
(open() blocks with no writer, and an in-process timeout cannot see it),
symlink loop, dangling symlink,
directory, non-UTF-8, chmod 000, no extension, missing directory.

Usage: python3 tools/session_state.py [--turns N]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Literal

REPO = Path(__file__).resolve().parent.parent
sys.path.append(str(REPO / "tools"))  # appended: the stdlib wins (h16 G4)
if TYPE_CHECKING:  # imported in print_recap, where a harness fault costs one line (§3.8)
    import harness_mode
UNKNOWN = (
    "UNATTENDED STATE UNKNOWN ({}): the recap could not read the flag or the queue. "
    "Guarded acts may be refused; record each refusal with python3 tools/questions.py add "
    "--act and continue."
)

SLUG = re.sub(r"[^A-Za-z0-9]", "-", str(REPO))
TRANSCRIPTS = Path.home() / ".claude" / "projects" / SLUG


SKIP = (
    "<task-notification>",
    "<local-command",
    "<command-name>",
    "Caveat:",
    "Another Claude session sent a message:",
    "<agent-message",
    "<cross-session-message",
    "<bash-stdout>",  # a ! command's echo; its <bash-input> is Ola's
    "<bash-stderr>",
    "The coordinator sent a message",
    "[SYSTEM NOTIFICATION",
)
NOT_TYPED = ("<system-reminder>", "[Request interrupted by user")  # blocks dropped from a turn
# A block Ola pasted from elsewhere, closed by a tag that repeats the opening id
# (`</pasted_content id="4bab">`); one left open runs to the end of the turn.
PASTED = re.compile(r"<pasted_content\b([^>]*)>.*?(?:</pasted_content\1>|$)", re.DOTALL)


def own_words(text: str) -> str:
    """A turn's text with each pasted block cut out, a line break in its place."""
    return PASTED.sub("\n", text)


def _typed_blocks(content: object) -> str | None:
    """A list turn's text blocks, as a Remote Control turn arrives; None when it holds
    a tool result or no text block, and reminders and interrupt notes left out."""
    blocks = [b for b in content if isinstance(b, dict)] if isinstance(content, list) else []
    if any(b.get("type") == "tool_result" for b in blocks):
        return None
    texts = [str(b.get("text", "")) for b in blocks if b.get("type") == "text"]
    return " ".join(t for t in texts if not t.lstrip().startswith(NOT_TYPED)) or None


def human_turns(path: Path) -> list[tuple[str, str, str]]:
    """(timestamp, session, text) for human turns and absorbed queued prompts."""
    found: list[tuple[str, str, str]] = []
    for line in path.read_text(errors="replace").splitlines():
        try:
            entry = json.loads(line)
        except json.JSONDecodeError:
            continue
        kind = entry.get("type")
        prefix = ""
        if kind == "user":
            content = entry.get("message", {}).get("content")
            text = content if isinstance(content, str) else _typed_blocks(content)
            meta = entry.get("isMeta") or entry.get("isCompactSummary")
            if meta or (entry.get("origin") or {}).get("kind", "human") != "human":
                continue  # not typed: a reminder, skill text, summary, notification or agent
        elif kind == "queue-operation" and entry.get("reason") == "absorbed_mid_turn":
            text = entry.get("content")
            prefix = "[queued, absorbed mid-turn] "
        else:
            continue
        if text and not text.lstrip().startswith(SKIP + NOT_TYPED):
            text = prefix + text
            found.append((entry.get("timestamp", ""), path.stem[:8], " ".join(text.split())))
    return found


def _read(path: Path, absent: str) -> str:
    """Contents, or a named placeholder.

    A recovery tool that dies on one unreadable file takes the human-turn
    half -- the reason it exists -- down with it. Measured twice: a chmod 000
    file raised PermissionError, and once the glob widened past *.md, a
    non-UTF-8 file raised UnicodeDecodeError, which is a ValueError and so
    passed both excepts. Hence errors="replace", as human_turns already does.
    """
    try:
        # Only a regular file may be opened. Dropping is_file() to surface broken
        # symlinks also admitted FIFOs, and open() on a FIFO with no writer BLOCKS
        # -- a recovery tool that hangs is worse than one that crashes, because
        # nothing prints at all. Measured before this guard: with a FIFO in the
        # directory the run timed out; without it, it completed. Time it from
        # outside the process -- signal.alarm raises TimeoutError, which is an
        # OSError, which the except below would swallow.
        if not stat.S_ISREG(path.stat().st_mode):
            return "(not a regular file)"
        return path.read_text(errors="replace").rstrip()
    except FileNotFoundError:
        return absent
    except OSError:
        return "(unreadable)"


def _git(repo: Path, *args: str) -> str | None:
    """stdout of a git command, or None if it failed."""
    result = subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, text=True, check=False
    )
    return result.stdout.strip() if result.returncode == 0 else None


def last_landed(repo: Path) -> str:
    """The newest merge commit reachable from HEAD: how work lands here."""
    found = _git(repo, "log", "-1", "--merges", "--format=%h %cs %s")
    return found or "(no merge commit reachable from HEAD)"


def default_base(repo: Path) -> str:
    """origin/master when it resolves, else master.

    A local master lags the remote after a PR merges on GitHub, and counting
    against it lists already-merged commits as in flight.
    """
    remote = _git(repo, "rev-parse", "--verify", "--quiet", "origin/master")
    return "origin/master" if remote else "master"


def in_flight(repo: Path, base: str = "master") -> list[str]:
    """The current branch and its commits ahead of base, newest first."""
    branch = _git(repo, "rev-parse", "--abbrev-ref", "HEAD") or "(unknown)"
    ahead = _git(repo, "log", "--format=%h %s", f"{base}..HEAD")
    if ahead is None:
        return [f"branch {branch} (base {base} not found)"]
    commits = ahead.splitlines()
    return [f"branch {branch}, {len(commits)} commit(s) ahead of {base}", *commits]


def main_checkout(repo: Path) -> Path:
    """The main checkout: the parent of the common git dir when that is `.git`."""
    common = _git(repo, "rev-parse", "--path-format=absolute", "--git-common-dir")
    return Path(common).parent if common and Path(common).name == ".git" else repo


def _capped(lines: list[str], cap: int) -> list[str]:
    return lines[:cap] + ([f"... {len(lines) - cap} more"] if len(lines) > cap else [])


def _is_wrapper(command: str) -> bool:
    """Claude Code's Bash-tool shell: sources a shell snapshot and evals the command."""
    return "/.claude/shell-snapshots/" in command and "eval '" in command


def background_jobs(ps_text: str, exclude: set[int]) -> list[str]:
    """The Bash-tool wrappers in a `ps` listing, at most 4, then how many more."""
    jobs = []
    for line in ps_text.splitlines():
        parts = line.split(None, 3)
        if len(parts) < 4 or not parts[0].isdigit() or int(parts[0]) in exclude:
            continue
        if _is_wrapper(parts[3]):
            command = parts[3].split("eval '", 1)[1].split("' < /dev/null", 1)[0]
            jobs.append(f"pid {parts[0]}, running {parts[2]}: {' '.join(command.split())[:100]}")
    return _capped(jobs, 4)


def wrapper_check(ancestors: list[str]) -> Literal["confirmed", "drift", "unknown"]:
    """Whether the ancestors, parent upward, show Claude Code's wrapper format (§3.5)."""
    drift = False
    for command in ancestors:
        tokens = command.split()
        if not tokens:
            continue
        if os.path.basename(tokens[0]) in ("claude", "claude.exe"):
            return "drift" if drift else "unknown"
        if _is_wrapper(command):
            return "confirmed"
        shell = os.path.basename(tokens[0]) in ("sh", "bash", "zsh") and tokens[1:2] == ["-c"]
        hook = (
            tokens[2:3] != []
            and tokens[2].startswith("python")
            and "tools/session_state.py" in command
        )
        drift = drift or (shell and not hook)
    return "unknown"


def running_jobs() -> list[str]:
    """The jobs section's lines: from `ps`, without this process and its ancestors."""
    try:
        ps = subprocess.run(
            ["ps", "-e", "-ww", "-o", "pid=,ppid=,etime=,command="],
            capture_output=True,
            text=True,
            check=False,
        )
        if ps.returncode:
            raise OSError(ps.stderr.strip() or f"ps exited {ps.returncode}")
        table = {}
        for line in ps.stdout.splitlines():
            parts = line.split(None, 3)
            if len(parts) == 4 and parts[0].isdigit() and parts[1].isdigit():
                table[int(parts[0])] = (int(parts[1]), parts[3])
        pid, exclude, chain = os.getpid(), {os.getpid()}, []
        while pid in table and table[pid][0] not in exclude:
            pid = table[pid][0]
            exclude.add(pid)
            chain += [table[pid][1]] if pid in table else []
        jobs = background_jobs(ps.stdout, exclude)
        drift = ["(wrapper format not recognised)"] if wrapper_check(chain) == "drift" else []
        return jobs + drift or ["(none)"]
    except Exception as error:
        return [f"(could not list: {str(error)[:100]})"]


# A `docs/benchmarks/` day directory: an ISO calendar date, as bench.py names it.
_DATE_DIR = re.compile(r"^\d{4}-\d{2}-\d{2}$")

# A table row: | # | What it is | Status | Record |
_ROW = re.compile(r"^\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|")
_DONE = ("shipped", "landed")


def roadmap_next(text: str, n: int = 3) -> list[str]:
    """The first n open rows of ROADMAP.md's first table, with their status.

    Open means the status neither starts with "shipped" or "landed" nor says
    "unscheduled". Table order is the reading order; the status is printed so
    the reader, not this function, judges what is next.
    """
    rows: list[str] = []
    in_table = False
    for line in text.splitlines():
        match = _ROW.match(line)
        if not match:
            if in_table:
                break
            continue
        in_table = True
        number, what, status = match.groups()
        if number == "#" or set(number) <= {"-"}:
            continue
        plain = status.replace("*", "")
        if plain.lower().startswith(_DONE) or "unscheduled" in plain.lower():
            continue
        rows.append(f"{number}: {what[:100]} [{plain}]")
    return rows[:n]


def detached_lines(root: Path) -> list[str]:
    """One line per detached run under `root`, its state and name (h40 §5).

    Read-only: imports `tools/detach.py` and reports each `*.detached.json`
    manifest's state (done / running / failed / unknown). A malformed manifest
    or an import fault costs one line, never a crash -- the recap's standing
    fault policy.
    """
    try:
        import detach

        states = detach.status(root)
        lines = [f"{state} {name}" for name, state in states.items()]
        seen = set(states)
        bad = sum(
            1 for p in root.glob(f"*{detach._MARKER}") if p.name[: -len(detach._MARKER)] not in seen
        )
        if bad:
            lines.append(f"(could not read {bad} manifest(s))")
        return lines
    except Exception as error:
        return [f"(detached runs unavailable: {type(error).__name__}: {str(error)[:100]})"]


def default_detached_root(repo: Path) -> Path | None:
    """The newest `docs/benchmarks/<date>/` under the main checkout, or None.

    The resolved Q1 default (h40): detached run dirs live under the main
    checkout's `docs/benchmarks/`, so a worktree can be removed without
    orphaning a run and a cold start reads them from a stable path. Only
    `YYYY-MM-DD` directories count (a stray dir like `quick` must not shadow a
    dated one); dates sort lexically, so `max` over them is the newest day.
    """
    benchmarks = main_checkout(repo) / "docs" / "benchmarks"
    try:
        days = [d for d in benchmarks.iterdir() if d.is_dir() and _DATE_DIR.match(d.name)]
    except OSError:
        return None
    return max(days, key=lambda d: d.name) if days else None


def unattended_header(mode: harness_mode.Mode) -> str | None:
    """The line above the recap while the flag is not off (h3 U1 §3.8)."""
    if mode.state == "broken":
        return (
            f"UNATTENDED FLAG UNREADABLE ({mode.detail}): every guarded act is refused. "
            "Ola: python3 tools/away.py --back."
        )
    if mode.until is None:
        return None
    until = f"{mode.until.astimezone(UTC):%Y-%m-%d %H:%M} UTC"
    if mode.state == "on":
        return (
            f"UNATTENDED until {until}. Guarded acts are refused and queued: "
            "record each with python3 tools/questions.py add --act and continue."
        )
    return (
        f"Unattended mode ended at {until}. "
        "Ola: python3 tools/away.py --back prints and archives the queue."
    )


def queued(state: Path | None) -> list[str]:
    """The newest 10 queue lines, then how many are older or unreadable."""
    path = state / "queue.jsonl" if state else None
    if path is None or not path.is_file():
        return []
    entries, bad = [], 0
    for line in _read(path, "").splitlines():
        try:
            entry = json.loads(line)
            entries.append(
                f"  {entry['at']} {entry.get('branch') or '(no branch)'} {entry['hook']} "
                f"{entry.get('agent_type') or 'main'}: {str(entry['act'])[:100]}"
            )
        except (ValueError, KeyError, TypeError):
            bad += 1
    lines = [f"Queued while unattended ({len(entries)}):", *entries[-10:]]
    if len(entries) > 10:
        lines.append(f"  ... {len(entries) - 10} older")
    if bad:
        lines.append(f"  ({bad} unreadable lines)")
    return lines


def print_recap() -> None:
    """Retrospective rule 5: the structured recap every round opens with."""
    try:
        import harness_mode

        state = harness_mode.state_dir(REPO)
        mode = harness_mode.read_mode(state, datetime.now(UTC))
        header = unattended_header(mode)
        # The guards refuse while the flag is on or unreadable; so away-mode is needed.
        refusing = mode.state in ("on", "broken")
        queue = queued(state)
    except Exception as error:
        header, queue = UNKNOWN.format(f"{type(error).__name__}: {error}"[:200]), []
        refusing = False
    if header:
        print(header)
    print("== recap ==")
    skills = "dispatch and away-mode skills" if refusing else "dispatch skill"
    print(f"Main session: load the {skills} before your first act.")
    print(f"Last landed: {last_landed(REPO)}")
    try:  # a fault in the duties line costs that line, like the harness above
        import duties

        duty = duties.line(REPO, "recap")
    except Exception as error:
        duty = f"Duties: unknown ({type(error).__name__}: {str(error).replace(chr(10), ' ')[:120]})"
    if duty:
        print(duty)
    print("In flight:")
    flight = in_flight(REPO, default_base(REPO))
    for line in flight[:11]:
        print(f"  {line}")
    if len(flight) > 11:
        print(f"  ... {len(flight) - 11} older")
    print("Running Bash-tool jobs, any session (Claude Code shell wrappers):")
    for line in running_jobs():
        print(f"  {line}")
    try:  # a fault in the stray-process list costs one line, like the harness
        import reap

        stray = reap.listing(reap.found())
    except Exception as error:
        stray = [f"(could not list: {type(error).__name__}: {str(error)[:100]})"]
    print("Stray processes (python3 tools/reap.py --kill stops them):")
    for line in stray:
        print(f"  {line}")
    try:  # a fault in the detached-run reader costs one line, like the harness (h40 §5)
        root = default_detached_root(REPO)
        detached = (detached_lines(root) or ["(none)"]) if root is not None else ["(none)"]
    except Exception as error:
        detached = [f"(detached runs unavailable: {type(error).__name__}: {str(error)[:100]})"]
    print("Detached runs (python3 tools/detach.py status --run-dir <dir>):")
    for line in detached:
        print(f"  {line}")
    try:  # a fault in the question tool costs one line, like the harness
        import questions

        decisions = questions.list_lines(questions.load(questions.store_of(REPO))[0])
    except Exception as error:
        decisions = [f"(unavailable: {type(error).__name__}: {str(error)[:120]})"]
    print("Waiting on Ola:" + ("" if decisions else " (no open question)"))
    for line in _capped([d if len(d) <= 160 else d[:157] + "..." for d in decisions], 5):
        print(f"  {line}")
    try:  # a fault in the pipes block costs one line, like the harness
        import work_pipes

        piped = work_pipes.show_lines(REPO, datetime.now(UTC))
    except Exception as error:
        piped = [f"Pipes: unknown ({type(error).__name__}: {str(error)[:120]})".replace("\n", " ")]
    print("\n".join(piped))
    for line in queue:
        print(line)
    print("Next on ROADMAP.md:")
    for row in roadmap_next(_read(REPO / "ROADMAP.md", "")):
        print(f"  {row}")
    try:  # a fault in the size table costs one line, like the harness (h8 §3)
        import rule_sizes

        sizes = rule_sizes.report(REPO)
    except Exception as error:
        sizes = [f"(size table unavailable: {f'{type(error).__name__}: {error}'[:150]})"]
    print("\n".join(sizes))
    print()


def print_current_task(tasks: Path) -> None:
    """Print each subagent's ask, the trace of a step that may have died.

    Sorted by name for stable output. Every entry, not just *.md, and not
    p.is_file(): a subagent that names its file without an extension, or
    leaves a broken symlink, must not become invisible to the tool whose job
    is surfacing what would otherwise be lost. is_file() is false for a
    dangling symlink; not is_dir() surfaces it and _read names it. Liveness is
    not visible from a directory listing, so the lifecycle rule in
    .claude/REQUIRED-READING.md owns it and this prints what is there.
    """
    print("== .claude/current-task/ ==")
    files = sorted(p for p in tasks.glob("*") if not p.is_dir()) if tasks.is_dir() else []
    if not files:
        print("(empty -- no subagent ask was recorded in flight)")
        return
    for path in files:
        try:
            stamp = datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y-%m-%d %H:%M")
        except OSError:
            stamp = "unknown time"
        print(f"\n-- {path.name} ({stamp})")
        print(_read(path, "(unreadable)"))
    print(
        "\nThe spawner deletes a subagent file once its handback is read; a file"
        " whose writer died is deleted once the turns below have been read."
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--turns", type=int, default=5)
    args = parser.parse_args()

    tasks = main_checkout(REPO) / ".claude" / "current-task"
    print_recap()
    print_current_task(tasks)

    # Claude Code exports CLAUDE_CODE_SESSION_ID; the older spelling is kept as a
    # fallback so the script still excludes the current session if that changes.
    here = os.environ.get("CLAUDE_CODE_SESSION_ID") or os.environ.get("CLAUDE_SESSION_ID", "")
    others = sorted(
        (p for p in TRANSCRIPTS.glob("*.jsonl") if p.stem != here),
        key=lambda p: p.stat().st_mtime,
        reverse=True,
    )
    if not others:
        print(f"\n(no predecessor transcript under {TRANSCRIPTS})")
        return 0

    # Enough transcripts that --turns can always be satisfied, since a cold
    # session's own predecessor may itself be short.
    turns = [t for path in others[: max(3, args.turns)] for t in human_turns(path)]
    turns.sort(key=lambda t: t[0])
    print(f"\n== last {args.turns} human turns before this session ==")
    for stamp, session, text in turns[-args.turns :]:
        shown = text if len(text) <= 600 else text[:600] + " [...truncated]"
        print(f"- [{stamp[:19]} {session}] {shown}")
    print("\nA turn above with no answering commit or file is still pending. Ask before acting.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

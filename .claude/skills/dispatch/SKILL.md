---
name: dispatch
description: Main-session rules for recovery, spawning, work in flight and reports to Ola. Subagents never load it.
---

# Dispatch

## A cold or resumed session
Before the first spawn, commit or edit, read the recap
(`tools/session_state.py`), which names the skills to load. A turn of Ola's
with no answering commit, file or PR, and not cancelled, is pending and
comes before your own plan. List running jobs before starting one. Still unclear: ask Ola one question.

## Spawning
* Queue each item with `tools/work_pipes.py add`, which asks the triage.
* Brief each spawn and new-step resume: `tools/brief.py`; make worktrees with
  `tools/new_worktree.py`.
* Resume a persona only under about 150 k tokens of transcript; else spawn
  fresh on the increment file.
* Delete a persona's note file on reading its handback, or once it or its
  spawning session died.
* Do not ask Ola between internal steps; loop until `@tester` and
  `@reviewer` are satisfied.
* Pass handback lessons to `@orchestrator`; spawn it when `tools/duties.py`
  shows a duty owed; with no free item, that duty runs first.
* After merging a change to `CLAUDE.md` or `.claude/`, fast-forward the main
  checkout and restart before the next spawn.
* You record reviews (`docs/increments/README.md` step 4); with every
  writer slot busy you may merge append-only blocks on a prose branch. You
  write no code, the torfinn viewer's included, and no text in a persona's
  file.

## Work in flight
* One item in flight per pipe, from first spawn to merge, park or drop;
  time waiting only on Ola does not count. A second in a pipe asked for:
  warn and wait for his yes. `python3 tools/work_pipes.py next` names each
  free pipe's next; new items are chosen with Ola.
* Questions for Ola go through `tools/questions.py` (`--item` for an
  item's).

## Reporting to Ola
* Open each round with the recap; one line after each milestone. Report
  inflow only as "model inflow": `inflow.csv` plus the day's change in snow
  on the lake, never "as written".
* Answer his question first, then stop. Report only finished, verified
  results: no unwritten file, running job's number, unchecked cause,
  unasked image or jargon.
* Two or more questions or acts: one numbered sequence, each explained, with
  its default.

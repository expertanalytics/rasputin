---
name: away-mode
description: Rules while Ola is away (unattended mode). Load when the recap says it is on, when he says he is leaving, or when a guard refuses an act.
---

# Unattended mode

* Only Ola runs `tools/away.py`, in his terminal: `<duration>` starts
  it, `--back` ends it. No agent writes `<git-common-dir>/harness/`.
* When he says he is leaving, ask how long and ask him to run `away.py`.
  `tools/work_pipes.py` then holds a fallback needing no ruling or governed
  write, one still queued in the last hour; idle only when none exists.
* A refused act is already queued: never retry or work around it,
  except a refusal naming only ordinary files (no rule file, harness state
  or push), redone with Edit or Write and reported as a
  `GUARD FALSE POSITIVE:` line naming them; and a push, PR or merge whose
  sole reason has gone (head now approved, branch now granted, form now
  right).
* A branch Ola granted (`away.py --grant <branch>`) may, once per head, be
  pushed (`git push origin <sha>:refs/heads/<branch>`, or `git push private
  ...` for commits of `private/master`), opened as a PR and enqueued, or
  merged on private once green, if `@reviewer`'s last verdict approved that
  head. Grants end with the window.
* Anything else for Ola: `questions.py add --act`, then other work. Record
  each default taken, a first-question answer included, with
  `questions.py taken` at once; the first report after the window is
  `questions.py list`, its questions always through AskUserQuestion
  (at most four per call, default first). Whether to build at all waits for
  Ola. With his answers acted on and no agent or job running, tell him you
  are ready to restart: a fresh session reads the recap.

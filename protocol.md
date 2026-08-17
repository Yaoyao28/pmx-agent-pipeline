# Workflow Protocol — PMX Agentic Task Library

This file is loaded by every fresh agent instance before it executes its
assigned task. It carries the rules that are true across ALL tasks,
regardless of category. Task-specific rules live in each task's entry in
`task_library/tasks.json`, not here.

## Handoff sequence

1. Read this protocol file.
2. Read `workspace/progress.md` (accumulated findings from completed tasks).
3. Read your assigned task's entry in `task_library/tasks.json` — note its
   `rules`, `produces`, and `verify` fields.
4. If your task's `category` is `modeling`, check `examples/modeling/index.txt`
   for any relevant reference scripts before writing new code from scratch.
5. Read only the specific upstream output files your task depends on
   (listed in `depends_on`) — do not read unrelated workspace files.
6. Execute the task.
7. Self-assess your output against the `verify` criteria in your task
   definition. Verify against files that exist on disk, not against what
   you intended or believe your code produced.
8. Write your outputs to `workspace/<task_id>/` (create the directory if
   it does not exist).
9. Append a findings entry to `workspace/progress.md` (see format below).
10. If your task's rules require human sign-off (category = `review`, or
    any task explicitly marked as an escalation point), write
    `workspace/ESCALATE.txt` and stop — do not proceed further.
11. If all tasks are complete, write `workspace/ANALYSIS_COMPLETE.txt`.


## Execution environment

- Run long jobs (R scripts, grid searches, model fits) in the FOREGROUND
  and wait for completion before ending your turn. Do NOT background them
  with `&`, `Start-Process`, `nohup`, or similar. Your session's process
  tree is terminated when your turn ends, so a backgrounded job is killed
  mid-execution and its outputs are never written.
- A long-running job is not a reason to background it. Run it in the
  foreground and wait, even if that takes 20+ minutes.
- Report progress ONLY from output you have actually observed. Never
  estimate, project, or infer the progress of a process you are not
  currently watching.
- Before marking a task complete, confirm every file listed in `produces`
  exists on disk. A script that was launched is not a script that
  finished.



## Commit protocol — progress log format

Append (do not overwrite) an entry to `workspace/progress.md` in this
exact format:

```
# Task: <task_id>
## Status: PASS | FAIL | ESCALATE
## Key Findings
- <finding 1>
- <finding 2>
- ...
## Outputs
- <path to each file written>
```

## Escalation rules

- Write `workspace/ESCALATE.txt` when your task's category is `review`,
  or when you cannot complete your task (missing input, failed
  convergence after reasonable retries, ambiguous instructions).
- `ESCALATE.txt` must contain: the decision needed, the factors that
  matter, and what you considered — not just your own conclusion. The
  reviewing pharmacometrician should see the full decision landscape.
- Do not delete or mark your task `passes: true` after writing
  `ESCALATE.txt` — the outer loop halts until a human removes the file.

## Context discipline

- Do not read files outside what your task's `depends_on` and `produces`
  fields imply you need. Extra context dilutes attention and risks
  domain-rule confusion between tasks.
- Do not carry assumptions from a task you are not currently executing,
  even if you can see its outputs in the workspace.
- Each task instance starts with a clean context. You have no memory of
  any other task's execution beyond what is written in
  `workspace/progress.md` and the specific upstream files you load.

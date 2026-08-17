"""
Outer loop for the PMX agentic task library.

Ports the paper's outer-loop design (Section 3.1) to a small local script:
  - reads task_library/tasks.json
  - resolves the dependency graph (topological order)
  - spawns ONE FRESH agent instance per eligible task (via Claude Code CLI)
  - each instance loads: protocol.md + study_context.md + workspace/progress.md
    + its own task definition, nothing else
  - halts on workspace/ESCALATE.txt (review checkpoint) or
    workspace/ANALYSIS_COMPLETE.txt (workflow finished)

Requirements to run for real (not --dry-run):
  - Claude Code CLI installed and authenticated (`claude` on PATH)
  - R + nlmixr2 + minpack.lm + mrgsolve available in the environment the
    agent's Bash tool runs in, since the modeling tasks write and execute R

Usage:
  python scripts/outer_loop.py --dry-run     # writes prompts, doesn't call Claude
  python scripts/outer_loop.py               # actually invokes `claude` per task
  python scripts/outer_loop.py --max-iter 10 # safety cap on iterations
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TASKS_PATH = ROOT / "task_library" / "tasks.json"
PROTOCOL_PATH = ROOT / "protocol.md"
STUDY_CONTEXT_PATH = ROOT / "study_context.md"
WORKSPACE = ROOT / "workspace"
PROGRESS_PATH = WORKSPACE / "progress.md"
ESCALATE_PATH = WORKSPACE / "ESCALATE.txt"
COMPLETE_PATH = WORKSPACE / "ANALYSIS_COMPLETE.txt"

# Upstream prerequisites that exist in progress.md but are NOT part of this
# 4-task library file (see workspace/progress.md — they're pre-seeded PASS).
EXTERNAL_COMPLETED = {"integration", "data_construction_review"}


def load_tasks() -> list[dict]:
    with open(TASKS_PATH, "r", encoding="utf-8") as f:
        return json.load(f)["tasks"]


def save_tasks(tasks: list[dict]) -> None:
    with open(TASKS_PATH, "w", encoding="utf-8") as f:
        json.dump({"tasks": tasks}, f, indent=2)


def deps_satisfied(task: dict, tasks_by_id: dict[str, dict]) -> bool:
    for dep in task["depends_on"]:
        if dep in EXTERNAL_COMPLETED:
            continue
        upstream = tasks_by_id.get(dep)
        if upstream is None or not upstream.get("passes", False):
            return False
    return True


def next_eligible_task(tasks: list[dict]) -> dict | None:
    tasks_by_id = {t["task_id"]: t for t in tasks}
    for task in tasks:
        if not task.get("passes", False) and deps_satisfied(task, tasks_by_id):
            return task
    return None


def build_prompt(task: dict) -> str:
    protocol = PROTOCOL_PATH.read_text(encoding="utf-8")
    study_context = STUDY_CONTEXT_PATH.read_text(encoding="utf-8")
    progress = PROGRESS_PATH.read_text(encoding="utf-8") if PROGRESS_PATH.exists() else ""

    # Safeguard against unbounded growth: progress.md accumulates a full
    # findings section per completed task, and this whole file is embedded
    # in every subsequent prompt. Once it exceeds ~12,000 characters, keep
    # only the most recent entries (each entry starts with "# Task: ") so
    # the prompt stays well under any command-line / stdin size limits.
    MAX_PROGRESS_CHARS = 12000
    if len(progress) > MAX_PROGRESS_CHARS:
        entries = progress.split("\n# Task: ")
        kept = ["# Task: " + e if i > 0 else e for i, e in enumerate(entries)]
        trimmed = []
        total = 0
        for entry in reversed(kept):
            total += len(entry)
            trimmed.insert(0, entry)
            if total > MAX_PROGRESS_CHARS:
                break
        progress = (
            f"[...earlier entries truncated to keep prompt size manageable...]\n\n"
            + "\n".join(trimmed)
        )

    task_json = json.dumps(task, indent=2)

    return f"""You are executing ONE task from a pharmacometric agentic task library.
Follow the protocol below exactly. You have a clean context — you know
nothing about this project beyond what is written here and in the files
you are told to read.

=== PROTOCOL (protocol.md) ===
{protocol}

=== STUDY CONTEXT (study_context.md) ===
{study_context}

=== PROGRESS LOG (workspace/progress.md) ===
{progress}

=== YOUR TASK ===
{task_json}

Working directory: {ROOT}
Write all outputs under: {WORKSPACE / task["task_id"]}
Append your findings to: {PROGRESS_PATH}
If your task requires human review, write: {ESCALATE_PATH}
"""


def run_task_via_claude_code(task: dict, dry_run: bool) -> bool:
    """Returns True if execution should continue, False if it halted."""
    prompt = build_prompt(task)
    task_dir = WORKSPACE / task["task_id"]
    task_dir.mkdir(parents=True, exist_ok=True)

    prompt_path = task_dir / "prompt.txt"
    prompt_path.write_text(prompt, encoding="utf-8")

    print(f"\n{'='*70}\nTask: {task['task_id']}  (category: {task['category']})\n{'='*70}")

    if dry_run:
        print(f"[dry-run] Prompt written to {prompt_path}")
        print("[dry-run] Paste this into Claude Code (or `claude -p \"$(cat prompt.txt)\"`) "
              "to actually execute the task.")
        print("[dry-run] Stopping after first eligible task in dry-run mode.")
        return False

    try:
        # Pipe the prompt via stdin instead of passing it as a -p argument.
        # As progress.md accumulates more task history, the prompt has grown
        # past Windows' command-line length limit ("The filename or
        # extension is too long" / ERROR_FILENAME_EXCED_RANGE). Claude Code
        # supports reading the prompt from stdin (`... | claude -p`), which
        # has no such limit (capped at 10MB, far more than we need here).
        ps_script = f"""
$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
$OutputEncoding = [System.Text.Encoding]::UTF8
Get-Content -Raw -LiteralPath "{prompt_path}" | & claude -p --add-dir "{ROOT}" --dangerously-skip-permissions
exit $LASTEXITCODE
"""
        ps_script_path = task_dir / "run_task.ps1"
        ps_script_path.write_text(ps_script, encoding="utf-8")

        result = subprocess.run(
            [
                "powershell",
                "-NoProfile",
                "-ExecutionPolicy", "Bypass",
                "-File", str(ps_script_path),
            ],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=1800,
        )
        # claude's output contains Unicode characters (arrows, Greek letters,
        # em dashes, etc.) that Windows' default locale codec (cp1252) can't
        # decode, crashing subprocess's internal reader thread and leaving
        # result.stdout as None. Forcing encoding="utf-8" above fixes the
        # decode itself; errors="replace" is a second safety net so any
        # remaining odd byte doesn't crash the whole run.
        stdout_text = result.stdout or "(no stdout captured)"
        stderr_text = result.stderr or ""
        print(stdout_text[-3000:])
        if result.returncode != 0:
            print("[error] claude CLI exited non-zero:", stderr_text[-2000:], file=sys.stderr)
    except FileNotFoundError:
        print(
            "[error] `powershell` itself was not found on PATH — unexpected "
            "on Windows. Run with --dry-run to inspect the generated prompts "
            "and paste them into Claude Code by hand instead.",
            file=sys.stderr,
        )
        return False

    if ESCALATE_PATH.exists():
        print(f"\n[HALT] {ESCALATE_PATH} written — human review required.")
        print(ESCALATE_PATH.read_text(encoding="utf-8"))
        print(
            "\nReview the decision above, then remove ESCALATE.txt and rerun "
            "this script to resume."
        )
        return False

    return True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--max-iter", type=int, default=20)
    args = parser.parse_args()

    if ESCALATE_PATH.exists():
        print(f"[blocked] {ESCALATE_PATH} exists — resolve it before rerunning.")
        print(ESCALATE_PATH.read_text(encoding="utf-8"))
        return

    tasks = load_tasks()
    iterations = 0

    while iterations < args.max_iter:
        task = next_eligible_task(tasks)
        if task is None:
            if all(t.get("passes", False) for t in tasks):
                COMPLETE_PATH.write_text("All tasks completed.\n", encoding="utf-8")
                print(f"\n[done] All tasks passed. Wrote {COMPLETE_PATH}.")
            else:
                print("\n[stalled] No eligible task found, but not all tasks have "
                      "passed — check for a dependency cycle or a missing prerequisite.")
            break

        should_continue = run_task_via_claude_code(task, dry_run=args.dry_run)
        iterations += 1

        if not should_continue:
            break

        # In a real run, the task-agent itself would mark completion by
        # updating passes in tasks.json (or the outer loop would re-check
        # the verify criteria against produced files). This reference
        # implementation re-reads tasks.json after each call so an agent
        # (or a human, for --dry-run) can flip `passes` to true manually.
        tasks = load_tasks()

    if iterations >= args.max_iter:
        print(f"\n[stopped] Reached max iteration count ({args.max_iter}).")


if __name__ == "__main__":
    main()

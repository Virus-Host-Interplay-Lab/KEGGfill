#!/usr/bin/env python3
"""Write the enriched KGML of a run whose prompts were answered by hand.

Save each answer as responses/<pathway>.json in the run folder, only the JSON
object without a code fence. Then run

    python scripts/get_results_after_manual_prompt.py                  asks for the run
    python scripts/get_results_after_manual_prompt.py <run folder>     e.g. results/my_selection/20261202120000
    python scripts/get_results_after_manual_prompt.py <run folder> --model "<model and settings>"

This runs step 4 for all maps with an answer and saves the name of the model in
run_info.json. If more answers are added later, just run it again.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import config
from api_call import MODE_MANUAL
from kgml_writer import run_kgml_writer
from menus import LINE, ask_number, print_menu
from results import display_path, update_run_info


def read_run_info(run_dir: Path) -> dict:
    path = run_dir / "run_info.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def prompted_ids(run_dir: Path) -> list:
    """Pathway IDs in manual_prompts/."""
    folder = run_dir / config.MANUAL_PROMPTS_DIRNAME
    return sorted(path.stem for path in folder.glob("*.png"))


def answered_ids(run_dir: Path) -> list:
    """Pathway IDs in responses/."""
    folder = run_dir / config.RESPONSES_DIRNAME
    return sorted(path.stem for path in folder.glob("*.json")) if folder.is_dir() else []


def find_manual_runs(results_root: Path = config.RESULTS_DIR) -> list:
    """Run folders with manual_prompts/, newest first."""
    runs = [path.parent for path in results_root.glob(f"*/*/{config.MANUAL_PROMPTS_DIRNAME}")
            if path.is_dir()]
    return sorted(runs, key=lambda run_dir: run_dir.name, reverse=True)


def choose_run(runs: list) -> Path:
    if not runs:
        raise RuntimeError(
            f"No run folder in {display_path(config.RESULTS_DIR)}/ has "
            f"{config.MANUAL_PROMPTS_DIRNAME}/. Start a run with scripts/run_KEGGfill.py "
            f"and choose another LLM, or give the run folder."
        )
    items = []
    for run_dir in runs:
        n_prompts, n_answers = len(prompted_ids(run_dir)), len(answered_ids(run_dir))
        items.append(f"{display_path(run_dir)}  {n_answers} of {n_prompts} map(s) answered")
    print_menu("Which run should get its enriched KGML?", items)
    return runs[ask_number("Enter choice", len(runs)) - 1]


def resolve_run_dir(target: str | None) -> Path:
    run_dir = (Path(target) if target else choose_run(find_manual_runs())).resolve()
    if not run_dir.is_dir():
        raise RuntimeError(f"Run folder not found: {run_dir}")
    if not (run_dir / config.ORIGINAL_KGML_DIRNAME).is_dir():
        raise RuntimeError(
            f"{display_path(run_dir)} has no {config.ORIGINAL_KGML_DIRNAME}/; "
            f"this does not look like a KEGGfill run folder."
        )
    if not (run_dir / config.MANUAL_PROMPTS_DIRNAME).is_dir():
        raise RuntimeError(
            f"{display_path(run_dir)} has no {config.MANUAL_PROMPTS_DIRNAME}/; it was not "
            f"answered by hand. For a Claude API run use scripts/get_results_from_API.py."
        )
    return run_dir


def collect_answers(run_dir: Path) -> tuple:
    """Print and return which maps have an answer and which are missing."""
    print("\n" + LINE)
    print("STEP 3 - ANSWERS GIVEN BY HAND")
    print(LINE)
    prompted, answered = prompted_ids(run_dir), answered_ids(run_dir)
    missing = [pid for pid in prompted if pid not in answered]
    extra = [pid for pid in answered if pid not in prompted]

    print(f"Answers:  {len(answered) - len(extra)} of {len(prompted)} map(s) "
          f"in {display_path(run_dir / config.RESPONSES_DIRNAME)}/")
    if missing:
        print(f"Missing:  {', '.join(missing)}")
    if extra:
        print(f"Not in {config.MANUAL_PROMPTS_DIRNAME}/: {', '.join(extra)}")
    return prompted, answered, missing


def ask_model(previous: str | None) -> str:
    """Ask for the model, Enter keeps the previous name."""
    print("\nWhich model gave the answers? Give the name, the version and the settings")
    print('that matter, e.g. "<model> <version>, thinking on, web search off".')
    if previous:
        print(f"Press Enter to keep: {previous}")
    while True:
        answer = input("Model: ").strip()
        if answer or previous:
            return answer or previous
        print("Please enter the model.")


def note_answers(run_dir: Path, prompted: list, answered: list, missing: list,
                 model: str) -> None:
    """Write manual_answers to run_info.json."""
    previous = read_run_info(run_dir).get("manual_answers", {}).get("answered_by")
    if previous and previous != model:
        print(f"Note: model in run_info.json changed from {previous!r} to {model!r}.")
    update_run_info(run_dir, "manual_answers", {
        "mode": MODE_MANUAL,
        "answered_by": model,
        "responses": display_path(run_dir / config.RESPONSES_DIRNAME),
        "collected": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "n_prompts": len(prompted),
        "answered": answered,
        "missing": missing,
    })


def main(argv: list | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Run step 4 on the answers saved in responses/ of a run answered by hand.")
    parser.add_argument("run_dir", nargs="?", help="run folder, e.g. results/my_selection/20261202120000")
    parser.add_argument("--model", help="model and settings used for the answers")
    args = parser.parse_args(argv)

    run_dir = resolve_run_dir(args.run_dir)
    print(f"Run folder: {display_path(run_dir)}")

    prompted, answered, missing = collect_answers(run_dir)
    if not answered:
        raise RuntimeError(
            f"No answers yet. Save each answer as "
            f"{display_path(run_dir / config.RESPONSES_DIRNAME)}/<pathway>.json and start "
            f"the script again."
        )
    previous = read_run_info(run_dir).get("manual_answers", {}).get("answered_by")
    model = (args.model or "").strip() or ask_model(previous)
    note_answers(run_dir, prompted, answered, missing, model)

    start = time.perf_counter()
    result = run_kgml_writer(run_dir)

    skipped = [pid for pid, status in result.maps.items() if status not in ("enriched", "unchanged")]
    print("\n" + "=" * 60)
    print(f"Done in {time.perf_counter() - start:.1f} s. Results: {display_path(run_dir)}/")
    print(f"Answered by: {model}")
    if skipped:
        print(f"Skipped by step 4: {', '.join(skipped)} (reason in the lines above)")
    print("=" * 60)


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.")
        sys.exit(130)
    except RuntimeError as exc:
        print(f"\n{exc}")
        sys.exit(1)

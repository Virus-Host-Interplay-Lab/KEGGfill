#!/usr/bin/env python3
"""Fetch the results of a batch that was already submitted to the Claude API.

For runs that were stopped while waiting for the batch in step 3. The batch keeps
running at Anthropic and the results are available for 29 days. Nothing is sent
again.

    python scripts/get_results_from_API.py                   asks for the run
    python scripts/get_results_from_API.py <run folder>      e.g. results/my_selection/20261202120000
    python scripts/get_results_from_API.py <batch ID>
    python scripts/get_results_from_API.py <batch ID> --run-dir <run folder>
                                                             if run_info.json has no batch ID

Waits until the batch has ended, saves the results as in step 3 and runs step 4.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import config
from api_call import (
    MODE_API,
    collect_batch,
    find_api_key,
    make_client,
    read_batch_requests,
    summarise_answers,
)
from kgml_writer import run_kgml_writer
from menus import LINE, ask_number, print_menu
from results import display_path, update_run_info

BATCH_ID_PREFIX = "msgbatch_"


def read_run_info(run_dir: Path) -> dict:
    path = run_dir / "run_info.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def find_api_runs(results_root: Path = config.RESULTS_DIR) -> list:
    """Run folders with a batch ID and their api_call section."""
    runs = []
    for info_path in sorted(results_root.glob("*/*/run_info.json")):
        section = read_run_info(info_path.parent).get("api_call", {})
        if section.get("batch_id"):
            runs.append((info_path.parent, section))
    return runs


def choose_run(runs: list) -> Path:
    """Ask for a run, those not fetched yet are listed first."""
    if not runs:
        raise RuntimeError(
            f"No run folder in {display_path(config.RESULTS_DIR)}/ has a batch ID in its "
            f"run_info.json. Give the batch ID and the run folder: "
            f"get_results_from_API.py <batch ID> --run-dir <run folder>"
        )
    runs = sorted(runs, key=lambda run: "ended" in run[1])
    items = []
    for run_dir, section in runs:
        state = f"fetched {section['ended']}" if "ended" in section else "not fetched"
        items.append(
            f"{display_path(run_dir)}  {section.get('n_requests', '?')} request(s), "
            f"submitted {section.get('submitted', '?')}, {state}"
        )
    print_menu("Which run should get its results?", items)
    return runs[ask_number("Enter choice", len(runs)) - 1][0]


def run_dir_for_batch(batch_id: str, results_root: Path = config.RESULTS_DIR) -> Path:
    for run_dir, section in find_api_runs(results_root):
        if section["batch_id"] == batch_id:
            return run_dir
    raise RuntimeError(
        f"No run folder in {display_path(results_root)}/ belongs to batch {batch_id}. "
        f"Give the folder as well: get_results_from_API.py {batch_id} --run-dir <run folder>"
    )


def resolve_target(target: str | None, run_dir_arg: str | None) -> tuple:
    """Run folder and batch ID from the arguments, otherwise ask."""
    if target and target.startswith(BATCH_ID_PREFIX):
        batch_id = target
        run_dir = Path(run_dir_arg) if run_dir_arg else run_dir_for_batch(batch_id)
    else:
        if target and run_dir_arg:
            raise RuntimeError("--run-dir is only needed together with a batch ID.")
        run_dir = Path(target or run_dir_arg) if (target or run_dir_arg) else choose_run(find_api_runs())
        batch_id = read_run_info(run_dir).get("api_call", {}).get("batch_id")
        if not batch_id:
            raise RuntimeError(
                f"{display_path(run_dir / 'run_info.json')} has no batch ID. Give it as well: "
                f"get_results_from_API.py <batch ID> --run-dir {display_path(run_dir)}"
            )

    run_dir = run_dir.resolve()
    if not run_dir.is_dir():
        raise RuntimeError(f"Run folder not found: {run_dir}")
    if not (run_dir / config.ORIGINAL_KGML_DIRNAME).is_dir():
        raise RuntimeError(
            f"{display_path(run_dir)} has no {config.ORIGINAL_KGML_DIRNAME}/; "
            f"this does not look like a KEGGfill run folder."
        )
    return run_dir, batch_id


def pathway_ids_of_run(run_dir: Path) -> list:
    """Pathway IDs in batch_requests.jsonl."""
    path = run_dir / config.BATCH_REQUESTS_FILENAME
    return [request["custom_id"] for request in read_batch_requests(path)] if path.exists() else []


def note_batch_id(run_dir: Path, batch_id: str, batch) -> None:
    """Add the batch ID to run_info.json if it is missing or different."""
    section = read_run_info(run_dir).get("api_call", {})
    if section.get("batch_id") == batch_id:
        return
    if section.get("batch_id"):
        print(f"Note: batch ID in run_info.json changed from {section['batch_id']} to {batch_id}.")
    update_run_info(run_dir, "api_call", {
        "mode": MODE_API,
        "model": config.MODEL,
        "batch_id": batch_id,
        "submitted": batch.created_at.astimezone().strftime("%Y-%m-%d %H:%M:%S"),
        "n_requests": sum(getattr(batch.request_counts, name) for name in
                          ("processing", "succeeded", "errored", "canceled", "expired")),
    })


def confirm_refetch(run_dir: Path) -> bool:
    section = read_run_info(run_dir).get("api_call", {})
    if "ended" not in section:
        return True
    print_menu(
        f"The results of this run were already fetched on {section['ended']}.",
        [
            "Fetch them again (overwrites batch_results.jsonl, responses/ and the step 4 output)",
            "Stop",
        ],
    )
    return ask_number("Enter choice", 2) == 1


def main(argv: list | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Fetch the results of a submitted batch and run step 4.")
    parser.add_argument("target", nargs="?", help="run folder or batch ID (msgbatch_...)")
    parser.add_argument("--run-dir", help="run folder the batch belongs to")
    args = parser.parse_args(argv)

    run_dir, batch_id = resolve_target(args.target, args.run_dir)
    print(f"Run folder: {display_path(run_dir)}")
    print(f"Batch:      {batch_id}")
    if not confirm_refetch(run_dir):
        return

    api_key, source = find_api_key()
    if api_key is None:
        raise RuntimeError(
            f"No API key found. Add it to {display_path(config.CREDENTIALS_PATH)} "
            f"or set the environment variable ANTHROPIC_API_KEY."
        )
    print(f"API key:    found in {source}.")
    client = make_client(api_key)

    import anthropic

    try:
        batch = client.messages.batches.retrieve(batch_id)
    except anthropic.NotFoundError:
        raise RuntimeError(
            f"Batch {batch_id} was not found. It may belong to another workspace or API key."
        ) from None
    note_batch_id(run_dir, batch_id, batch)

    print("\n" + LINE)
    print("STEP 3 - API CALL (results of the submitted batch)")
    print(LINE)
    start = time.perf_counter()
    responses_dir = run_dir / config.RESPONSES_DIRNAME
    try:
        rows = collect_batch(client, run_dir, batch_id, responses_dir)
    except anthropic.NotFoundError:
        raise RuntimeError(
            f"The results of batch {batch_id} are no longer available "
            f"(they are kept for 29 days after submission)."
        ) from None
    answers = summarise_answers(rows, responses_dir, pathway_ids_of_run(run_dir)
                                or [row["pathway_id"] for row in rows])

    run_kgml_writer(run_dir)

    print("\n" + "=" * 60)
    print(f"Done in {time.perf_counter() - start:.1f} s. Results: {display_path(run_dir)}/")
    if answers.missing:
        print(f"Not answered: {', '.join(answers.missing)}")
    print("=" * 60)


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled. Start the script again later to fetch the results.")
        sys.exit(130)
    except RuntimeError as exc:
        print(f"\n{exc}")
        sys.exit(1)

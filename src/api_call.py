"""Step 3: send the requests to the Claude API as one Message Batch and save the answers.

choose_mode (Claude API or another LLM) is called in step 2, which saves different
files for the two.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path

import config
from menus import LINE, ask_number, print_menu
from results import display_path, update_run_info

MODE_API = "claude_api"
MODE_MANUAL = "manual"
KEY_NAME = "ANTHROPIC_API_KEY"


@dataclass
class ApiCallResult:
    """Result of step 3."""

    mode: str
    responses_dir: Path
    answered: list = field(default_factory=list)   # pathway IDs
    missing: list = field(default_factory=list)


def select_mode(n_requests: int) -> str:
    """Ask for the Claude API or another LLM."""
    print_menu(
        "How should the prompts be answered?",
        [
            (
                f"Claude API: send {n_requests} request(s) as one batch to {config.MODEL}, "
                f"effort {config.EFFORT} (costs money; needs an API key in credentials.env)"
            ),
            (
                "Another LLM, by hand: save prompt + image per map in the results folder "
                "(no API)"
            ),
        ],
    )
    mode = MODE_API if ask_number("Enter choice", 2) == 1 else MODE_MANUAL
    print(f"\nSelected: {'Claude API' if mode == MODE_API else 'another LLM, by hand'}")
    return mode


def choose_mode(n_requests: int) -> str:
    """Ask for the mode. Without an API key the user can switch to manual prompts."""
    mode = select_mode(n_requests)
    if mode == MODE_API and get_api_key_or_none() is None:
        print("\nContinuing without the API.")
        return MODE_MANUAL
    return mode


def read_credentials(path: Path) -> dict:
    """Read KEY=value lines, skip comments."""
    values = {}
    if not path.exists():
        return values
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        values[key.strip()] = value.strip().strip('"').strip("'")
    return values


def find_api_key(path: Path | None = None, environ=None) -> tuple:
    """API key and its source, from credentials.env or else the environment variable."""
    path = path or config.CREDENTIALS_PATH
    environ = os.environ if environ is None else environ
    key = read_credentials(path).get(KEY_NAME, "")
    if key:
        return key, display_path(path)
    if environ.get(KEY_NAME):
        return environ[KEY_NAME], f"environment variable {KEY_NAME}"
    return None, ""


def get_api_key_or_none(path: Path | None = None, template: Path | None = None):
    """Find the API key. If there is none, ask the user to add it.

    Returns None if the user continues without the API.
    """
    path = path or config.CREDENTIALS_PATH
    template = template or config.CREDENTIALS_TEMPLATE_PATH
    while True:
        key, source = find_api_key(path)
        if key:
            print(f"API key: found in {source}.")
            return key
        if not path.exists() and template.exists():
            shutil.copy(template, path)
            print(f"\nCreated {display_path(path)} from the template.")
        print(
            f"\nNo API key found. Paste your key after '{KEY_NAME}=' in "
            f"{display_path(path)} and save the file (it is git-ignored), "
            f"or set the environment variable {KEY_NAME}."
        )
        print_menu("What now?", [
            "I added the key, check again",
            "Continue without the API: save the prompts for another LLM",
        ])
        if ask_number("Enter choice", 2) == 2:
            return None


def read_batch_requests(path: Path) -> list:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line]


def make_client(api_key: str):
    import anthropic  # only needed for the API

    return anthropic.Anthropic(api_key=api_key)


def wait_for_batch(client, batch_id: str, interval: float = config.BATCH_POLL_INTERVAL_S,
                   sleep=None):
    """Check the batch every interval seconds until it has ended."""
    sleep = sleep or time.sleep
    while True:
        batch = client.messages.batches.retrieve(batch_id)
        counts = batch.request_counts
        print(
            f"  {time.strftime('%H:%M:%S')}  {batch.processing_status:<12} "
            f"processing {counts.processing}, succeeded {counts.succeeded}, "
            f"errored {counts.errored}, canceled {counts.canceled}, expired {counts.expired}"
        )
        if batch.processing_status == "ended":
            return batch
        sleep(interval)


def parse_answer(message) -> tuple:
    """Answer and status of one message. The answer is None if it cannot be used."""
    if message.stop_reason == "refusal":
        return None, "refused"
    if message.stop_reason == "max_tokens":
        return None, "truncated"
    text = next((block.text for block in message.content if block.type == "text"), None)
    if text is None:
        return None, "no_text"
    try:
        answer = json.loads(text)
    except json.JSONDecodeError:
        return None, "invalid_json"
    if not isinstance(answer, dict):
        return None, "invalid_json"
    return answer, "answered"


def save_batch_results(client, batch_id: str, run_dir: Path, responses_dir: Path) -> list:
    """Save the raw results and responses/<pathway>.json for each answered map.

    Returns one row per map with status and token counts.
    """
    rows = []
    raw_path = run_dir / config.BATCH_RESULTS_FILENAME
    with raw_path.open("w", encoding="utf-8") as raw:
        for item in client.messages.batches.results(batch_id):
            raw.write(json.dumps(item.to_dict(), ensure_ascii=False) + "\n")
            row = {"pathway_id": item.custom_id, "result": item.result.type}
            if item.result.type == "succeeded":
                message = item.result.message
                answer, status = parse_answer(message)
                row.update(
                    status=status,
                    stop_reason=message.stop_reason,
                    input_tokens=message.usage.input_tokens,
                    output_tokens=message.usage.output_tokens,
                )
                if answer is not None:
                    responses_dir.mkdir(parents=True, exist_ok=True)
                    (responses_dir / f"{item.custom_id}.json").write_text(
                        json.dumps(answer, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
                    )
            else:
                row["status"] = item.result.type  # errored | canceled | expired
                if item.result.type == "errored":
                    row["error"] = item.result.error.error.message
            rows.append(row)
    return rows


def submit_batch(client, run_dir: Path, requests_path: Path) -> str:
    """Send batch_requests.jsonl and return the batch ID."""
    size = requests_path.stat().st_size
    if size > config.BATCH_MAX_BYTES:
        raise ValueError(
            f"{display_path(requests_path)} has {size / 1e6:.0f} MB; one batch takes at most "
            f"{config.BATCH_MAX_BYTES / 1e6:.0f} MB."
        )
    requests = read_batch_requests(requests_path)
    batch = client.messages.batches.create(requests=requests)
    update_run_info(run_dir, "api_call", {
        "mode": MODE_API,
        "model": config.MODEL,
        "batch_id": batch.id,
        "submitted": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n_requests": len(requests),
    })
    print(f"\nBatch {batch.id} submitted ({len(requests)} request(s)).")
    return batch.id


def collect_batch(client, run_dir: Path, batch_id: str, responses_dir: Path,
                  interval: float = config.BATCH_POLL_INTERVAL_S, sleep=None) -> list:
    """Wait for the batch and save its results."""
    print(
        f"Checking every {interval:.0f} s. Most batches end within an hour, at the latest "
        f"after 24 h. You can stop waiting with Ctrl+C, the batch keeps running at Anthropic."
    )
    try:
        wait_for_batch(client, batch_id, interval, sleep)
    except KeyboardInterrupt:
        print(
            f"\nStopped waiting. Batch {batch_id} keeps running at Anthropic, its results are "
            f"available for 29 days. The batch ID is in run_info.json."
        )
        raise

    rows = save_batch_results(client, batch_id, run_dir, responses_dir)
    info_path = run_dir / "run_info.json"
    info = json.loads(info_path.read_text(encoding="utf-8")) if info_path.exists() else {}
    section = info.get("api_call", {"mode": MODE_API, "batch_id": batch_id})
    section.update(
        ended=time.strftime("%Y-%m-%d %H:%M:%S"),
        results_file=display_path(run_dir / config.BATCH_RESULTS_FILENAME),
        input_tokens=sum(r.get("input_tokens", 0) for r in rows),
        output_tokens=sum(r.get("output_tokens", 0) for r in rows),
        maps=rows,
    )
    update_run_info(run_dir, "api_call", section)
    for row in rows:
        detail = (
            f"{row['input_tokens']:,} in / {row['output_tokens']:,} out tokens"
            if "input_tokens" in row else row.get("error", "")
        )
        print(f"  {row['pathway_id']:<10} {row['status']:<13} {detail}")
    return rows


def run_claude_api(client, run_dir: Path, requests_path: Path, responses_dir: Path,
                   interval: float = config.BATCH_POLL_INTERVAL_S, sleep=None) -> list:
    batch_id = submit_batch(client, run_dir, requests_path)
    return collect_batch(client, run_dir, batch_id, responses_dir, interval, sleep)


def summarise_answers(rows: list, responses_dir: Path, pathway_ids: list) -> ApiCallResult:
    answered = [r["pathway_id"] for r in rows if r["status"] == "answered"]
    print(f"\nAPI call: {len(answered)} of {len(pathway_ids)} map(s) answered.")
    if answered:
        print(f"Answers:  {display_path(responses_dir)}/")
    return ApiCallResult(
        MODE_API, responses_dir, answered,
        missing=[pid for pid in pathway_ids if pid not in answered],
    )


def run_api_call(run_dir: Path, batch, client_factory=make_client) -> ApiCallResult:
    """Run step 3. Prompts for another LLM are not sent."""
    responses_dir = run_dir / config.RESPONSES_DIRNAME
    if batch.mode != MODE_API:
        return ApiCallResult(batch.mode, responses_dir, missing=list(batch.pathway_ids))

    print("\n" + LINE)
    print("STEP 3 - API CALL")
    print(LINE)
    api_key, source = find_api_key()
    if api_key is None:
        raise RuntimeError(
            f"No API key found. Add it to {display_path(config.CREDENTIALS_PATH)} "
            f"and start the run again."
        )
    print(f"API key: found in {source}.")
    rows = run_claude_api(client_factory(api_key), run_dir, batch.requests_path, responses_dir)
    return summarise_answers(rows, responses_dir, batch.pathway_ids)

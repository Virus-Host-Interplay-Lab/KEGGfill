#!/usr/bin/env python3
"""Run the KEGGfill pipeline.

    python scripts/run_KEGGfill.py

Step 1  select the pathways, download KGML and map images
Step 2  build the prompts
Step 3  send them to the Claude API and save the answers
Step 4  check the answers and write the enriched KGML

With another LLM the script stops after step 2. Save its answers in responses/
and run scripts/get_results_after_manual_prompt.py for step 4.

The settings are in src/config.py. Results are saved in
results/<data name>/<timestamp>/.
"""

from __future__ import annotations

import sys
import time
from datetime import datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from api_call import MODE_API, MODE_MANUAL, run_api_call
from config import TIMESTAMP_FORMAT
from data_loader import run_data_loader
from kgml_writer import run_kgml_writer
from prompt_preparation import run_prompt_preparation


def main() -> dict:
    timestamp = datetime.now().strftime(TIMESTAMP_FORMAT)
    start = time.perf_counter()
    print(f"KEGGfill run {timestamp}")

    data = run_data_loader(timestamp=timestamp)
    batch = run_prompt_preparation(data)
    # steps 3 and 4 only with the Claude API
    answers = run_api_call(data.run_dir, batch)
    enriched = run_kgml_writer(data.run_dir) if answers.mode == MODE_API else None

    duration = time.perf_counter() - start
    print("\n" + "=" * 60)
    print(f"Done in {duration:.1f} s. Results: {data.run_dir.relative_to(REPO_ROOT)}/")
    if answers.mode == MODE_MANUAL:
        print("Next: give the prompts in manual_prompts/ to the LLM of your choice")
        print("(see manual_prompts/README.md), save the answers in responses/ and run")
        print(f"python scripts/get_results_after_manual_prompt.py {data.run_dir.relative_to(REPO_ROOT)}")
    print("=" * 60)
    return {"data": data, "batch": batch, "answers": answers, "enriched": enriched}


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.")
        sys.exit(130)
    except RuntimeError as exc:  # e.g. no API key
        print(f"\n{exc}")
        sys.exit(1)

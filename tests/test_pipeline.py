"""Check that the KEGG REST API answers and that the pipeline runs for one map.

Needs internet access. The Claude API is not used, step 4 gets a made-up answer.
"""

from __future__ import annotations

import json
import subprocess
import sys

import config
from api_call import MODE_MANUAL, run_api_call
from data_loader import kegg_get, run_data_loader
from kgml_writer import run_kgml_writer
from prompt_preparation import run_prompt_preparation

PATHWAY_ID = "hsa04115"
ANSWER = {
    "processes": [{
        "id": "P1", "label": "Test label", "kind": "process",
        "x": 1, "y": 1, "width": 2, "height": 2, "region": [],
        "confidence": "high", "evidence": "made up for this test",
    }],
    "edges": [],
    "notes": "",
}


def test_kegg_api_answers():
    text = kegg_get("info/pathway").decode("utf-8")
    assert "pathway" in text.lower()


def test_run_script_starts():
    """Without input the script stops at its first question."""
    result = subprocess.run(
        [sys.executable, str(config.REPO_ROOT / "scripts" / "run_KEGGfill.py")],
        input="", capture_output=True, text=True, timeout=60, check=False,
    )
    assert "STEP 1 - DATA LOADER" in result.stdout
    assert result.returncode == 130


def test_pipeline_runs_for_one_map(tmp_path, monkeypatch):
    """All steps in a temporary folder, nothing is sent in step 3."""
    data_dir = tmp_path / "data"
    selection = data_dir / "one_map" / "pathways.csv"
    selection.parent.mkdir(parents=True)
    selection.write_text(f"{config.PATHWAY_ID_COLUMN}\n{PATHWAY_ID}\n", encoding="utf-8")
    replies = iter(["2", "1"])  # selection, first folder
    monkeypatch.setattr("builtins.input", lambda prompt="": next(replies))

    data = run_data_loader(
        timestamp="20260101000000",
        data_dir=data_dir,
        cache_dir=tmp_path / "kegg",
        results_root=tmp_path / "results",
    )
    run_dir = data.run_dir
    assert [p.pathway_id for p in data.usable] == [PATHWAY_ID]
    assert (run_dir / "original_kgml" / f"{PATHWAY_ID}.kgml").is_file()

    batch = run_prompt_preparation(data, mode=MODE_MANUAL)
    assert (run_dir / "manual_prompts" / f"{PATHWAY_ID}_prompt.txt").is_file()
    assert (run_dir / "manual_prompts" / f"{PATHWAY_ID}.png").is_file()

    answers = run_api_call(run_dir, batch)
    assert answers.mode == MODE_MANUAL

    responses = run_dir / config.RESPONSES_DIRNAME
    responses.mkdir()
    (responses / f"{PATHWAY_ID}.json").write_text(json.dumps(ANSWER), encoding="utf-8")
    run_kgml_writer(run_dir)
    assert (run_dir / "enriched_kgml" / f"{PATHWAY_ID}.kgml").is_file()
    assert (run_dir / "enrichments.csv").is_file()

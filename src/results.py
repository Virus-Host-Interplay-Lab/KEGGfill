"""Run folder results/<data name>/<timestamp>/ and its run_info.json."""

from __future__ import annotations

import json
from pathlib import Path

import config


def build_run_dir(data_name: str, timestamp: str, results_root: Path = config.RESULTS_DIR) -> Path:
    run_dir = results_root / data_name / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)
    return run_dir


def build_subdir(run_dir: Path, name: str) -> Path:
    subdir = run_dir / name
    subdir.mkdir(parents=True, exist_ok=True)
    return subdir


def display_path(path: Path) -> str:
    """Path relative to the repository, if it is in there."""
    try:
        return path.resolve().relative_to(config.REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def update_run_info(run_dir: Path, section_name: str, section: dict) -> None:
    """Add or replace one section of run_info.json."""
    path = run_dir / "run_info.json"
    info = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    info[section_name] = section
    path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")

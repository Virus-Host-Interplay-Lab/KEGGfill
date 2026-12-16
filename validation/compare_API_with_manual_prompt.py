#!/usr/bin/env python3
"""Compare the answers of a Claude API run with those of a manual-prompt run.

    python validation/compare_API_with_manual_prompt.py                        asks for both runs
    python validation/compare_API_with_manual_prompt.py <API run> <manual run>

Compares the files in responses/ and prints for each map which boxes (processes) and
edges are in both runs or only in one of them. Maps with an answer in only one run are
left out. The tables go to validation/output/compare_<API run>_vs_<manual run>/.

Boxes are the same if the centre of one is inside the other and the labels are equal
without spaces and case. Edges are the same if they have the same source and target.
Differences in kind, arrow head, line style and the other fields are only listed.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import textwrap
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
for folder in (REPO_ROOT / "src", REPO_ROOT / "validation"):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from validate import OUTPUT_DIR, shown, write_csv

from config import ORIGINAL_KGML_DIRNAME, RESPONSES_DIRNAME, RESULTS_DIR
from menus import ask_number, print_menu

API_MODE = "claude_api"
MANUAL_MODE = "manual"
SIDE_NAMES = {API_MODE: "API", MANUAL_MODE: "manual"}

BOX_FIELDS = ["label", "kind"]
EDGE_FIELDS = ["arrow_head", "line_style", "through_dna", "on_entry", "linkage"]
BOTH, ONLY_API, ONLY_MANUAL = "both", "only API", "only manual"

BOX_COLUMNS = [
    "pathway_id", "found_in", "api_id", "manual_id", "api_label", "manual_label",
    "api_kind", "manual_kind", "api_x", "api_y", "manual_x", "manual_y", "differs",
]
EDGE_COLUMNS = (
    ["pathway_id", "found_in", "source", "target",
     "api_source", "api_target", "manual_source", "manual_target"]
    + [f"{side}_{name}" for name in EDGE_FIELDS for side in ("api", "manual")]
    + ["differs"]
)
COUNTS = ["api", "manual", "both", "only_api", "only_manual"]
SUMMARY_COLUMNS = (
    ["pathway_id", "name", "same_original_kgml"]
    + [f"boxes_{c}" for c in COUNTS] + [f"edges_{c}" for c in COUNTS]
)


# Runs

def run_info(run_dir: Path) -> dict:
    path = run_dir / "run_info.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}


def run_mode(run_dir: Path) -> str:
    return run_info(run_dir).get("prompt_preparation", {}).get("mode", "")


def describe_run(run_dir: Path) -> str:
    """Number of answers and the model."""
    info = run_info(run_dir)
    n_answers = len(list((run_dir / RESPONSES_DIRNAME).glob("*.json")))
    answered_by = (
        info.get("manual_answers", {}).get("answered_by")
        or info.get("api_call", {}).get("model")
        or info.get("prompt_preparation", {}).get("model", "")
    )
    text = f"{n_answers} answer{'s' if n_answers != 1 else ''}"
    return f"{text}, {answered_by}" if answered_by else text


def select_run(mode: str, question: str) -> Path:
    """Ask for a results folder and, if it has several runs, for one of them."""
    runs: dict[str, list[Path]] = defaultdict(list)
    for responses_dir in sorted(RESULTS_DIR.glob(f"*/*/{RESPONSES_DIRNAME}")):
        if run_mode(responses_dir.parent) == mode:
            runs[responses_dir.parent.parent.name].append(responses_dir.parent)
    if not runs:
        raise RuntimeError(
            f"No {SIDE_NAMES[mode]} run with {RESPONSES_DIRNAME}/ in {shown(RESULTS_DIR)}/"
        )

    names = sorted(runs)
    print_menu(
        question,
        [f"{name} ({len(runs[name])} run{'s' if len(runs[name]) > 1 else ''})" for name in names],
    )
    name = names[ask_number("Enter folder number", len(names)) - 1]

    folder_runs = sorted(runs[name], key=lambda path: path.name, reverse=True)
    if len(folder_runs) == 1:
        run_dir = folder_runs[0]
    else:
        print_menu(f"Runs in '{name}', newest first:",
                   [f"{r.name} ({describe_run(r)})" for r in folder_runs])
        run_dir = folder_runs[ask_number("Enter run number", len(folder_runs)) - 1]
    print(f"\nSelected: {shown(run_dir)} ({describe_run(run_dir)})")
    return run_dir


def run_from_argument(argument: str, mode: str) -> Path:
    run_dir = Path(argument).resolve()
    if not (run_dir / RESPONSES_DIRNAME).is_dir():
        raise RuntimeError(f"No {RESPONSES_DIRNAME}/ in {run_dir}")
    if run_mode(run_dir) != mode:
        print(f"Note: run_info.json of {shown(run_dir)} gives mode "
              f"'{run_mode(run_dir) or 'nothing'}', not '{mode}'.")
    return run_dir


def find_runs(args: list[str]) -> tuple[Path, Path]:
    if len(args) == 2:
        return run_from_argument(args[0], API_MODE), run_from_argument(args[1], MANUAL_MODE)
    if args:
        raise RuntimeError("Give both runs (API run first, then the manual run) or none.")
    api_run = select_run(API_MODE, "Which results are the Claude API run?")
    manual_run = select_run(MANUAL_MODE, "Which results are the manual-prompt run?")
    return api_run, manual_run


def answered(run_dir: Path) -> set[str]:
    return {path.stem for path in (run_dir / RESPONSES_DIRNAME).glob("*.json")}


def pathways_of_run(run_dir: Path) -> dict[str, str]:
    """Names of all maps of the run by pathway id."""
    path = run_dir / "pathways.csv"
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["pathway_id"]: row.get("name", "") for row in csv.DictReader(handle)}


def read_answer(run_dir: Path, pathway_id: str) -> dict | None:
    try:
        return json.loads((run_dir / RESPONSES_DIRNAME / f"{pathway_id}.json").read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None


def entry_names(kgml_path: Path) -> dict[str, str]:
    """First name of each entry by entry id."""
    if not kgml_path.is_file():
        return {}
    names = {}
    for entry in ET.parse(kgml_path).getroot().iter("entry"):
        graphics = entry.find("graphics")
        name = graphics.get("name", "") if graphics is not None else ""
        names[entry.get("id")] = name.split(",")[0].strip() or entry.get("name", "")
    return names


def same_original_kgml(api_run: Path, manual_run: Path, pathway_id: str) -> bool:
    api_kgml = api_run / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml"
    manual_kgml = manual_run / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml"
    return (api_kgml.is_file() and manual_kgml.is_file()
            and api_kgml.read_bytes() == manual_kgml.read_bytes())


# Boxes

def same_label(a: str, b: str) -> bool:
    return re.sub(r"\s+", "", a).lower() == re.sub(r"\s+", "", b).lower()


def centre_inside(a: dict, b: dict) -> bool:
    return abs(a["x"] - b["x"]) <= b["width"] / 2 and abs(a["y"] - b["y"]) <= b["height"] / 2


def pair_boxes(api_boxes: list[dict], manual_boxes: list[dict]) -> dict[str, str]:
    """Pair the boxes of both runs, closest first. Returns the manual id by API id."""
    candidates = []
    for a in api_boxes:
        for m in manual_boxes:
            if (centre_inside(a, m) or centre_inside(m, a)) and same_label(a["label"], m["label"]):
                distance = (a["x"] - m["x"]) ** 2 + (a["y"] - m["y"]) ** 2
                candidates.append((distance, a["id"], m["id"]))
    pairs: dict[str, str] = {}
    for _, api_id, manual_id in sorted(candidates):
        if api_id not in pairs and manual_id not in pairs.values():
            pairs[api_id] = manual_id
    return dict(sorted(pairs.items(), key=lambda pair: id_number(pair[0])))


def id_number(box_id: str) -> int:
    """'P12' gives 12."""
    digits = re.sub(r"\D", "", box_id)
    return int(digits) if digits else 0


def compare_boxes(pathway_id: str, api_boxes: list[dict], manual_boxes: list[dict],
                  pairs: dict[str, str]) -> list[dict]:
    api_by_id = {box["id"]: box for box in api_boxes}
    manual_by_id = {box["id"]: box for box in manual_boxes}
    rows = []
    for api_id, manual_id in pairs.items():
        rows.append(box_row(pathway_id, BOTH, api_by_id[api_id], manual_by_id[manual_id]))
    rows += [box_row(pathway_id, ONLY_API, box, None)
             for box in api_boxes if box["id"] not in pairs]
    rows += [box_row(pathway_id, ONLY_MANUAL, None, box)
             for box in manual_boxes if box["id"] not in pairs.values()]
    return rows


def box_row(pathway_id: str, found_in: str, api: dict | None, manual: dict | None) -> dict:
    row = {"pathway_id": pathway_id, "found_in": found_in}
    for side, box in (("api", api), ("manual", manual)):
        for name in ("id", "label", "kind", "x", "y"):
            row[f"{side}_{name}"] = box[name] if box else ""
    row["differs"] = differences(api, manual, BOX_FIELDS) if api and manual else ""
    return row


def differences(api: dict, manual: dict, fields: list[str]) -> str:
    """Fields that differ, with the values of both runs."""
    return "; ".join(
        f"{name} {api.get(name)!r} / {manual.get(name)!r}"
        for name in fields if api.get(name) != manual.get(name)
    )


# Edges

def node_key(node: dict, to_api_box: dict[str, str] | None) -> tuple[str, str]:
    """Key to find the same node in both runs, to_api_box is None for the API run."""
    if node["kind"] == "entry":
        return ("entry", node["id"])
    if to_api_box is None:
        return ("box", node["id"])
    if node["id"] in to_api_box:
        return ("box", to_api_box[node["id"]])
    return ("manual box", node["id"])


def edge_key(edge: dict, to_api_box: dict[str, str] | None) -> tuple:
    return (node_key(edge["source"], to_api_box), node_key(edge["target"], to_api_box))


def compare_edges(pathway_id: str, api_edges: list[dict], manual_edges: list[dict],
                  pairs: dict[str, str], describe) -> list[dict]:
    to_api_box = {manual_id: api_id for api_id, manual_id in pairs.items()}
    by_key: dict[tuple, tuple[list, list]] = defaultdict(lambda: ([], []))
    for edge in api_edges:
        by_key[edge_key(edge, None)][0].append(edge)
    for edge in manual_edges:
        by_key[edge_key(edge, to_api_box)][1].append(edge)

    rows = []
    for api_list, manual_list in by_key.values():
        for i in range(max(len(api_list), len(manual_list))):
            api = api_list[i] if i < len(api_list) else None
            manual = manual_list[i] if i < len(manual_list) else None
            found_in = BOTH if api and manual else ONLY_API if api else ONLY_MANUAL
            rows.append(edge_row(pathway_id, found_in, api, manual, describe))
    order = {BOTH: 0, ONLY_API: 1, ONLY_MANUAL: 2}
    return sorted(rows, key=lambda row: order[row["found_in"]])


def node_id(node: dict) -> str:
    return f"entry {node['id']}" if node["kind"] == "entry" else node["id"]


def edge_row(pathway_id: str, found_in: str, api: dict | None, manual: dict | None,
             describe) -> dict:
    row = {"pathway_id": pathway_id, "found_in": found_in}
    shown_edge, side = (api, "api") if api else (manual, "manual")
    row["source"] = describe(shown_edge["source"], side)
    row["target"] = describe(shown_edge["target"], side)
    for side_name, edge in (("api", api), ("manual", manual)):
        row[f"{side_name}_source"] = node_id(edge["source"]) if edge else ""
        row[f"{side_name}_target"] = node_id(edge["target"]) if edge else ""
        for name in EDGE_FIELDS:
            row[f"{side_name}_{name}"] = edge.get(name, "") if edge else ""
    row["differs"] = differences(api, manual, EDGE_FIELDS) if api and manual else ""
    return row


# One map

def compare_map(pathway_id: str, api_answer: dict, manual_answer: dict,
                entries: dict[str, str]) -> tuple[list[dict], list[dict]]:
    api_boxes = api_answer.get("processes", [])
    manual_boxes = manual_answer.get("processes", [])
    pairs = pair_boxes(api_boxes, manual_boxes)
    labels = {
        "api": {box["id"]: box["label"] for box in api_boxes},
        "manual": {box["id"]: box["label"] for box in manual_boxes},
    }

    to_api_box = {manual_id: api_id for api_id, manual_id in pairs.items()}

    def describe(node: dict, side: str) -> str:
        if node["kind"] == "entry":
            return f"{entries.get(node['id'], '?')} ({node['id']})"
        label = labels[side].get(node["id"], "?")
        if side == "api" and node["id"] in pairs:
            return f"{label} ({node['id']} | {pairs[node['id']]})"
        if side == "manual" and node["id"] in to_api_box:
            return f"{label} ({to_api_box[node['id']]} | {node['id']})"
        return f"{label} ({'API' if side == 'api' else 'manual'} {node['id']})"

    box_rows = compare_boxes(pathway_id, api_boxes, manual_boxes, pairs)
    edge_rows = compare_edges(pathway_id, api_answer.get("edges", []),
                              manual_answer.get("edges", []), pairs, describe)
    return box_rows, edge_rows


def counts(rows: list[dict], prefix: str) -> dict:
    found = [row["found_in"] for row in rows]
    return {
        f"{prefix}_api": found.count(BOTH) + found.count(ONLY_API),
        f"{prefix}_manual": found.count(BOTH) + found.count(ONLY_MANUAL),
        f"{prefix}_both": found.count(BOTH),
        f"{prefix}_only_api": found.count(ONLY_API),
        f"{prefix}_only_manual": found.count(ONLY_MANUAL),
    }


def count_line(title: str, summary: dict, prefix: str) -> str:
    return (f"  {title:6} API {summary[f'{prefix}_api']} | manual {summary[f'{prefix}_manual']}"
            f" | both {summary[f'{prefix}_both']} | only API {summary[f'{prefix}_only_api']}"
            f" | only manual {summary[f'{prefix}_only_manual']}")


def box_text(row: dict) -> str:
    if row["found_in"] == BOTH:
        return f"{row['api_label']} ({row['api_id']} | {row['manual_id']})"
    side = "api" if row["found_in"] == ONLY_API else "manual"
    return f"{row[f'{side}_label']} ({row[f'{side}_id']}, {row[f'{side}_kind']})"


def print_items(rows: list[dict], text) -> None:
    for found_in in (BOTH, ONLY_API, ONLY_MANUAL):
        items = [row for row in rows if row["found_in"] == found_in]
        if not items:
            print(f"    {found_in:12} -")
        for i, row in enumerate(items):
            differs = f"   [differs: {row['differs']}]" if row["differs"] else ""
            print(f"    {found_in if i == 0 else '':12} {text(row)}{differs}")


def print_map(pathway_id: str, name: str, summary: dict, box_rows: list[dict],
              edge_rows: list[dict]) -> None:
    print(f"\n{pathway_id}  {name}")
    if not summary["same_original_kgml"]:
        print("  Note: the original KGML is missing or differs between the runs, "
              "so the entry ids may not match.")
    print(count_line("Boxes", summary, "boxes"))
    print_items(box_rows, box_text)
    print(count_line("Edges", summary, "edges"))
    print_items(edge_rows, lambda row: f"{row['source']} -> {row['target']}")


def print_one_run_maps(only_in: list[str], run_name: str, other_name: str,
                       other_maps: dict[str, str]) -> None:
    if not only_in:
        return
    not_in_other = [pid for pid in only_in if pid not in other_maps]
    no_answer = [pid for pid in only_in if pid in other_maps]
    print(f"\n{len(only_in)} map{'s' if len(only_in) != 1 else ''} with an answer "
          f"only in the {run_name} run, left out:")
    for title, ids in ((f"not part of the {other_name} run", not_in_other),
                       (f"in the {other_name} run, but without an answer", no_answer)):
        if ids:
            print(textwrap.fill(", ".join(ids), width=88,
                                initial_indent=f"  {title} ({len(ids)}): ",
                                subsequent_indent="    "))


# Run

def compare_runs(api_run: Path, manual_run: Path) -> Path:
    api_ids, manual_ids = answered(api_run), answered(manual_run)
    api_maps, manual_maps = pathways_of_run(api_run), pathways_of_run(manual_run)
    shared = sorted(api_ids & manual_ids)
    print(f"\nAPI run:    {shown(api_run)} ({describe_run(api_run)})")
    print(f"Manual run: {shown(manual_run)} ({describe_run(manual_run)})")
    print_one_run_maps(sorted(api_ids - manual_ids), "API", "manual", manual_maps)
    print_one_run_maps(sorted(manual_ids - api_ids), "manual", "API", api_maps)
    if not shared:
        raise RuntimeError("\nNo map has an answer in both runs.")
    print(f"\n{len(shared)} map{'s' if len(shared) != 1 else ''} with an answer in both runs. "
          "Box ids are given as (API | manual).")

    all_boxes, all_edges, summaries = [], [], []
    for pathway_id in shared:
        api_answer = read_answer(api_run, pathway_id)
        manual_answer = read_answer(manual_run, pathway_id)
        if api_answer is None or manual_answer is None:
            unreadable = "API" if api_answer is None else "manual"
            print(f"\n{pathway_id}: the {unreadable} answer is not valid JSON, left out.")
            continue
        entries = entry_names(api_run / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml")
        box_rows, edge_rows = compare_map(pathway_id, api_answer, manual_answer, entries)
        summary = {
            "pathway_id": pathway_id,
            "name": api_maps.get(pathway_id) or manual_maps.get(pathway_id, ""),
            "same_original_kgml": same_original_kgml(api_run, manual_run, pathway_id),
            **counts(box_rows, "boxes"),
            **counts(edge_rows, "edges"),
        }
        print_map(pathway_id, summary["name"], summary, box_rows, edge_rows)
        all_boxes += box_rows
        all_edges += edge_rows
        summaries.append(summary)

    total = {"boxes": counts(all_boxes, "boxes"), "edges": counts(all_edges, "edges")}
    print(f"\nAll {len(summaries)} compared maps:")
    print(count_line("Boxes", total["boxes"], "boxes"))
    print(count_line("Edges", total["edges"], "edges"))

    out_dir = OUTPUT_DIR / (f"compare_{api_run.parent.name}_{api_run.name}"
                            f"_vs_{manual_run.parent.name}_{manual_run.name}")
    write_csv(out_dir / "boxes.csv", BOX_COLUMNS, all_boxes)
    write_csv(out_dir / "edges.csv", EDGE_COLUMNS, all_edges)
    write_csv(out_dir / "summary.csv", SUMMARY_COLUMNS, summaries)
    return out_dir


def main(args: list[str]) -> None:
    api_run, manual_run = find_runs(args)
    out_dir = compare_runs(api_run, manual_run)
    print(f"\nTables in {shown(out_dir)}/")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.")
        sys.exit(130)
    except RuntimeError as exc:
        print(exc)
        sys.exit(1)

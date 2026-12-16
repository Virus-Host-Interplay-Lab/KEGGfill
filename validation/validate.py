#!/usr/bin/env python3
"""Compare the KGML files of a run with the text on the map images.

    python validation/validate.py                                 asks for the run
    python validation/validate.py results/my_selection/<timestamp>

The text is read with OCR (RapidOCR) and saved in validation/output/<pathway>_ocr.csv.
The script then counts how much of it is covered by the original and by the enriched
KGML and compares the labels of the added boxes with the text inside them. The tables
blocks.csv, added.csv and summary.csv go to validation/output/<data name>_<timestamp>/.
Edges are not checked.
"""

from __future__ import annotations

import csv
import difflib
import re
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from config import (
    ENRICHED_KGML_DIRNAME,
    KEGG_CACHE_DIR,
    ORIGINAL_KGML_DIRNAME,
    RESULTS_DIR,
)
from menus import ask_number, print_menu

OUTPUT_DIR = REPO_ROOT / "validation" / "output"   # not in git, contains KEGG text
MIN_OVERLAP = 0.5                   # shared area of block and box / area of the smaller one
COMPOUND_LABEL_MAX_GAP_PX = 30      # distance of a compound name from its circle
LABEL_MIN_SIMILARITY = 0.8          # OCR text vs. label of an added box
SAME_LINE_MAX_OFFSET = 0.4          # vertical offset within a line / height of the smaller block

OCR_COLUMNS = ["pathway_id", "block", "text", "score", "x", "y", "width", "height"]
BLOCK_COLUMNS = OCR_COLUMNS + ["status", "entry_id", "entry_name", "kind"]
ADDED_COLUMNS = [
    "pathway_id", "entry_id", "kind", "label", "x", "y", "width", "height",
    "status", "similarity", "ocr_text",
]
SUMMARY_COLUMNS = [
    "pathway_id", "ocr_blocks", "ignored", "in_original", "compound_label", "keggfill",
    "uncovered", "coverage_original", "coverage_enriched", "added", "confirmed",
    "differs", "not_found",
]

ADDED_PREFIX = "keggfill:"
FEW_LETTERS = "fewer than two letters"

GREEK = str.maketrans({"α": "a", "β": "b", "γ": "g", "δ": "d", "ε": "e", "κ": "k"})
# +p, -p, +u, Ub, Me, Ac, SUMO, +ps, +py and combinations such as +p+p
MODIFICATION_MARK = re.compile(
    r"(?i:[+-]?[pu])|[+-]?(?:Ub|Me|Ac|SUMO)|[+-]?[pP][sy]|[+-][pPuU][sy]?(?:[+-]?[pPuU][sy]?)+"
)
# gene-expression circle, read by the OCR as "DNA", "tO" or "DNAO"
DNA_MARK = re.compile(r"DNA|tO|DNA ?[O0]")
# legend, e.g. "+p : Phosphorylation"
LEGEND_LINE = re.compile(r"[+-]?\w{1,8}\s*:\s*[a-z][a-z ]+")
# small circles read as "TO", "TOI", "tol"
CIRCLE_READ = re.compile(r"[LlTt]{0,2}[Oo0][IlLT1]?")


@dataclass
class Box:
    """KGML entry, x and y are the centre."""

    entry_id: str
    entry_type: str
    name: str
    kind: str
    x: float
    y: float
    width: float
    height: float


@dataclass
class Block:
    """OCR text block and the KGML entry it belongs to."""

    number: int
    text: str
    score: float
    x: float
    y: float
    width: float
    height: float
    status: str = ""
    entry_id: str = ""
    entry_name: str = ""
    kind: str = ""


def find_run(args: list[str], question: str = "Which results should be validated?") -> Path:
    """Run folder from the command line, otherwise ask for it."""
    if args:
        run_dir = Path(args[0]).resolve()
        if not (run_dir / ENRICHED_KGML_DIRNAME).is_dir():
            raise RuntimeError(f"No {ENRICHED_KGML_DIRNAME}/ in {run_dir}")
        return run_dir
    return select_run(question=question)


def describe_run(run_dir: Path) -> str:
    """Number of maps and whether the run was validated before."""
    n_maps = len(list((run_dir / ENRICHED_KGML_DIRNAME).glob("*.kgml")))
    done = (OUTPUT_DIR / f"{run_dir.parent.name}_{run_dir.name}").is_dir()
    return f"{n_maps} map{'s' if n_maps != 1 else ''}{', validated before' if done else ''}"


def select_run(
    results_dir: Path = RESULTS_DIR, question: str = "Which results should be validated?"
) -> Path:
    """Ask for a results folder and, if it has several runs, for one of them."""
    runs: dict[str, list[Path]] = {}
    for kgml_dir in sorted(results_dir.glob(f"*/*/{ENRICHED_KGML_DIRNAME}")):
        runs.setdefault(kgml_dir.parent.parent.name, []).append(kgml_dir.parent)
    if not runs:
        raise RuntimeError(f"No run with {ENRICHED_KGML_DIRNAME}/ in {shown(results_dir)}/")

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


def shown(path: Path) -> Path:
    return path.relative_to(REPO_ROOT) if path.is_relative_to(REPO_ROOT) else path


def write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


# OCR

def load_engine():
    """RapidOCR without the angle classifier, which turned some correct lines upside down."""
    try:
        from rapidocr_onnxruntime import RapidOCR
    except ImportError as exc:
        raise RuntimeError(
            "RapidOCR is not installed. Run: pip install -r requirements.txt"
        ) from exc
    return RapidOCR(use_cls=False)


def ocr_map(engine, pathway_id: str, image: Path) -> list[dict]:
    """OCR of one map image, one row per text block."""
    result, _ = engine(str(image))
    rows = []
    for number, (corners, text, score) in enumerate(result or [], start=1):
        xs = [point[0] for point in corners]
        ys = [point[1] for point in corners]
        left, right, top, bottom = min(xs), max(xs), min(ys), max(ys)
        rows.append({
            "pathway_id": pathway_id,
            "block": number,
            "text": text.strip(),
            "score": round(float(score), 3),
            "x": round((left + right) / 2),
            "y": round((top + bottom) / 2),
            "width": round(right - left),
            "height": round(bottom - top),
        })
    return rows


def run_ocr(pathway_ids: list[str]) -> None:
    engine = load_engine()
    for pid in pathway_ids:
        rows = ocr_map(engine, pid, KEGG_CACHE_DIR / f"{pid}.png")
        write_csv(OUTPUT_DIR / f"{pid}_ocr.csv", OCR_COLUMNS, rows)
        print(f"{pid}: OCR found {len(rows)} text blocks")


# Text on the map vs. KGML

def read_boxes(kgml_path: Path) -> dict[str, Box]:
    """Entries with a position, by entry id."""
    boxes = {}
    for entry in ET.parse(kgml_path).getroot().iter("entry"):
        graphics = entry.find("graphics")
        if graphics is None or graphics.get("x") is None or graphics.get("width") is None:
            continue
        boxes[entry.get("id")] = Box(
            entry_id=entry.get("id"),
            entry_type=entry.get("type", ""),
            name=graphics.get("name", ""),
            kind=entry.get("name", "").removeprefix(ADDED_PREFIX)
            if entry.get("name", "").startswith(ADDED_PREFIX) else "",
            x=float(graphics.get("x")),
            y=float(graphics.get("y")),
            width=float(graphics.get("width")),
            height=float(graphics.get("height")),
        )
    return boxes


def read_blocks(csv_path: Path) -> list[Block]:
    with csv_path.open(encoding="utf-8") as handle:
        return [
            Block(
                number=int(row["block"]),
                text=row["text"],
                score=float(row["score"]),
                x=float(row["x"]),
                y=float(row["y"]),
                width=float(row["width"]),
                height=float(row["height"]),
            )
            for row in csv.DictReader(handle)
        ]


def intersection(a: Box | Block, b: Box | Block) -> float:
    """Shared area in pixels."""
    width = min(a.x + a.width / 2, b.x + b.width / 2) - max(a.x - a.width / 2, b.x - b.width / 2)
    height = min(a.y + a.height / 2, b.y + b.height / 2) - max(
        a.y - a.height / 2, b.y - b.height / 2
    )
    return max(0.0, width) * max(0.0, height)


def overlap(block: Block, box: Box) -> float:
    """Shared area divided by the area of the smaller one."""
    smaller = min(block.width * block.height, box.width * box.height)
    return intersection(block, box) / smaller if smaller else 0.0


def covering_box(block: Block, boxes: list[Box]) -> Box | None:
    """Box that covers the block, the one with the largest shared area if there are several.

    The overlap is relative to the smaller of the two, because KEGG boxes are larger
    than their text and the boxes from the model are often smaller.
    """
    covering = [box for box in boxes if overlap(block, box) >= MIN_OVERLAP]
    return max(covering, key=lambda box: intersection(block, box), default=None)


def gap(a: Box | Block, b: Box | Block) -> float:
    """Distance between two boxes in pixels, 0 if they touch."""
    dx = max(0.0, abs(a.x - b.x) - (a.width + b.width) / 2)
    dy = max(0.0, abs(a.y - b.y) - (a.height + b.height) / 2)
    return (dx**2 + dy**2) ** 0.5


def first_name(name: str) -> str:
    """'GRB2, ASH, EGFRBP-GRB2' gives 'GRB2'."""
    return name.split(",")[0].strip()


def normalise(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower().translate(GREEK))


def similarity(a: str, b: str) -> float:
    """Similarity from 0 to 1, without spaces, punctuation and case."""
    return round(difflib.SequenceMatcher(None, normalise(a), normalise(b)).ratio(), 3)


def part_of(text: str, label: str) -> float:
    """Longest piece of the text that is in the label, as share of the text."""
    a, b = normalise(text), normalise(label)
    if not a:
        return 0.0
    return difflib.SequenceMatcher(None, a, b).find_longest_match().size / len(a)


def never_counted(text: str, pathway_id: str) -> str | None:
    """Text that is never counted, also not inside a KGML box."""
    if "kanehisa" in text.lower() or text.replace(" ", "").startswith(pathway_id[-5:]):
        return "footer"
    if MODIFICATION_MARK.fullmatch(text.strip()):
        return "modification mark"
    if DNA_MARK.fullmatch(text.strip()):
        return "gene-expression mark"
    return None


def ignore_reason(text: str) -> str | None:
    """Text that is not counted if it is outside the original boxes."""
    if LEGEND_LINE.fullmatch(text.strip()):
        return "legend line"
    if CIRCLE_READ.fullmatch(text.strip()):
        return "circle read as text"
    if sum(char.isalpha() for char in text) < 2:
        return FEW_LETTERS
    return None


def reading_order(blocks: list[Block]) -> list[Block]:
    """Sort blocks by line, then from left to right."""
    lines: list[list[Block]] = []
    for block in sorted(blocks, key=lambda b: b.y):
        if lines:
            first = lines[-1][0]
            if abs(block.y - first.y) <= SAME_LINE_MAX_OFFSET * min(block.height, first.height):
                lines[-1].append(block)
                continue
        lines.append([block])
    return [block for line in lines for block in sorted(line, key=lambda b: b.x)]


def classify_blocks(
    blocks: list[Block], original: dict[str, Box], added: dict[str, Box], pathway_id: str
) -> None:
    """Set the status of each block. The first one that fits is used:

    ignored         footer, modification marks, gene-expression circle
    ignored         map title
    in_original     in a box of the original KGML
    ignored         legend, other circles, fewer than two letters
    keggfill        in a box added by KEGGfill
    compound_label  next to a compound circle
    uncovered       everything else
    """
    # groups can contain other text, and their components have their own boxes
    drawn = [box for box in original.values() if box.entry_type != "group"]
    compounds = [box for box in original.values() if box.entry_type == "compound"]
    for block in blocks:
        reason = never_counted(block.text, pathway_id)
        if reason:
            block.status, block.entry_name = "ignored", reason
            continue

        box = covering_box(block, drawn)
        if box and box.name.startswith("TITLE:"):
            block.status, block.entry_id, block.entry_name = "ignored", box.entry_id, "map title"
            continue
        if box:
            block.status, block.entry_id = "in_original", box.entry_id
            block.entry_name = first_name(box.name)
            continue

        reason = ignore_reason(block.text)
        if reason:
            block.status, block.entry_name = "ignored", reason
            continue

        added_box = covering_box(block, list(added.values()))
        near = [(gap(block, box), box) for box in compounds]
        near = [item for item in near if item[0] <= COMPOUND_LABEL_MAX_GAP_PX]

        # labels can be next to a compound, e.g. "PGI2 production" next to PGI2
        if added_box and (
            not near or part_of(block.text, added_box.name) >= LABEL_MIN_SIMILARITY
        ):
            block.status, block.entry_id, block.entry_name = (
                "keggfill", added_box.entry_id, added_box.name
            )
            block.kind = added_box.kind
        elif near:
            box = min(near, key=lambda item: item[0])[1]
            block.status, block.entry_id, block.entry_name = (
                "compound_label", box.entry_id, box.name
            )
        else:
            block.status = "uncovered"


def check_added(blocks: list[Block], added: dict[str, Box]) -> list[dict]:
    """Compare the label of each added box with the OCR text inside it.

    Blocks with fewer than two letters are included here, because a label can be an EC
    number (2.1.1.-) or a short name (L3).
    """
    boxes = list(added.values())
    short: dict[str, list[Block]] = {}
    for block in blocks:
        if block.status == "ignored" and block.entry_name == FEW_LETTERS:
            box = covering_box(block, boxes)
            if box:
                short.setdefault(box.entry_id, []).append(block)
    rows = []
    for box in boxes:
        found = [b for b in blocks if b.status == "keggfill" and b.entry_id == box.entry_id]
        found += short.get(box.entry_id, [])
        ocr_text = " ".join(b.text for b in reading_order(found))
        score = similarity(ocr_text, box.name) if ocr_text else 0.0
        if score >= LABEL_MIN_SIMILARITY:
            status = "confirmed"
        elif ocr_text:
            status = "differs"
        else:
            status = "not_found"
        rows.append({
            "entry_id": box.entry_id, "kind": box.kind, "label": box.name,
            "x": round(box.x), "y": round(box.y),
            "width": round(box.width), "height": round(box.height),
            "status": status, "similarity": score, "ocr_text": ocr_text,
        })
    return rows


def summarise(pathway_id: str, blocks: list[Block], added_rows: list[dict]) -> dict:
    count = {status: sum(b.status == status for b in blocks) for status in
             ("ignored", "in_original", "compound_label", "keggfill", "uncovered")}
    counted = len(blocks) - count["ignored"]
    in_original = count["in_original"] + count["compound_label"]

    def share(covered: int) -> float:
        return round(covered / counted, 3) if counted else 0.0

    return {
        "pathway_id": pathway_id,
        "ocr_blocks": len(blocks),
        **count,
        "coverage_original": share(in_original),
        "coverage_enriched": share(in_original + count["keggfill"]),
        "added": len(added_rows),
        **{status: sum(r["status"] == status for r in added_rows)
           for status in ("confirmed", "differs", "not_found")},
    }


def compare_map(
    pathway_id: str, ocr_csv: Path, original_kgml: Path, enriched_kgml: Path
) -> tuple[list[Block], list[dict], dict]:
    """Compare one map. Added boxes are the entries that are not in the original KGML."""
    blocks = read_blocks(ocr_csv)
    original = read_boxes(original_kgml)
    added = {key: box for key, box in read_boxes(enriched_kgml).items() if key not in original}
    classify_blocks(blocks, original, added, pathway_id)
    added_rows = check_added(blocks, added)
    return blocks, added_rows, summarise(pathway_id, blocks, added_rows)


def compare_run(run_dir: Path, pathway_ids: list[str], out_dir: Path) -> list[dict]:
    all_blocks, all_added, summaries = {}, {}, []
    for pid in pathway_ids:
        blocks, added_rows, summary = compare_map(
            pid,
            OUTPUT_DIR / f"{pid}_ocr.csv",
            run_dir / ORIGINAL_KGML_DIRNAME / f"{pid}.kgml",
            run_dir / ENRICHED_KGML_DIRNAME / f"{pid}.kgml",
        )
        all_blocks[pid], all_added[pid] = blocks, added_rows
        summaries.append(summary)
    summaries.append(summarise(
        "total",
        [b for blocks in all_blocks.values() for b in blocks],
        [r for rows in all_added.values() for r in rows],
    ))

    block_rows = [
        {"pathway_id": pid, "block": b.number, "text": b.text, "score": b.score,
         "x": round(b.x), "y": round(b.y), "width": round(b.width), "height": round(b.height),
         "status": b.status, "entry_id": b.entry_id, "entry_name": b.entry_name,
         "kind": b.kind}
        for pid, blocks in all_blocks.items() for b in blocks
    ]
    added_rows = [{"pathway_id": pid, **r} for pid, rows in all_added.items() for r in rows]
    write_csv(out_dir / "blocks.csv", BLOCK_COLUMNS, block_rows)
    write_csv(out_dir / "added.csv", ADDED_COLUMNS, added_rows)
    write_csv(out_dir / "summary.csv", SUMMARY_COLUMNS, summaries)

    print("\nText on the map covered by the KGML (ignored blocks left out)")
    print(f"{'map':<10}{'blocks':>7}{'counted':>9}{'original':>15}{'enriched':>15}"
          f"{'added':>7}{'confirmed':>11}")
    for s in summaries:
        counted = s["ocr_blocks"] - s["ignored"]
        in_original = s["in_original"] + s["compound_label"]
        in_enriched = in_original + s["keggfill"]
        print(f"{s['pathway_id']:<10}{s['ocr_blocks']:>7}{counted:>9}"
              f"{in_original:>7} {s['coverage_original']:>6.1%}"
              f"{in_enriched:>7} {s['coverage_enriched']:>6.1%}"
              f"{s['added']:>7}{s['confirmed']:>11}")
    for pid, rows in all_added.items():
        for r in rows:
            if r["status"] != "confirmed":
                print(f"    {pid} {r['status']}: label {r['label']!r}, OCR {r['ocr_text']!r}")
    return summaries


def main(args: list[str]) -> None:
    run_dir = find_run(args)
    pathway_ids = sorted(path.stem for path in (run_dir / ENRICHED_KGML_DIRNAME).glob("*.kgml"))
    no_image = [pid for pid in pathway_ids if not (KEGG_CACHE_DIR / f"{pid}.png").is_file()]
    if no_image:
        raise RuntimeError(f"No map image in {KEGG_CACHE_DIR} for " + ", ".join(no_image))
    out_dir = OUTPUT_DIR / f"{run_dir.parent.name}_{run_dir.name}"
    print(f"Run {shown(run_dir)}: {len(pathway_ids)} maps")

    run_ocr(pathway_ids)
    compare_run(run_dir, pathway_ids, out_dir)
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

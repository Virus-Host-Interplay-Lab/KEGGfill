#!/usr/bin/env python3
"""Draw Supplementary Figures 7 and 8.

    python validation/create_figures_validation.py                                 asks for the run
    python validation/create_figures_validation.py results/my_selection/<timestamp>

Needs blocks.csv, so run validation/validate.py on the same results first. Writes
SI_Fig7.png and SI_Fig8.png to validation/output/<data name>_<timestamp>/.

SI_Fig7 shows a section of the p53 map (hsa04115): a) map image, b) OCR text lines,
c) comparison with the original KGML, d) comparison with the enriched KGML.
SI_Fig8 shows the label check: a) OCR blocks joined in reading order, b) similarity
of label and OCR text.
"""

from __future__ import annotations

import csv
import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
for folder in (REPO_ROOT / "src", REPO_ROOT / "validation"):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from validate import (
    FEW_LETTERS,
    LABEL_MIN_SIMILARITY,
    OUTPUT_DIR,
    SAME_LINE_MAX_OFFSET,
    Block,
    Box,
    covering_box,
    find_run,
    normalise,
    read_boxes,
    reading_order,
    shown,
    similarity,
)

from config import ENRICHED_KGML_DIRNAME, KEGG_CACHE_DIR, ORIGINAL_KGML_DIRNAME

FIG7_PATHWAY = "hsa04115"
FIG7_CROP = (30, 125, 480, 445)     # left, top, right, bottom in pixels

# Added boxes shown in SI_Fig8
FIG8_JOINED = [
    ("hsa04115", "Nutrition deprivation"),
    ("hsa05212", "Oncogenes: K-Ras, HER2/neu"),
    ("hsa04211", "Mitochondrial biogenesis Oxidative metabolism Type I myofibres"),
]
FIG8_SIMILARITY = [
    ("hsa04115", "γ-irradiation"),
    ("hsa01521", "Low expression of NF1"),
]
CROP_ASPECT = 1.9                   # width / height of the map sections in SI_Fig8
CROP_MARGIN_PX = 20

BLUE = "#2b6cb0"
ORANGE = "#e07a2f"
RED = "#c53030"
GREY = "#a0a0a0"
BLACK = "#000000"
RULE = "#888888"
DASH = (0, (2.2, 1.4))
STATUS_STYLE = {                    # colour, hatch
    "in_original": (BLUE, None),
    "compound_label": (BLUE, None),
    "keggfill": (ORANGE, None),
    "uncovered": (RED, "/////"),
    "ignored": (GREY, None),
}

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 7,
    "text.color": BLACK,
    "axes.linewidth": 0.5,
    "axes.edgecolor": BLACK,
    "legend.frameon": False,
    "legend.fontsize": 7,
    "hatch.linewidth": 0.6,
    "savefig.dpi": 600,
})


# Data

class RunData:
    """KGML boxes and OCR blocks of one run."""

    def __init__(self, run_dir: Path, blocks_csv: Path) -> None:
        self.run_dir = run_dir
        self.blocks: dict[str, list[Block]] = {}
        with blocks_csv.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                self.blocks.setdefault(row["pathway_id"], []).append(Block(
                    number=int(row["block"]),
                    text=row["text"],
                    score=float(row["score"]),
                    x=float(row["x"]),
                    y=float(row["y"]),
                    width=float(row["width"]),
                    height=float(row["height"]),
                    status=row["status"],
                    entry_id=row["entry_id"],
                    entry_name=row["entry_name"],
                    kind=row["kind"],
                ))
        self._boxes: dict[str, tuple[dict[str, Box], dict[str, Box]]] = {}

    def boxes(self, pathway_id: str) -> tuple[dict[str, Box], dict[str, Box]]:
        """Original and added boxes."""
        if pathway_id not in self._boxes:
            original = read_boxes(self.run_dir / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml")
            enriched = read_boxes(self.run_dir / ENRICHED_KGML_DIRNAME / f"{pathway_id}.kgml")
            added = {key: box for key, box in enriched.items() if key not in original}
            self._boxes[pathway_id] = original, added
        return self._boxes[pathway_id]

    def map_blocks(self, pathway_id: str) -> list[Block]:
        if not self.blocks.get(pathway_id):
            raise RuntimeError(f"No OCR blocks of {pathway_id} in blocks.csv")
        return self.blocks[pathway_id]

    def added_box(self, pathway_id: str, label: str) -> Box:
        for box in self.boxes(pathway_id)[1].values():
            if box.name == label:
                return box
        raise RuntimeError(f"No added box '{label}' in {pathway_id}")

    def blocks_in(self, pathway_id: str, box: Box) -> list[Block]:
        """OCR blocks in an added box, same selection as in validate.check_added."""
        added = list(self.boxes(pathway_id)[1].values())
        found = []
        for block in self.map_blocks(pathway_id):
            if block.status == "keggfill" and block.entry_id == box.entry_id:
                found.append(block)
            elif block.status == "ignored" and block.entry_name == FEW_LETTERS:
                cover = covering_box(block, added)
                if cover and cover.entry_id == box.entry_id:
                    found.append(block)
        if not found:
            raise RuntimeError(f"No OCR text in the added box '{box.name}' of {pathway_id}")
        return found


def map_image(pathway_id: str) -> Image.Image:
    return Image.open(KEGG_CACHE_DIR / f"{pathway_id}.png").convert("RGB")


def lines_of(blocks: list[Block]) -> list[list[Block]]:
    """Same as validate.reading_order, but as a list of lines."""
    lines: list[list[Block]] = []
    for block in sorted(blocks, key=lambda b: b.y):
        if lines:
            first = lines[-1][0]
            if abs(block.y - first.y) <= SAME_LINE_MAX_OFFSET * min(block.height, first.height):
                lines[-1].append(block)
                continue
        lines.append([block])
    lines = [sorted(line, key=lambda b: b.x) for line in lines]
    if [b for line in lines for b in line] != reading_order(blocks):
        raise RuntimeError("Line split differs from validate.reading_order")
    return lines


# Drawing

def corner(x: float, y: float, width: float, height: float) -> tuple[float, float]:
    return x - width / 2, y - height / 2


def draw_box(ax, x, y, width, height, colour, linestyle="-", linewidth=1.0) -> None:
    ax.add_patch(Rectangle(corner(x, y, width, height), width, height,
                           fc="none", ec=colour, lw=linewidth, ls=linestyle))


def draw_ocr_line(ax, block: Block, linewidth: float = 0.8) -> None:
    draw_box(ax, block.x, block.y, block.width, block.height, BLACK,
             linestyle=DASH, linewidth=linewidth)


def fill_block(ax, block: Block, status: str) -> None:
    colour, hatch = STATUS_STYLE[status]
    x, y = corner(block.x, block.y, block.width, block.height)
    ax.add_patch(Rectangle((x, y), block.width, block.height, fc=colour, alpha=0.3, lw=0))
    ax.add_patch(Rectangle((x, y), block.width, block.height,
                           fc="none", ec=colour, lw=0.6, hatch=hatch))


def show_image(ax, image: Image.Image, crop: tuple[float, float, float, float]) -> None:
    ax.imshow(image, interpolation="lanczos")
    ax.set_xlim(crop[0], crop[2])
    ax.set_ylim(crop[3], crop[1])
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.5)


def crop_around(box: Box) -> tuple[float, float, float, float]:
    """Section around the box, same aspect ratio for all examples."""
    width = box.width + 2 * CROP_MARGIN_PX
    height = box.height + 2 * CROP_MARGIN_PX
    if width / height < CROP_ASPECT:
        width = height * CROP_ASPECT
    else:
        height = width / CROP_ASPECT
    return (box.x - width / 2, box.y - height / 2, box.x + width / 2, box.y + height / 2)


def show_added_box(ax, data: RunData, pathway_id: str, box: Box, blocks: list[Block]) -> None:
    show_image(ax, map_image(pathway_id), crop_around(box))
    ax.text(0.0, 1.03, pathway_id, transform=ax.transAxes, ha="left", va="bottom")
    draw_box(ax, box.x, box.y, box.width, box.height, ORANGE, linewidth=1.2)
    for block in blocks:
        draw_ocr_line(ax, block)


def save(fig, out_dir: Path, name: str) -> None:
    path = out_dir / f"{name}.png"
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    print(f"Wrote {shown(path)}")
    plt.close(fig)


# SI_Fig7

def draw_fig7(data: RunData, out_dir: Path) -> None:
    image = map_image(FIG7_PATHWAY)
    original, added = data.boxes(FIG7_PATHWAY)
    blocks = data.map_blocks(FIG7_PATHWAY)

    def in_crop(box: Box) -> bool:
        return FIG7_CROP[0] < box.x < FIG7_CROP[2] and FIG7_CROP[1] < box.y < FIG7_CROP[3]

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0))
    axes = list(axes.T.flat)            # a) and b) on the left, c) and d) on the right
    for ax, letter in zip(axes, "abcd"):
        show_image(ax, image, FIG7_CROP)
        ax.text(-0.02, 1.02, f"{letter})", transform=ax.transAxes, fontsize=11,
                ha="right", va="bottom")

    for block in blocks:
        draw_ocr_line(axes[1], block)
    for box in original.values():
        if in_crop(box):
            for ax in axes[2:]:
                draw_box(ax, box.x, box.y, box.width, box.height, BLUE)
    for box in added.values():
        if in_crop(box):
            draw_box(axes[3], box.x, box.y, box.width, box.height, ORANGE)
    for block in blocks:
        # c) shows the state before KEGGfill
        before = "uncovered" if block.status in ("keggfill", "uncovered") else block.status
        fill_block(axes[2], block, before)
        fill_block(axes[3], block, block.status)

    lines = [
        Line2D([], [], color=BLACK, ls=DASH, lw=0.8, label="OCR text line"),
        Line2D([], [], color=BLUE, lw=1.0, label="box in original KGML"),
        Line2D([], [], color=ORANGE, lw=1.0, label="box added by KEGGfill"),
    ]
    fig.legend(handles=lines, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.035),
               handlelength=2.2, columnspacing=1.6)
    fills = [
        Patch(fc=BLUE + "4d", ec=BLUE, lw=0.6, label="in original KGML"),
        Patch(fc=ORANGE + "4d", ec=ORANGE, lw=0.6, label="in box added by KEGGfill"),
        Patch(fc=RED + "4d", ec=RED, lw=0.6, hatch="/////", label="not covered"),
        Patch(fc=GREY + "4d", ec=GREY, lw=0.6, label="removed before counting"),
    ]
    fig.legend(handles=fills, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0),
               handlelength=1.6, columnspacing=1.6)
    fig.subplots_adjust(wspace=0.06, hspace=0.1, bottom=0.12)
    save(fig, out_dir, "SI_Fig7")


# SI_Fig8

def draw_joined(sub, data: RunData) -> None:
    """a) OCR blocks sorted into lines and joined."""
    sub.text(0.0, 1.0, "a)", fontsize=11, ha="left", va="top")
    grid = sub.add_gridspec(2, 3, height_ratios=[1.0, 1.05], hspace=0.02, wspace=0.12,
                            left=0.06, right=0.99, top=0.9, bottom=0.0)
    for column, (pathway_id, label) in enumerate(FIG8_JOINED):
        box = data.added_box(pathway_id, label)
        lines = lines_of(data.blocks_in(pathway_id, box))
        order = [block for line in lines for block in line]
        joined = " ".join(block.text for block in order)

        ax = sub.add_subplot(grid[0, column])
        show_added_box(ax, data, pathway_id, box, order)
        for number, block in enumerate(order, 1):
            ax.text(block.x - block.width / 2 - 2, block.y, str(number),
                    ha="right", va="center", clip_on=True,
                    bbox={"boxstyle": "square,pad=0.1", "fc": "white", "ec": "none"})

        tx = sub.add_subplot(grid[1, column])
        tx.axis("off")
        tx.set_xlim(0, 1)
        tx.set_ylim(0, 1)
        y = 0.96
        tx.text(0.0, y, "line", va="top")
        tx.text(0.12, y, "block", va="top")
        tx.text(0.27, y, "OCR text", va="top")
        y -= 0.1
        tx.plot([0, 1], [y + 0.02, y + 0.02], lw=0.4, color=RULE)
        number = 0
        for line_number, line in enumerate(lines, 1):
            for position, block in enumerate(line):
                number += 1
                if position == 0:
                    tx.text(0.0, y, str(line_number), va="top")
                tx.text(0.12, y, str(number), va="top")
                tx.text(0.27, y, textwrap.shorten(block.text, 34), va="top")
                y -= 0.1
        y = 0.36
        tx.plot([0, 1], [y + 0.03, y + 0.03], lw=0.4, color=RULE)
        tx.text(0.0, y, "joined in reading order", va="top")
        tx.text(0.0, y - 0.09, textwrap.fill(joined, 40), va="top", linespacing=1.25)


def draw_table(ax, header: tuple[str, ...], rows: list[tuple[str, ...]]) -> None:
    columns = (0.04, 0.24, 0.62)
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    y = 0.88
    for x, text in zip(columns, header):
        ax.text(x, y, text, va="center")
    ax.plot([0, 1], [y - 0.1, y - 0.1], lw=0.5, color=BLACK)
    y -= 0.25
    for row in rows:
        for x, text in zip(columns, row):
            ax.text(x, y, text, va="center")
        y -= 0.21
    ax.plot([0, 1], [y + 0.08, y + 0.08], lw=0.5, color=BLACK)


def draw_similarity(sub, data: RunData) -> None:
    """b) Similarity of label and OCR text."""
    sub.text(0.0, 0.98, "b)", fontsize=11, ha="left", va="top")
    grid = sub.add_gridspec(2, 3, hspace=0.25, wspace=0.12,
                            left=0.06, right=0.99, top=0.9, bottom=0.02)
    for row, (pathway_id, label) in enumerate(FIG8_SIMILARITY):
        box = data.added_box(pathway_id, label)
        blocks = data.blocks_in(pathway_id, box)
        ocr_text = " ".join(block.text for block in reading_order(blocks))
        score = similarity(ocr_text, box.name)
        verdict = "confirmed" if score >= LABEL_MIN_SIMILARITY else "not confirmed"
        show_added_box(sub.add_subplot(grid[row, 0]), data, pathway_id, box, blocks)
        draw_table(
            sub.add_subplot(grid[row, 1:]),
            ("", "label of the added box", "OCR text"),
            [
                ("text", box.name, ocr_text),
                ("normalised", normalise(box.name), normalise(ocr_text)),
                ("similarity", f"{score:.2f} ({verdict})", ""),
            ],
        )


def draw_fig8(data: RunData, out_dir: Path) -> None:
    fig = plt.figure(figsize=(7.0, 5.6))
    top, bottom = fig.subfigures(2, 1, height_ratios=[3.3, 2.3], hspace=0.04)
    draw_joined(top, data)
    draw_similarity(bottom, data)
    save(fig, out_dir, "SI_Fig8")


def main(args: list[str]) -> None:
    run_dir = find_run(args, question="Which results should the figures show?")
    out_dir = OUTPUT_DIR / f"{run_dir.parent.name}_{run_dir.name}"
    blocks_csv = out_dir / "blocks.csv"
    if not blocks_csv.is_file():
        raise RuntimeError(
            f"No {shown(blocks_csv)}; run validation/validate.py {shown(run_dir)} first"
        )
    pathway_ids = sorted({FIG7_PATHWAY} | {pid for pid, _ in FIG8_JOINED + FIG8_SIMILARITY})
    missing = [pid for pid in pathway_ids
               if not (run_dir / ENRICHED_KGML_DIRNAME / f"{pid}.kgml").is_file()]
    if missing:
        raise RuntimeError(f"Not part of {shown(run_dir)}: " + ", ".join(missing))
    no_image = [pid for pid in pathway_ids if not (KEGG_CACHE_DIR / f"{pid}.png").is_file()]
    if no_image:
        raise RuntimeError(f"No map image in {shown(KEGG_CACHE_DIR)} for " + ", ".join(no_image))

    data = RunData(run_dir, blocks_csv)
    draw_fig7(data, out_dir)
    draw_fig8(data, out_dir)


if __name__ == "__main__":
    main(sys.argv[1:])

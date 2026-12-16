#!/usr/bin/env python3
"""Draw the map image, the original KGML and the enriched KGML side by side.

    python validation/create_image_comp.py                                 asks for the run
    python validation/create_image_comp.py results/my_selection/<timestamp>

Writes one PNG per map to validation/output/<data name>_<timestamp>/image_comparison/.
Relations are drawn as straight lines between the boxes, reactions as lines from the
substrate to the enzyme box and from there to the product. The curved lines of the map
are not in the KGML. Everything added by KEGGfill is orange.
"""

from __future__ import annotations

import math
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parents[1]
for folder in (REPO_ROOT / "src", REPO_ROOT / "validation"):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from validate import OUTPUT_DIR, find_run, shown

from config import ENRICHED_KGML_DIRNAME, KEGG_CACHE_DIR, ORIGINAL_KGML_DIRNAME

OUT_DIRNAME = "image_comparison"
PANEL_TITLES = ("KEGG map image", "Original KGML", "Enriched KGML (KEGGfill)")
HEADER_PX = 44
GAP_PX = 24

KEGG_LINE = (85, 85, 85)
ADDED_LINE = (232, 89, 12)          # same orange as in the enriched KGML
GROUP_LINE = (150, 150, 150)
ARROW_SUBTYPES = {
    "activation", "expression", "indirect effect", "phosphorylation", "dephosphorylation",
    "ubiquitination", "glycosylation", "methylation", "state change",
}
BAR_SUBTYPES = {"inhibition", "repression"}
DASHED_SUBTYPES = {"indirect effect", "missing interaction"}

FONT_FILES = [
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/Library/Fonts/Arial.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "C:/Windows/Fonts/arial.ttf",
]
_fonts: dict[int, ImageFont.ImageFont] = {}


def font(size: int) -> ImageFont.ImageFont:
    """Arial or DejaVu Sans because of the Greek letters, otherwise the Pillow default."""
    if size not in _fonts:
        for path in FONT_FILES:
            if Path(path).is_file():
                _fonts[size] = ImageFont.truetype(path, size)
                break
        else:
            _fonts[size] = ImageFont.load_default(size=size)
    return _fonts[size]


@dataclass
class Shape:
    """KGML entry, x and y are the centre."""

    entry_id: str
    entry_type: str
    added: bool
    kind: str
    label: str
    fg: str | None
    bg: str | None
    x: float = 0.0
    y: float = 0.0
    width: float = 0.0
    height: float = 0.0
    points: list[tuple[float, float]] = field(default_factory=list)

    @property
    def centre(self) -> tuple[float, float]:
        if self.points:
            return self.points[len(self.points) // 2]
        return self.x, self.y


@dataclass
class Edge:
    source: str
    target: str
    subtypes: set[str]
    added: bool


def colour(value: str) -> str | None:
    """KGML writes "none" for no frame or no fill."""
    return None if value == "none" else value


def read_kgml(path: Path, original: Path | None = None) -> tuple[dict[str, Shape], list[Edge]]:
    """Shapes and edges of a KGML file.

    If original is given, entries and reactions that are not in it are marked as added.
    """
    root = ET.parse(path).getroot()
    kegg_entries = kegg_reactions = None
    if original is not None:
        kegg = ET.parse(original).getroot()
        kegg_entries = {e.get("id") for e in kegg.findall("entry")}
        kegg_reactions = {r.get("id") for r in kegg.findall("reaction")}
    shapes: dict[str, Shape] = {}
    for entry in root.findall("entry"):
        graphics = entry.find("graphics")
        if graphics is None:
            continue
        name = entry.get("name", "")
        shape = Shape(
            entry_id=entry.get("id", ""),
            entry_type=entry.get("type", ""),
            added=name.startswith("keggfill")
            or (kegg_entries is not None and entry.get("id") not in kegg_entries),
            kind=graphics.get("type", "rectangle"),
            label=graphics.get("name", ""),
            fg=colour(graphics.get("fgcolor", "#000000")),
            bg=colour(graphics.get("bgcolor", "#FFFFFF")),
        )
        if graphics.get("coords"):
            numbers = [float(n) for n in graphics.get("coords").split(",")]
            shape.points = list(zip(numbers[0::2], numbers[1::2]))
        else:
            shape.x, shape.y = float(graphics.get("x", 0)), float(graphics.get("y", 0))
            shape.width = float(graphics.get("width", 0))
            shape.height = float(graphics.get("height", 0))
        shapes[shape.entry_id] = shape

    edges: list[Edge] = []
    for relation in root.findall("relation"):
        first, second, kind = relation.get("entry1"), relation.get("entry2"), relation.get("type")
        subtypes = {s.get("name", "") for s in relation.findall("subtype")}
        added = "keggfill" in subtypes
        compounds = [s.get("value") for s in relation.findall("subtype")
                     if s.get("name") == "compound" and s.get("value") in shapes]
        if kind == "ECrel":
            continue                        # same steps as the reactions below
        if kind == "maplink":
            for compound in compounds:
                for end in (first, second):
                    if shapes.get(end) and shapes[end].entry_type == "map":
                        edges.append(Edge(compound, end, {"missing interaction"}, added))
            continue
        if compounds:
            edges.append(Edge(first, compounds[0], subtypes - BAR_SUBTYPES, added))
            edges.append(Edge(compounds[0], second, subtypes, added))
        else:
            edges.append(Edge(first, second, subtypes, added))

    for reaction in root.findall("reaction"):
        heads = {"activation"} if reaction.get("type") == "irreversible" else set()
        added = kegg_reactions is not None and reaction.get("id") not in kegg_reactions
        substrates = [s.get("id") for s in reaction.findall("substrate")]
        products = [p.get("id") for p in reaction.findall("product")]
        enzyme = shapes.get(reaction.get("id"))
        if enzyme is not None and not enzyme.points:
            # substrate to enzyme box to product, as on the map
            edges += [Edge(s, enzyme.entry_id, set(), added) for s in substrates]
            edges += [Edge(enzyme.entry_id, p, heads, added) for p in products]
        else:                               # enzyme drawn as a line (global maps) or missing
            edges += [Edge(s, p, heads, added) for s in substrates for p in products]
    return shapes, edges


def border_point(shape: Shape, toward: tuple[float, float]) -> tuple[float, float]:
    """Point where the line from the centre to toward crosses the border."""
    cx, cy = shape.centre
    dx, dy = toward[0] - cx, toward[1] - cy
    if shape.points or (dx == 0 and dy == 0):
        return cx, cy
    if shape.kind == "circle":
        radius = shape.width / 2
        length = math.hypot(dx, dy)
        return cx + dx / length * radius, cy + dy / length * radius
    half_w, half_h = shape.width / 2, shape.height / 2
    t = min(half_w / abs(dx) if dx else math.inf, half_h / abs(dy) if dy else math.inf)
    return cx + dx * min(t, 1.0), cy + dy * min(t, 1.0)


def dashed_line(draw: ImageDraw.ImageDraw, start, end, colour, width: int,
                dash: float = 6, gap: float = 4) -> None:
    length = math.dist(start, end)
    if length == 0:
        return
    ux, uy = (end[0] - start[0]) / length, (end[1] - start[1]) / length
    pos = 0.0
    while pos < length:
        stop = min(pos + dash, length)
        draw.line([(start[0] + ux * pos, start[1] + uy * pos),
                   (start[0] + ux * stop, start[1] + uy * stop)], fill=colour, width=width)
        pos = stop + gap


def draw_edge(draw: ImageDraw.ImageDraw, shapes: dict[str, Shape], edge: Edge) -> None:
    source, target = shapes.get(edge.source), shapes.get(edge.target)
    if source is None or target is None or source is target:
        return
    start = border_point(source, target.centre)
    end = border_point(target, source.centre)
    length = math.dist(start, end)
    if length < 1:
        return
    colour = ADDED_LINE if edge.added else KEGG_LINE
    width = 3 if edge.added else 1
    if edge.subtypes & DASHED_SUBTYPES:
        dashed_line(draw, start, end, colour, width)
    else:
        draw.line([start, end], fill=colour, width=width)

    ux, uy = (end[0] - start[0]) / length, (end[1] - start[1]) / length
    size = 9 if edge.added else 7
    if edge.subtypes & BAR_SUBTYPES:
        draw.line([(end[0] - uy * size * 0.7, end[1] + ux * size * 0.7),
                   (end[0] + uy * size * 0.7, end[1] - ux * size * 0.7)], fill=colour, width=width + 1)
    elif edge.subtypes & ARROW_SUBTYPES:
        base = (end[0] - ux * size, end[1] - uy * size)
        draw.polygon([end, (base[0] - uy * size * 0.5, base[1] + ux * size * 0.5),
                      (base[0] + uy * size * 0.5, base[1] - ux * size * 0.5)], fill=colour)


def box_text(shape: Shape) -> str:
    if shape.added:
        return shape.label
    text = shape.label.removeprefix("TITLE:")
    return text if shape.entry_type == "map" else text.split(",")[0].strip()


def fit_text(draw: ImageDraw.ImageDraw, text: str, width: float, height: float) -> tuple:
    """Wrap the text and find the largest font size (max. 12) that fits into the box."""
    words = text.split()
    for size in range(12, 4, -1):
        lines, line = [], ""
        for word in words:
            candidate = f"{line} {word}".strip()
            if line and draw.textlength(candidate, font=font(size)) > width - 2:
                lines.append(line)
                line = word
            else:
                line = candidate
        lines.append(line)
        if (max(draw.textlength(ln, font=font(size)) for ln in lines) <= width - 2
                and len(lines) * (size + 1) <= max(height, size + 1)):
            return "\n".join(lines), size
    return text, 5


def draw_shape(draw: ImageDraw.ImageDraw, shape: Shape) -> None:
    if shape.points:
        draw.line(shape.points, fill=shape.fg or "#000000", width=3)
        return
    left, top = shape.x - shape.width / 2, shape.y - shape.height / 2
    box = [left, top, left + shape.width, top + shape.height]
    if shape.entry_type == "group":
        for a, b in [((box[0], box[1]), (box[2], box[1])), ((box[2], box[1]), (box[2], box[3])),
                     ((box[2], box[3]), (box[0], box[3])), ((box[0], box[3]), (box[0], box[1]))]:
            dashed_line(draw, a, b, GROUP_LINE, 1, dash=4, gap=3)
        return
    if shape.kind == "circle":
        draw.ellipse(box, fill=shape.bg, outline=shape.fg, width=1)
        if shape.label:
            draw.text((shape.x, top + shape.height + 1), shape.label, fill="#000000",
                      font=font(8), anchor="ma")
        return
    if shape.kind == "roundrectangle":
        draw.rounded_rectangle(box, radius=min(6, shape.height / 2), fill=shape.bg,
                               outline=shape.fg, width=2 if shape.added else 1)
    elif shape.added:                     # EC box from the ec KGML
        draw.rectangle(box, fill=shape.bg, outline=ADDED_LINE, width=2)
    else:
        draw.rectangle(box, fill=shape.bg, outline=shape.fg, width=1)
    text, size = fit_text(draw, box_text(shape), shape.width, shape.height)
    if text:
        draw.multiline_text((shape.x, shape.y), text, fill="#000000", font=font(size),
                            anchor="mm", align="center", spacing=1)


def draw_kgml(path: Path, size: tuple[int, int], original: Path | None = None) -> Image.Image:
    shapes, edges = read_kgml(path, original)
    panel = Image.new("RGB", size, "white")
    draw = ImageDraw.Draw(panel)
    order = sorted(shapes.values(), key=lambda s: (s.entry_type != "group", s.added))
    for shape in order:
        if shape.entry_type == "group":
            draw_shape(draw, shape)
    for edge in sorted(edges, key=lambda e: e.added):
        draw_edge(draw, shapes, edge)
    for shape in order:
        if shape.entry_type != "group":
            draw_shape(draw, shape)
    return panel


def count_additions(enriched: Path, original: Path) -> str:
    """Number of added entries, relations and reactions as text."""
    kegg, root = ET.parse(original).getroot(), ET.parse(enriched).getroot()
    kegg_entries = {e.get("id") for e in kegg.findall("entry")}
    kegg_reactions = {r.get("id") for r in kegg.findall("reaction")}
    entries = sum(e.get("id") not in kegg_entries for e in root.findall("entry"))
    relations = sum(any(s.get("name") == "keggfill" for s in r.findall("subtype"))
                    for r in root.findall("relation"))
    reactions = sum(r.get("id") not in kegg_reactions for r in root.findall("reaction"))
    text = f"+{entries} entries, +{relations} relations"
    return text + (f", +{reactions} reactions" if reactions else "")


def compose(pathway_id: str, run_dir: Path, out_path: Path) -> None:
    image = Image.open(KEGG_CACHE_DIR / f"{pathway_id}.png").convert("RGB")
    panels = [
        image,
        draw_kgml(run_dir / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml", image.size),
        draw_kgml(run_dir / ENRICHED_KGML_DIRNAME / f"{pathway_id}.kgml", image.size,
                  original=run_dir / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml"),
    ]
    width, height = image.size
    sheet = Image.new("RGB", (3 * width + 4 * GAP_PX, height + HEADER_PX + GAP_PX), "white")
    draw = ImageDraw.Draw(sheet)
    for number, (panel, title) in enumerate(zip(panels, PANEL_TITLES)):
        left = GAP_PX + number * (width + GAP_PX)
        draw.text((left, HEADER_PX // 2), f"{pathway_id}: {title}", fill="#000000",
                  font=font(22), anchor="lm")
        sheet.paste(panel, (left, HEADER_PX))
        draw.rectangle([left - 1, HEADER_PX - 1, left + width, HEADER_PX + height],
                       outline=(200, 200, 200))
    sheet.save(out_path, optimize=True)


def main(args: list[str]) -> None:
    run_dir = find_run(args, question="For which results should the comparison images be drawn?")
    pathway_ids = sorted(path.stem for path in (run_dir / ENRICHED_KGML_DIRNAME).glob("*.kgml"))
    missing = [pid for pid in pathway_ids
               if not (KEGG_CACHE_DIR / f"{pid}.png").is_file()
               or not (run_dir / ORIGINAL_KGML_DIRNAME / f"{pid}.kgml").is_file()]
    if missing:
        raise RuntimeError("Map image or original KGML missing for " + ", ".join(missing))

    out_dir = OUTPUT_DIR / f"{run_dir.parent.name}_{run_dir.name}" / OUT_DIRNAME
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Run {shown(run_dir)}: {len(pathway_ids)} maps")
    for number, pathway_id in enumerate(pathway_ids, start=1):
        out_path = out_dir / f"{pathway_id}.png"
        compose(pathway_id, run_dir, out_path)
        added = count_additions(run_dir / ENRICHED_KGML_DIRNAME / f"{pathway_id}.kgml",
                                run_dir / ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml")
        print(f"  [{number:>3}/{len(pathway_ids)}] {pathway_id:<10} drawn    {out_path.name}, "
              f"{added} in orange", flush=True)
    print(f"\n{len(pathway_ids)} images in {shown(out_dir)}/")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.")
        sys.exit(130)
    except RuntimeError as exc:
        print(exc)
        sys.exit(1)

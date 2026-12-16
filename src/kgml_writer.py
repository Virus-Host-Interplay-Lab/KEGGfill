"""Step 4: check the answers and add the accepted items to the original KGML.

Text labels become entries of type other. Edges become relations of type PPrel, PCrel
if one end is a compound or GErel if the line passes a DNA circle, with a keggfill
subtype. Bonds of glycan drawings can also have the subtypes keggfill_linkage (number
printed at the residue) and keggfill_on_entry (gene drawn on the bond).

Arrows between two compounds are looked up in the ec and rn KGML of the same map. If an
enzyme box on this step has no reaction yet, the reaction is added for this box instead
of a relation. gene_name labels that are EC boxes in the ec KGML are added as enzyme
entries.

enrichments.csv lists all items of the answers and whether they were added.
"""

from __future__ import annotations

import csv
import json
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

import config
from menus import LINE
from data_loader import reference_ids
from results import build_subdir, display_path, update_run_info

CONFIDENCE_RANK = {"low": 0, "medium": 1, "high": 2}
ARROW_HEADS = {"arrow", "bar", "none"}
LINE_STYLES = {"solid", "dashed"}
NODE_KINDS = {"entry", "process"}
ATTRIBUTE_QUOTE = {'"': "&quot;"}         # for subtype values from the answer
PROCESS_KINDS = {
    "process", "stimulus", "molecule_group", "organism_group", "cell_or_tissue", "place",
    "gene_name", "drawing", "drawing_label", "structure_text", "annotation", "heading",
}
# Kinds that can have a region, the box around the whole drawn object (e.g. a cell or a virus)
REGION_KINDS = {"molecule_group", "organism_group", "cell_or_tissue", "drawing"}
ENRICHMENT_COLUMNS = [
    "pathway_id", "item", "answer_id", "label", "kind", "region", "source", "target", "drawn",
    "confidence", "status", "kgml", "detail", "evidence",
]


@dataclass
class Entry:
    id: str
    type: str
    name: str
    x: float | None
    y: float | None
    w: float
    h: float
    line: bool = False      # gene on a bond of a glycan drawing


def read_original(kgml_text: str) -> tuple:
    """Entries by id, and the entry pairs of all relations."""
    root = ET.fromstring(kgml_text.encode("utf-8"))
    entries = {}
    for element in root.findall("entry"):
        graphics = element.find("graphics")
        attrs = graphics.attrib if graphics is not None else {}
        x, y = attrs.get("x"), attrs.get("y")
        entries[element.get("id")] = Entry(
            id=element.get("id"),
            type=element.get("type", ""),
            name=attrs.get("name", ""),
            x=float(x) if x else None,
            y=float(y) if y else None,
            w=float(attrs.get("width") or 0.0),
            h=float(attrs.get("height") or 0.0),
            line=attrs.get("type") == "line",
        )
    pairs = {(r.get("entry1"), r.get("entry2")) for r in root.findall("relation")}
    return entries, pairs


def read_reactions(kgml_text: str) -> set:
    """Entry pairs connected by a reaction, in both directions.

    Pairs are substrate and product, and the enzyme (id of the reaction) and each compound.
    """
    root = ET.fromstring(kgml_text.encode("utf-8"))
    pairs = set()
    for reaction in root.findall("reaction"):
        substrates = [s.get("id") for s in reaction.findall("substrate")]
        products = [p.get("id") for p in reaction.findall("product")]
        joined = [(s, p) for s in substrates for p in products]
        joined += [(reaction.get("id"), c) for c in substrates + products]
        pairs.update(joined)
        pairs.update((b, a) for a, b in joined)
    return pairs


def read_groups(kgml_text: str) -> dict:
    """Component ids of each group entry."""
    root = ET.fromstring(kgml_text.encode("utf-8"))
    return {e.get("id"): {c.get("id") for c in e.findall("component")}
            for e in root.findall("entry") if e.get("type") == "group"}


def joined_by_kegg(a: str, b: str, pairs: set, groups: dict):
    """Look for a relation between a and b in the other direction or through a complex.

    For a molecule, relations of its complex count too, for a complex those of its members.
    """
    def around(x):
        return {x} | groups.get(x, set()) | {g for g, members in groups.items() if x in members}
    for p in sorted(around(a)):
        for q in sorted(around(b)):
            for pair in ((p, q), (q, p)):
                if pair != (a, b) and pair in pairs:
                    return pair
    return None


def check_structure(answer) -> list:
    """List what does not match the answer format."""
    if not isinstance(answer, dict):
        return ["the answer is not a JSON object"]
    problems = []
    for key, kind in (("processes", list), ("edges", list), ("notes", str)):
        if not isinstance(answer.get(key), kind):
            problems.append(f"'{key}' missing or not a {kind.__name__}")
    if problems:
        return problems
    for n, p in enumerate(answer["processes"], start=1):
        if not isinstance(p, dict):
            problems.append(f"process {n}: not an object")
            continue
        for key in ("id", "label", "evidence"):
            if not isinstance(p.get(key), str):
                problems.append(f"process {n}: '{key}' missing or not text")
        for key in ("x", "y", "width", "height"):
            if not isinstance(p.get(key), (int, float)) or isinstance(p.get(key), bool):
                problems.append(f"process {n}: '{key}' missing or not a number")
        region = p.get("region", [])
        if not isinstance(region, list) or not all(
                isinstance(v, (int, float)) and not isinstance(v, bool) for v in region):
            problems.append(f"process {n}: 'region' must be a list of numbers")
        if p.get("kind") not in PROCESS_KINDS:
            problems.append(f"process {n}: kind must be one of {', '.join(sorted(PROCESS_KINDS))}")
        if p.get("confidence") not in CONFIDENCE_RANK:
            problems.append(f"process {n}: confidence must be high, medium or low")
    for n, e in enumerate(answer["edges"], start=1):
        if not isinstance(e, dict):
            problems.append(f"edge {n}: not an object")
            continue
        for side in ("source", "target"):
            node = e.get(side)
            if not (isinstance(node, dict) and node.get("kind") in NODE_KINDS
                    and isinstance(node.get("id"), str)):
                problems.append(f"edge {n}: '{side}' must be {{kind: entry|process, id: text}}")
        if e.get("arrow_head") not in ARROW_HEADS:
            problems.append(f"edge {n}: arrow_head must be arrow, bar or none")
        if e.get("line_style") not in LINE_STYLES:
            problems.append(f"edge {n}: line_style must be solid or dashed")
        if not isinstance(e.get("through_dna"), bool):
            problems.append(f"edge {n}: through_dna must be true or false")
        if not isinstance(e.get("on_entry", ""), str):
            problems.append(f"edge {n}: on_entry must be text")
        if not isinstance(e.get("linkage", ""), str):
            problems.append(f"edge {n}: linkage must be text")
        if e.get("confidence") not in CONFIDENCE_RANK:
            problems.append(f"edge {n}: confidence must be high, medium or low")
        if not isinstance(e.get("evidence"), str):
            problems.append(f"edge {n}: 'evidence' missing or not text")
    return problems


def region_of(label: dict) -> list:
    """Region as centre x, centre y, width, height, empty if there is none."""
    region = label.get("region", [])
    return list(region) if label["kind"] in REGION_KINDS and len(region) == 4 else []


def write_table(path: Path, columns: list, rows: list) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def covering_entry(entries: dict, x: float, y: float):
    """Original box at (x, y), without groups and the map title."""
    for entry in entries.values():
        if entry.x is None or entry.type == "group" or entry.name.startswith("TITLE:"):
            continue
        if abs(x - entry.x) <= entry.w / 2 and abs(y - entry.y) <= entry.h / 2:
            return entry
    return None


@dataclass
class Additions:
    """Everything added to one map, and its rows for enrichments.csv."""

    processes: list = field(default_factory=list)   # (kgml id, process dict)
    relations: list = field(default_factory=list)   # (entry1, entry2, edge dict, compound at one end)
    rows: list = field(default_factory=list)
    process_rows: dict = field(default_factory=dict)   # row by kgml id
    relation_rows: list = field(default_factory=list)  # same order as relations
    left_out: list = field(default_factory=list)       # (source, target, row), already_in_reaction
    enzymes: dict = field(default_factory=dict)        # ec entry by kgml id of the label
    reactions: dict = field(default_factory=dict)      # reaction by id of the enzyme entry


def plan_additions(pathway_id: str, answer: dict, entries: dict, pairs: set,
                   min_confidence: str = config.MIN_CONFIDENCE, reactions: set = frozenset(),
                   keep_unlinked: bool = config.KEEP_LABELS_WITHOUT_EDGE,
                   groups: dict | None = None) -> Additions:
    """Decide which labels and edges of an answer are added.

    Labels get their KGML ids at the end, because labels without an edge are left out
    if keep_unlinked is False.
    """
    result = Additions()
    minimum = CONFIDENCE_RANK[min_confidence]
    next_id = max((int(i) for i in entries if i.isdigit()), default=0) + 1
    process_ids, skipped_processes, process_rows, edge_rows = {}, {}, {}, []

    def row(item, answer_id, status, **values):
        result.rows.append({"pathway_id": pathway_id, "item": item, "answer_id": answer_id,
                            "status": status, **values})

    for p in answer["processes"]:
        values = {"label": p["label"], "kind": p["kind"], "confidence": p["confidence"],
                  "evidence": p["evidence"], "region": " ".join(str(round(v)) for v in region_of(p))}
        on_box = covering_entry(entries, p["x"], p["y"])
        twin = next((q for _, q in result.processes if q["label"].strip().lower()
                     == p["label"].strip().lower() and abs(q["x"] - p["x"]) <= 5
                     and abs(q["y"] - p["y"]) <= 5), None)
        if p["id"] in process_ids or p["id"] in skipped_processes:
            status, detail = "duplicate_id", f"id {p['id']} used twice"
        elif CONFIDENCE_RANK[p["confidence"]] < minimum:
            status, detail = "low_confidence", f"below {min_confidence}"
        elif on_box is not None:
            status, detail = "on_existing_entry", f"lies on entry {on_box.id} ({on_box.name})"
        elif twin is not None:
            status, detail = "duplicate", "same text at the same place"
        else:
            key = f"process:{p['id']}"
            process_ids[p["id"]] = key
            result.processes.append((key, p))
            row("process", p["id"], "added", kgml="", detail="", **values)
            process_rows[key] = result.rows[-1]
            continue
        skipped_processes.setdefault(p["id"], status)
        row("process", p["id"], status, kgml="", detail=detail, **values)

    added_pairs = set()
    for n, e in enumerate(answer["edges"], start=1):
        # on_entry must be a gene drawn as a line, otherwise the edge is used without it
        on_entry, link_note = e.get("on_entry", "").strip(), ""
        if on_entry and not (on_entry in entries and entries[on_entry].line):
            on_entry, link_note = "", f"on_entry {e['on_entry']} dropped: no line entry with this id"
        linkage = e.get("linkage", "").strip()
        e = {**e, "on_entry": on_entry, "linkage": linkage}
        drawn = (f"{e['arrow_head']}, {e['line_style']}" + (", through DNA" if e["through_dna"] else "")
                 + (f", linkage {linkage}" if linkage else "") + (f", on entry {on_entry}" if on_entry else ""))
        values = {"source": f"{e['source']['kind']} {e['source']['id']}",
                      "target": f"{e['target']['kind']} {e['target']['id']}", "drawn": drawn,
                      "confidence": e["confidence"], "evidence": e["evidence"]}
        ends, problem = [], None
        for side in ("source", "target"):
            node = e[side]
            if node["kind"] == "entry":
                entry = entries.get(node["id"])
                if entry is None or entry.name.startswith("TITLE:"):
                    problem = ("unknown_entry", f"no entry {node['id']} in the KGML")
                ends.append(node["id"])
            elif node["id"] in process_ids:
                ends.append(process_ids[node["id"]])
            elif node["id"] in skipped_processes:
                problem = ("process_skipped", (f"process {node['id']} was not added "
                           f"({skipped_processes[node['id']]})"))
                ends.append(None)
            else:
                problem = ("unknown_process", f"no process {node['id']} in the answer")
                ends.append(None)
        if problem is None and CONFIDENCE_RANK[e["confidence"]] < minimum:
            problem = ("low_confidence", f"below {min_confidence}")
        if problem is None:
            molecules = all(
                e[side]["kind"] == "entry" and entries[e[side]["id"]].type not in ("map", "compound")
                for side in ("source", "target")
            )
            similar = joined_by_kegg(ends[0], ends[1], pairs, groups or {}) if molecules else None
            if ends[0] == ends[1]:
                problem = ("loop", "source and target are the same")
            elif tuple(ends) in pairs:
                problem = ("already_in_kgml", f"relation {ends[0]} -> {ends[1]} exists")
            elif similar:
                problem = ("already_in_kgml", (f"relation {similar[0]} -> {similar[1]} joins the "
                                               f"same molecules (other direction or complex)"))
            elif tuple(ends) in reactions:
                problem = ("already_in_reaction", f"a reaction joins {ends[0]} and {ends[1]}")
            elif tuple(ends) in added_pairs:
                problem = ("duplicate", "same pair reported twice")
        if problem:
            row("edge", f"edge {n}", problem[0], kgml="", detail=problem[1], label="", **values)
            if problem[0] == "already_in_reaction":
                result.left_out.append((ends[0], ends[1], result.rows[-1]))
            continue
        added_pairs.add(tuple(ends))
        compound = any(e[side]["kind"] == "entry" and entries[e[side]["id"]].type == "compound"
                       for side in ("source", "target"))
        result.relations.append((ends[0], ends[1], e, compound))
        row("edge", f"edge {n}", "added", kgml="", detail=link_note, label="", **values)
        edge_rows.append(result.rows[-1])

    linked = {end for a, b, _, _ in result.relations for end in (a, b)}
    kgml_ids, kept = {}, []
    for key, p in result.processes:
        if key not in linked and not keep_unlinked:
            process_rows[key].update(status="no_edge", detail="no added edge starts or ends here")
            continue
        kgml_ids[key] = str(next_id)
        next_id += 1
        process_rows[key]["kgml"] = f"entry {kgml_ids[key]}"
        result.process_rows[kgml_ids[key]] = process_rows[key]
        kept.append((kgml_ids[key], p))
    result.processes = kept
    result.relations = [(kgml_ids.get(a, a), kgml_ids.get(b, b), e, compound)
                        for a, b, e, compound in result.relations]
    for (a, b, _, _), edge_row in zip(result.relations, edge_rows):
        edge_row["kgml"] = f"relation {a} -> {b}"
    result.relation_rows = edge_rows
    return result


@dataclass
class Reference:
    """ec or rn KGML of a map."""

    name: str                                   # e.g. ec00232
    entries: dict                               # XML elements by id
    reactions: list


def read_reference(path: Path) -> Reference:
    root = ET.fromstring(path.read_bytes())
    return Reference(name=path.stem, entries={e.get("id"): e for e in root.findall("entry")},
                     reactions=root.findall("reaction"))


def _position(element) -> tuple | None:
    graphics = element.find("graphics")
    if graphics is None or not graphics.get("x"):
        return None
    return float(graphics.get("x")), float(graphics.get("y"))


def _ids(reaction, tag: str) -> list:
    return [c.get("id") for c in reaction.findall(tag)]


def attach_enzymes(additions: Additions, entries: dict, kegg_reactions: set,
                   references: list) -> None:
    """Replace arrows between two compounds by reactions from the ec and rn KGML.

    Compounds have the same entry ids in all KGML files of a map, enzyme boxes are
    matched by position. additions is changed in place.
    """
    if not references:
        return
    labels = {kgml_id: (round(p["x"]), round(p["y"])) for kgml_id, p in additions.processes}

    # gene_name labels that are EC boxes in the ec KGML
    for kgml_id, p in additions.processes:
        if p["kind"] != "gene_name":
            continue
        x, y = labels[kgml_id]
        for reference in references:
            for element in reference.entries.values():
                pos = _position(element)
                if (element.get("type") == "enzyme" and pos
                        and abs(pos[0] - x) <= config.LABEL_ON_BOX_PX
                        and abs(pos[1] - y) <= config.LABEL_ON_BOX_PX
                        and element.find("graphics").get("name") == p["label"]):
                    additions.enzymes[kgml_id] = element
                    additions.process_rows[kgml_id]["detail"] = (
                        f"EC box placed as entry {element.get('id')} of {reference.name}")
                    break
            if kgml_id in additions.enzymes:
                break

    def box_at(pos):
        """Original entry at this position, or an added label close to it."""
        for entry in entries.values():
            if entry.type not in ("compound", "map") and (entry.x, entry.y) == pos:
                return entry.id, entry.type
        for kgml_id, (x, y) in labels.items():
            if abs(x - pos[0]) <= config.LABEL_ON_BOX_PX and abs(y - pos[1]) <= config.LABEL_ON_BOX_PX:
                return kgml_id, "EC box" if kgml_id in additions.enzymes else "label"
        return None, None

    def lookup(a, b):
        """Enzyme boxes between a and b that have no reaction yet, or the reason for none."""
        hits, against = [], False
        for reference in references:
            for reaction in reference.reactions:
                substrates, products = _ids(reaction, "substrate"), _ids(reaction, "product")
                if (a in substrates and b in products
                        or b in substrates and a in products and reaction.get("type") == "reversible"):
                    hits.append((reference, reaction))
                elif b in substrates and a in products:
                    against = True
        if not hits:
            reason = ("against an irreversible reaction" if against
                      else "no reaction between these compounds in ec/rn KGML")
            return [], reason
        boxes, why, seen = [], set(), set()
        for reference, reaction in hits:
            pos = _position(reference.entries[reaction.get("id")])
            if pos is None:
                why.add(f"{reference.name} draws the step as a line without a box")
                continue
            box, kind = box_at(pos)
            if box is None:
                why.add("no box at that place")
                continue
            if box in seen:
                continue
            seen.add(box)
            if box in kegg_reactions:
                why.add("every box already has a KEGG reaction")
                continue
            boxes.append((box, kind, reference, reaction))
        return boxes, "; ".join(sorted(why))

    def add(boxes, row):
        notes = []
        for box, kind, reference, reaction in boxes:
            if box not in additions.reactions:
                def compounds(tag):
                    return [(c.get("id"), c.get("name")) for c in reaction.findall(tag)
                            if c.get("id") in entries and entries[c.get("id")].type == "compound"]
                additions.reactions[box] = {
                    "name": reaction.get("name"), "type": reaction.get("type"),
                    "substrates": compounds("substrate"), "products": compounds("product"),
                    "source": reference.name,
                }
            notes.append(f"entry {box} ({kind}, {reference.name})")
        row["kgml"] = ", ".join(f"reaction {box}" for box, *_ in boxes)
        row["detail"] = "; ".join(filter(None, [row.get("detail", ""),
                                               "enzyme " + ", ".join(notes)]))

    def is_compound(x):
        return x in entries and entries[x].type == "compound"

    kept, kept_rows = [], []
    for relation, row in zip(additions.relations, additions.relation_rows):
        a, b = relation[0], relation[1]
        if is_compound(a) and is_compound(b):
            boxes, reason = lookup(a, b)
            if boxes:
                add(boxes, row)
                continue
            row["detail"] = "; ".join(filter(None, [row.get("detail", ""), f"no enzyme: {reason}"]))
        kept.append(relation)
        kept_rows.append(row)
    additions.relations, additions.relation_rows = kept, kept_rows

    for a, b, row in additions.left_out:
        if is_compound(a) and is_compound(b):
            boxes, _ = lookup(a, b)
            if boxes:
                add(boxes, row)


def entry_xml(kgml_id: str, process: dict) -> str:
    def number(value):
        return str(round(value))

    return (
        f'    <entry id="{kgml_id}" name="{config.PROCESS_ENTRY_PREFIX}{process["kind"]}" '
        f'type="other">\n'
        f'        <graphics name={quoteattr(process["label"])} '
        f'fgcolor="{config.PROCESS_FGCOLOR}" bgcolor="{config.PROCESS_BGCOLOR}"\n'
        f'             type="roundrectangle" x="{number(process["x"])}" y="{number(process["y"])}" '
        f'width="{number(process["width"])}" height="{number(process["height"])}"/>\n'
        f'    </entry>\n'
    )


def enzyme_xml(kgml_id: str, element) -> str:
    """EC box from the ec KGML, with the id of the label."""
    graphics = element.find("graphics")
    reaction = f' reaction={quoteattr(element.get("reaction"))}' if element.get("reaction") else ""
    return (
        f'    <entry id="{kgml_id}" name={quoteattr(element.get("name"))} type="enzyme"{reaction}>\n'
        f'        <graphics name={quoteattr(graphics.get("name"))} '
        f'fgcolor="{config.ENZYME_FGCOLOR}" bgcolor="{config.ENZYME_BGCOLOR}"\n'
        f'             type="rectangle" x="{graphics.get("x")}" y="{graphics.get("y")}" '
        f'width="{graphics.get("width")}" height="{graphics.get("height")}"/>\n'
        f'    </entry>\n'
    )


def reaction_xml(enzyme_id: str, reaction: dict) -> str:
    lines = [f'    <reaction id="{enzyme_id}" name={quoteattr(reaction["name"])} '
             f'type={quoteattr(reaction["type"])}>\n']
    lines += [f'        <substrate id="{i}" name={quoteattr(n)}/>\n' for i, n in reaction["substrates"]]
    lines += [f'        <product id="{i}" name={quoteattr(n)}/>\n' for i, n in reaction["products"]]
    lines.append('    </reaction>\n')
    return "".join(lines)


def relation_xml(entry1: str, entry2: str, edge: dict, compound: bool = False) -> str:
    kind = config.COMPOUND_RELATION_TYPE if compound else config.RELATION_TYPE
    subtypes = [config.EDGE_SUBTYPES[(edge["arrow_head"], edge["line_style"])]]
    if edge["through_dna"]:
        kind = config.DNA_RELATION_TYPE
        subtypes.insert(0, config.DNA_SUBTYPES[edge["arrow_head"]])
    if edge.get("linkage"):
        subtypes.append((config.LINKAGE_SUBTYPE, edge["linkage"]))
    if edge.get("on_entry"):
        subtypes.append((config.ON_ENTRY_SUBTYPE, edge["on_entry"]))
    subtypes.append((config.PROVENANCE_SUBTYPE, edge["confidence"]))
    lines = "".join(f'        <subtype name="{name}" value="{escape(value, ATTRIBUTE_QUOTE)}"/>\n'
                    for name, value in subtypes)
    return (
        f'    <relation entry1="{entry1}" entry2="{entry2}" type="{kind}">\n'
        f'{lines}'
        f'    </relation>\n'
    )


def _line_end(text: str, index: int) -> int:
    newline = text.find("\n", index)
    return len(text) if newline == -1 else newline + 1


def _line_start(text: str, index: int) -> int:
    return text.rfind("\n", 0, index) + 1


def insert_additions(text: str, additions: Additions, run_name: str) -> str:
    """Insert the new entries, relations and reactions into the KGML text.

    The order in KGML is entries, relations, reactions, so each block is added after the
    original elements of the same type.
    """
    if not additions.processes and not additions.relations and not additions.reactions:
        return text
    tag = f"KEGGfill {config.VERSION}, run {run_name}"

    if additions.relations:
        block = (f"    <!-- {tag}: the {len(additions.relations)} relation(s) below were "
                 f"recovered from the map image (see enrichments.csv) -->\n"
                 + "".join(relation_xml(*relation) for relation in additions.relations))
        last = text.rfind("</relation>")
        if last != -1:
            at = _line_end(text, last)
        elif "<reaction" in text:
            at = _line_start(text, text.find("<reaction"))
        else:
            at = _line_start(text, text.rfind("</pathway>"))
        text = text[:at] + block + text[at:]

    if additions.processes:
        ids = [kgml_id for kgml_id, _ in additions.processes]
        enzymes = [kgml_id for kgml_id in ids if kgml_id in additions.enzymes]
        note = (f"; {len(enzymes)} of them ({', '.join(enzymes)}) are EC boxes placed as in the "
                f"ec KGML" if enzymes else "")
        block = (f"    <!-- {tag}: entries {ids[0]} to {ids[-1]} below are text labels "
                 f"recovered from the map image{note} (see enrichments.csv) -->\n"
                 + "".join(enzyme_xml(kgml_id, additions.enzymes[kgml_id])
                           if kgml_id in additions.enzymes else entry_xml(kgml_id, p)
                           for kgml_id, p in additions.processes))
        last = text.rfind("</entry>")
        if last != -1:
            at = _line_end(text, last)
        else:
            first = min(i for i in (text.find("<relation"), text.find("<reaction"),
                                     text.rfind("</pathway>")) if i != -1)
            at = _line_start(text, first)
        text = text[:at] + block + text[at:]

    # has to be last, relations can be placed right before the first <reaction>
    if additions.reactions:
        sources = sorted({r["source"] for r in additions.reactions.values()})
        block = (f"    <!-- {tag}: the {len(additions.reactions)} reaction(s) below belong to arrows "
                 f"between compounds on the map image; enzyme, name and type from "
                 f"{', '.join(sources)} (see enrichments.csv) -->\n"
                 + "".join(reaction_xml(enzyme_id, additions.reactions[enzyme_id])
                           for enzyme_id in sorted(additions.reactions, key=int)))
        at = _line_start(text, text.rfind("</pathway>"))
        text = text[:at] + block + text[at:]
    return text


def check_written(text: str) -> None:
    """Check the order of the elements and all ids."""
    root = ET.fromstring(text.encode("utf-8"))
    order = [child.tag for child in root if child.tag in ("entry", "relation", "reaction")]
    rank = {"entry": 0, "relation": 1, "reaction": 2}
    if order != sorted(order, key=rank.get):
        raise ValueError("KGML element order broken (entry*, relation*, reaction*)")
    ids = [e.get("id") for e in root.findall("entry")]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate entry id")
    known = set(ids)
    for relation in root.findall("relation"):
        if relation.get("entry1") not in known or relation.get("entry2") not in known:
            raise ValueError("relation points to an unknown entry")
    for reaction in root.findall("reaction"):
        if any(i not in known for i in [reaction.get("id")] + _ids(reaction, "substrate")
               + _ids(reaction, "product")):
            raise ValueError("reaction points to an unknown entry")


@dataclass
class KgmlResult:
    """Result of step 4."""

    enriched_dir: Path | None = None
    maps: dict = field(default_factory=dict)   # status by pathway ID


def run_kgml_writer(run_dir: Path, min_confidence: str = config.MIN_CONFIDENCE) -> KgmlResult:
    """Run step 4 for all maps with an answer."""
    print("\n" + LINE)
    print("STEP 4 - ENRICHED KGML")
    print(LINE)

    responses_dir = run_dir / config.RESPONSES_DIRNAME
    answer_files = sorted(responses_dir.glob("*.json")) if responses_dir.exists() else []
    result = KgmlResult()
    if not answer_files:
        print(f"No answers in {display_path(responses_dir)}/ yet.")
        return result

    all_rows, summary, n_references = [], {}, 0
    for answer_file in answer_files:
        pathway_id = answer_file.stem
        original_path = run_dir / config.ORIGINAL_KGML_DIRNAME / f"{pathway_id}.kgml"
        if not original_path.exists():
            result.maps[pathway_id] = "no_original_kgml"
            print(f"  {pathway_id:<10} skipped  no original KGML in this run")
            continue
        try:
            answer = json.loads(answer_file.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            result.maps[pathway_id] = "invalid_answer"
            print(f"  {pathway_id:<10} skipped  answer is not valid JSON ({exc})")
            continue
        problems = check_structure(answer)
        if problems:
            result.maps[pathway_id] = "invalid_answer"
            print(f"  {pathway_id:<10} skipped  answer does not match the format: {problems[0]}")
            continue

        original = original_path.read_text(encoding="utf-8")
        entries, pairs = read_original(original)
        additions = plan_additions(pathway_id, answer, entries, pairs, min_confidence,
                                   read_reactions(original), groups=read_groups(original))
        references = [read_reference(path) for reference_id in reference_ids(pathway_id)
                      if (path := original_path.with_name(f"{reference_id}.kgml")).exists()]
        n_references += bool(references)
        kegg_reactions = {r.get("id") for r in ET.fromstring(original.encode("utf-8")).findall("reaction")}
        attach_enzymes(additions, entries, kegg_reactions, references)
        enriched = insert_additions(original, additions, run_dir.name)
        check_written(enriched)

        if result.enriched_dir is None:
            result.enriched_dir = build_subdir(run_dir, config.ENRICHED_KGML_DIRNAME)
        (result.enriched_dir / f"{pathway_id}.kgml").write_text(enriched, encoding="utf-8")
        all_rows += additions.rows

        n_skipped = sum(r["status"] != "added" for r in additions.rows)
        status = ("enriched" if additions.processes or additions.relations or additions.reactions
                  else "unchanged")
        result.maps[pathway_id] = status
        summary[pathway_id] = {
            "status": status,
            "labels_added": len(additions.processes) - len(additions.enzymes),
            "enzyme_entries_added": len(additions.enzymes),
            "relations_added": len(additions.relations),
            "reactions_added": len(additions.reactions),
            "items_not_added": n_skipped,
        }
        print(f"  {pathway_id:<10} {status:<9} +{len(additions.processes)} labels"
              + (f" ({len(additions.enzymes)} as EC boxes)" if additions.enzymes else "")
              + f", +{len(additions.relations)} relations"
              + (f", +{len(additions.reactions)} reactions" if additions.reactions else ""))

    enrichments_path = run_dir / config.ENRICHMENTS_FILENAME
    if all_rows:
        write_table(enrichments_path, ENRICHMENT_COLUMNS, all_rows)

    statuses = {}
    for row in all_rows:
        statuses[row["status"]] = statuses.get(row["status"], 0) + 1
    update_run_info(run_dir, "kgml_writer", {
        "min_confidence": min_confidence,
        "keep_labels_without_edge": config.KEEP_LABELS_WITHOUT_EDGE,
        "relation_type": config.RELATION_TYPE,
        "process_entry": f'type="other" name="{config.PROCESS_ENTRY_PREFIX}<kind>"',
        "enzymes_from": f"{'/'.join(config.REFERENCE_KGML_PREFIXES)} KGML in "
                        f"{config.ORIGINAL_KGML_DIRNAME}/ ({n_references} maps have them)",
        "enriched_kgml": display_path(result.enriched_dir) if result.enriched_dir else None,
        "enrichments_file": display_path(enrichments_path) if all_rows else None,
        "item_status_counts": statuses,
        "maps": {pid: summary.get(pid, {"status": status}) for pid, status in result.maps.items()},
    })

    written = sum(status in ("enriched", "unchanged") for status in result.maps.values())
    print(f"\nEnriched KGML:  {written} map(s) written"
          + (f" to {display_path(result.enriched_dir)}/" if result.enriched_dir else ""))
    n_reactions = sum(s.get("reactions_added", 0) for s in summary.values())
    print(f"Reactions:      {n_reactions} added on the {n_references} map(s) with ec/rn KGML")
    if all_rows:
        print(f"Enrichments:    {display_path(enrichments_path)} "
              f"({statuses.get('added', 0)} added, {len(all_rows) - statuses.get('added', 0)} not)")
    return result

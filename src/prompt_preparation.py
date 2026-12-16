"""Step 2: build one request per map from the image, the KGML and the prompt.

For the Claude API the requests are saved in batch_requests.jsonl and, as readable
text, in prompts/. For another LLM the prompts are saved in manual_prompts/.
"""

from __future__ import annotations

import base64
import hashlib
import json
import re
import struct
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import config
from api_call import MODE_API, MODE_MANUAL, choose_mode
from menus import LINE
from results import build_subdir, display_path, update_run_info

SYSTEM_HEADING = "## SYSTEM PROMPT"
USER_HEADING = "## USER PROMPT"
PLACEHOLDER = re.compile(r"\{\{(\w+)\}\}")
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


class ImageTooLarge(ValueError):
    """Map image is larger than the model allows."""


@dataclass
class PromptTemplate:
    system: str
    user: str
    path: Path
    sha256: str


def load_prompt_template(path: Path = config.PROMPT_PATH) -> PromptTemplate:
    """Split prompt.md into system and user prompt.

    Text above the first heading is not sent. The system prompt is the same for all
    maps, so it cannot have placeholders.
    """
    text = path.read_text(encoding="utf-8")
    # only headings on a line of their own
    parts = re.split(
        rf"^(?:{re.escape(SYSTEM_HEADING)}|{re.escape(USER_HEADING)})[ \t]*$", text,
        flags=re.MULTILINE,
    )
    headings = re.findall(
        rf"^({re.escape(SYSTEM_HEADING)}|{re.escape(USER_HEADING)})[ \t]*$", text,
        flags=re.MULTILINE,
    )
    if headings != [SYSTEM_HEADING, USER_HEADING]:
        raise ValueError(
            f"{display_path(path)} needs one '{SYSTEM_HEADING}' heading followed by one "
            f"'{USER_HEADING}' heading, each on a line of its own."
        )
    system, user = parts[1].strip(), parts[2].strip()
    if PLACEHOLDER.search(system):
        raise ValueError("The system prompt must not contain placeholders.")
    return PromptTemplate(system, user, path, hashlib.sha256(text.encode()).hexdigest())


def render(template: str, values: dict) -> str:
    """Fill in the {{placeholders}}."""
    missing = sorted(set(PLACEHOLDER.findall(template)) - set(values))
    if missing:
        raise KeyError(f"No value for placeholder(s): {', '.join(missing)}")
    return PLACEHOLDER.sub(lambda match: str(values[match.group(1)]), template)


def load_response_schema(path: Path = config.RESPONSE_SCHEMA_PATH) -> tuple:
    """JSON schema of the answer and its sha256."""
    raw = path.read_bytes()
    schema = json.loads(raw)
    if schema.get("type") != "object":
        raise ValueError(f"{display_path(path)}: the top level must be an object schema.")
    return schema, hashlib.sha256(raw).hexdigest()


@dataclass
class PreparedImage:
    width: int
    height: int
    n_bytes: int
    base64_data: str


def png_size(data: bytes) -> tuple:
    """Width and height from the PNG header."""
    if not data.startswith(PNG_SIGNATURE) or data[12:16] != b"IHDR":
        raise ValueError("not a PNG file")
    return struct.unpack(">II", data[16:24])


def prepare_image(path: Path) -> PreparedImage:
    """Check the size of the image and encode it as base64."""
    data = path.read_bytes()
    width, height = png_size(data)
    problems = []
    if max(width, height) > config.IMAGE_MAX_LONG_EDGE_PX:
        problems.append(f"long edge {max(width, height)} px > {config.IMAGE_MAX_LONG_EDGE_PX}")
    if width * height > config.IMAGE_MAX_PIXELS:
        problems.append(f"{width * height / 1e6:.2f} MP > {config.IMAGE_MAX_PIXELS / 1e6:.2f}")
    if len(data) > config.IMAGE_MAX_BYTES:
        problems.append(f"{len(data) / 1e6:.1f} MB > {config.IMAGE_MAX_BYTES / 1e6:.1f}")
    if problems:
        raise ImageTooLarge(f"image {width} x {height} px: " + "; ".join(problems))
    return PreparedImage(
        width, height, len(data), base64.standard_b64encode(data).decode("ascii")
    )


def kgml_tables(kgml_path: Path) -> tuple:
    """Entries and relations of a KGML file as two tab-separated tables.

    x and y are the centre of a box in pixels of the map image. Genes on the bonds of
    glycan drawings are lines without a box, their end points are in the column line.
    The map title is left out.
    """
    root = ET.parse(kgml_path).getroot()
    short_names: dict = {}
    entry_rows = ["id\ttype\tname\tx\ty\twidth\theight\tline\tkegg_ids"]
    for entry in root.findall("entry"):
        graphics = entry.find("graphics")
        name = (graphics.get("name") if graphics is not None else "") or ""
        if name.startswith("TITLE:"):
            continue
        if entry.get("type") == "group":
            components = " ".join(c.get("id", "") for c in entry.findall("component"))
            kegg_ids = f"complex of entries {components}"
        else:
            kegg_ids = entry.get("name", "")
        box = [
            (graphics.get(attribute) if graphics is not None else None) or "-"
            for attribute in ("x", "y", "width", "height")
        ]
        line = "-"
        if graphics is not None and graphics.get("type") == "line" and graphics.get("coords"):
            points = graphics.get("coords").split(",")
            line = " ".join(f"{x},{y}" for x, y in zip(points[0::2], points[1::2]))
        entry_rows.append("\t".join(
            [entry.get("id", ""), entry.get("type", ""), name or "-", *box, line, kegg_ids]
        ))
        short_names[entry.get("id")] = name.split(",")[0].strip() or entry.get("type", "")

    relation_rows = ["entry1\tentry2\ttype\tsubtypes"]
    for relation in root.findall("relation"):
        first, second = relation.get("entry1"), relation.get("entry2")
        names = []
        for subtype in relation.findall("subtype"):
            name = subtype.get("name", "")
            if name == "compound" and subtype.get("value"):
                compound = subtype.get("value")
                name = f"compound {compound} ({short_names.get(compound, '?')})"
            names.append(name)
        subtypes = ", ".join(names) or "-"
        relation_rows.append(
            f"{first} ({short_names.get(first, '?')})\t{second} ({short_names.get(second, '?')})"
            f"\t{relation.get('type', '')}\t{subtypes}"
        )
    if len(relation_rows) == 1:
        relation_rows.append("(none)")
    return "\n".join(entry_rows), "\n".join(relation_rows)


def build_request(pathway, template: PromptTemplate, schema: dict, image: PreparedImage) -> tuple:
    """Batch request and user prompt of one map."""
    entries, relations = kgml_tables(pathway.kgml_path)
    user_text = render(template.user, {
        "pathway_id": pathway.pathway_id,
        "pathway_name": pathway.name,
        "image_width": image.width,
        "image_height": image.height,
        "kgml_entries": entries,
        "kgml_relations": relations,
    })
    request = {
        "custom_id": pathway.pathway_id,
        "params": {
            "model": config.MODEL,
            "max_tokens": config.MAX_TOKENS,
            # same for every map, so it can be cached
            "system": [
                {"type": "text", "text": template.system, "cache_control": {"type": "ephemeral"}}
            ],
            "messages": [{
                "role": "user",
                "content": [
                    {
                        "type": "image",
                        "source": {
                            "type": "base64", "media_type": "image/png", "data": image.base64_data,
                        },
                    },
                    {"type": "text", "text": user_text},
                ],
            }],
            "output_config": {
                "effort": config.EFFORT,
                "format": {"type": "json_schema", "schema": schema},
            },
        },
    }
    return request, user_text


def write_readable_prompt(path: Path, pathway, template: PromptTemplate, user_text: str,
                          image: PreparedImage) -> None:
    """Save the prompt of one map as Markdown, without the image."""
    path.write_text(
        f"# {pathway.pathway_id}: {pathway.name}\n\n"
        f"Model `{config.MODEL}`, effort `{config.EFFORT}`, max_tokens {config.MAX_TOKENS}.\n"
        f"Image: `{display_path(pathway.image_path)}` ({image.width} x {image.height} px, "
        f"{image.n_bytes // 1024} KB), sent before the user prompt.\n"
        f"Answer format: `{display_path(config.RESPONSE_SCHEMA_PATH)}`.\n\n"
        f"## System prompt\n\n{template.system}\n\n"
        f"## User prompt\n\n[image: {pathway.pathway_id}.png]\n\n{user_text}\n",
        encoding="utf-8",
    )


@dataclass
class PreparedRequest:
    """Request of one map."""

    pathway: object
    image: PreparedImage
    user_text: str
    request: dict


@dataclass
class PreparedBatch:
    """Result of step 2."""

    mode: str                        # MODE_API, MODE_MANUAL or "none"
    prompts_dir: Path | None         # prompts/ or manual_prompts/
    requests_path: Path | None = None  # only for the API
    pathway_ids: list = field(default_factory=list)
    skipped: list = field(default_factory=list)  # (pathway_id, reason)


def write_api_files(run_dir: Path, prepared: list, template: PromptTemplate) -> tuple:
    """Write batch_requests.jsonl and prompts/<pathway>.md."""
    requests_path = run_dir / config.BATCH_REQUESTS_FILENAME
    prompts_dir = build_subdir(run_dir, config.PROMPTS_DIRNAME)
    with requests_path.open("w", encoding="utf-8") as handle:
        for item in prepared:
            handle.write(json.dumps(item.request, ensure_ascii=False) + "\n")
            write_readable_prompt(
                prompts_dir / f"{item.pathway.pathway_id}.md",
                item.pathway, template, item.user_text, item.image,
            )
    return requests_path, prompts_dir


MANUAL_ANSWER_FORMAT = """\
## Answer format

Answer with one JSON object and nothing else: no text before or after it, no
code fence. The object must follow this JSON schema:

{schema}
"""

# chat apps may have web search or code execution, the API request has no tools
MANUAL_NO_TOOLS = (
    "Do not use any tools for this task (no code execution, no web search, no file "
    "creation). Read the attached image directly and give the answer in your reply."
)

MANUAL_README = """\
# Prompts for another LLM

These are the prompts KEGGfill would send to the Claude API (model `{model}`,
effort `{effort}`), prepared for use in a chat. Compared with the API request,
each message also contains the answer format (`{schema_file}`) as text and asks
the model not to use tools.

Files:

- `system_prompt.txt`: system prompt, the same for every map
- `<pathway>.png`: map image; do not crop or resize it, the coordinates in the
  prompt refer to this image
- `<pathway>_message.txt`: message for one map
- `<pathway>_prompt.txt`: system prompt and message in one file

If your tool has a field for a system prompt (in the Claude app: the
instructions of a project), put `system_prompt.txt` there and send
`<pathway>.png` with `<pathway>_message.txt`, one new chat per map. Otherwise
send `<pathway>.png` with `<pathway>_prompt.txt`.

The model answers with one JSON object in the format of `{schema_file}`.
Save each answer as `responses/<pathway>.json` in the run folder (next to
`manual_prompts/`), with nothing before or after the JSON object and no code
fence. Then run

    python scripts/get_results_after_manual_prompt.py {run_dir}

to write the enriched KGML. The script asks which model gave the answers and
can be run again after more answers are saved.

In the Claude app, turn off web search, code execution, memory and styles if
you can, and choose the thinking or effort setting closest to "{effort}". The
app still uses its own system prompt and may scale images, so its answers are
not the same as API answers.

Maps ({n}):

{maps}
"""


def write_manual_prompts(run_dir: Path, requests: list) -> Path:
    """Write images, prompts and a README to manual_prompts/.

    Text and image are the same as in the API requests, the answer format is added as text.
    """
    folder = build_subdir(run_dir, config.MANUAL_PROMPTS_DIRNAME)
    pathway_ids, systems = [], set()
    for request in requests:
        pathway_id, params = request["custom_id"], request["params"]
        system = "\n\n".join(block["text"] for block in params["system"])
        content = params["messages"][0]["content"]
        image = next(block for block in content if block["type"] == "image")
        user = "\n\n".join(block["text"] for block in content if block["type"] == "text")
        schema = json.dumps(params["output_config"]["format"]["schema"], indent=2)
        message = (
            f"{user}\n\n{MANUAL_ANSWER_FORMAT.format(schema=schema)}\n{MANUAL_NO_TOOLS}\n"
        )

        (folder / f"{pathway_id}.png").write_bytes(
            base64.standard_b64decode(image["source"]["data"])
        )
        (folder / f"{pathway_id}_message.txt").write_text(message, encoding="utf-8")
        (folder / f"{pathway_id}_prompt.txt").write_text(
            f"<instructions>\n{system}\n</instructions>\n\n{message}", encoding="utf-8"
        )
        systems.add(system)
        pathway_ids.append(pathway_id)

    if len(systems) > 1:
        raise ValueError("The requests use different system prompts.")
    if systems:
        (folder / "system_prompt.txt").write_text(systems.pop() + "\n", encoding="utf-8")
    (folder / "README.md").write_text(
        MANUAL_README.format(
            model=config.MODEL,
            effort=config.EFFORT,
            schema_file=display_path(config.RESPONSE_SCHEMA_PATH),
            run_dir=display_path(run_dir),
            n=len(pathway_ids),
            maps="\n".join(
                f"- {pid}: `{pid}.png`, `{pid}_message.txt` / `{pid}_prompt.txt`"
                for pid in pathway_ids
            ),
        ),
        encoding="utf-8",
    )
    return folder


def run_prompt_preparation(
    data,
    prompt_path: Path = config.PROMPT_PATH,
    schema_path: Path = config.RESPONSE_SCHEMA_PATH,
    mode: str | None = None,
) -> PreparedBatch:
    """Run step 2. If mode is given, the user is not asked (used in the test)."""
    print("\n" + LINE)
    print("STEP 2 - PROMPT PREPARATION")
    print(LINE)

    template = load_prompt_template(prompt_path)
    schema, schema_sha256 = load_response_schema(schema_path)
    print(
        f"Prompt: {display_path(prompt_path)}, answer format: {display_path(schema_path)}\n"
        f"Model: {config.MODEL}, effort {config.EFFORT}, max_tokens {config.MAX_TOKENS}"
    )

    prepared, skipped = [], []
    pathways = data.usable
    for number, pathway in enumerate(pathways, start=1):
        try:
            image = prepare_image(pathway.image_path)
        except ValueError as exc:  # too large or not a PNG
            skipped.append((pathway.pathway_id, str(exc)))
            print(f"  [{number:>3}/{len(pathways)}] {pathway.pathway_id:<10} skipped  {exc}")
            continue
        request, user_text = build_request(pathway, template, schema, image)
        prepared.append(PreparedRequest(pathway, image, user_text, request))
        print(
            f"  [{number:>3}/{len(pathways)}] {pathway.pathway_id:<10} ready    "
            f"{image.width} x {image.height} px, prompt {len(user_text):,} characters"
        )

    pathway_ids = [item.pathway.pathway_id for item in prepared]
    if not prepared:
        print("\nNo map could be prepared; nothing to answer.")
        return PreparedBatch("none", None, skipped=skipped)

    mode = mode or choose_mode(len(prepared))
    section = {
        "mode": mode,
        "model": config.MODEL,
        "effort": config.EFFORT,
        "max_tokens": config.MAX_TOKENS,
        "prompt_file": display_path(prompt_path),
        "prompt_sha256": template.sha256,
        "schema_file": display_path(schema_path),
        "schema_sha256": schema_sha256,
        "n_requests": len(prepared),
        "skipped": [{"pathway_id": pid, "reason": reason} for pid, reason in skipped],
    }

    if mode == MODE_API:
        requests_path, prompts_dir = write_api_files(data.run_dir, prepared, template)
        size_mb = requests_path.stat().st_size / 1e6
        section.update(
            batch_file=display_path(requests_path), batch_file_mb=round(size_mb, 2),
            prompts=display_path(prompts_dir),
        )
        update_run_info(data.run_dir, "prompt_preparation", section)
        print(f"\nPrompt preparation: {len(prepared)} request(s), {len(skipped)} skipped.")
        print(f"Batch file: {display_path(requests_path)} ({size_mb:.1f} MB)")
        print(f"Prompts:    {display_path(prompts_dir)}/")
        return PreparedBatch(mode, prompts_dir, requests_path, pathway_ids, skipped)

    folder = write_manual_prompts(data.run_dir, [item.request for item in prepared])
    section.update(manual_prompts=display_path(folder))
    update_run_info(data.run_dir, "prompt_preparation", section)
    print(f"\nSaved {len(prepared)} prompt(s) with images in {display_path(folder)}/")
    print(f"Instructions: {display_path(folder / 'README.md')}")
    return PreparedBatch(MODE_MANUAL, folder, None, pathway_ids, skipped)

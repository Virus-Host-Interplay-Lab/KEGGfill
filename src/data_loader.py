"""Step 1: select the pathways and download their KGML and map images from KEGG.

For metabolic maps the ec and rn KGML are downloaded as well, step 4 needs them
to find the enzymes.
"""

from __future__ import annotations

import csv
import json
import re
import shutil
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import config
from menus import LINE, ask_number, print_menu
from results import build_run_dir, build_subdir, display_path

MODE_ALL = "all"
MODE_SELECTION = "selection"
PATHWAY_ID_PATTERN = re.compile(r"^[a-z]{2,4}\d{5}$")  # e.g. hsa04115, ko04010, map04115


@dataclass
class Pathway:
    """One KEGG pathway map."""

    pathway_id: str
    name: str = ""
    kgml_path: Path | None = None   # copy in original_kgml/
    image_path: Path | None = None  # in data/kegg/, not copied
    reference_paths: list = field(default_factory=list)  # ec and rn KGML, if any
    n_entries: int | None = None
    n_relations: int | None = None
    status: str = "pending"  # ok | invalid_id | not_found | download_failed | invalid_kgml
    message: str = ""

    @property
    def ok(self) -> bool:
        return self.status == "ok"


@dataclass
class LoadedData:
    """Result of step 1."""

    mode: str                    # "all" or "selection"
    data_name: str               # folder in data/ or "all_files"
    source_csv: Path | None      # None if all pathways are used
    timestamp: str
    run_dir: Path                # results/<data name>/<timestamp>/
    original_kgml_dir: Path
    kegg_last_update: str
    pathways: list = field(default_factory=list)

    @property
    def usable(self) -> list:
        """Pathways with KGML and image."""
        return [p for p in self.pathways if p.ok]


def select_mode(organism: str = config.ORGANISM) -> str:
    """Ask for all pathways or a selection."""
    print_menu(
        "Which KEGG pathways should KEGGfill enrich?",
        [
            f"All KEGG pathways of the organism '{organism}'",
            "Only a selection (CSV file with pathway IDs in data/)",
        ],
    )
    choice = ask_number("Enter choice", 2)
    mode = MODE_ALL if choice == 1 else MODE_SELECTION
    print(f"\nSelected: {'all pathways' if mode == MODE_ALL else 'a selection'}")
    return mode


def discover_experiments(data_dir: Path, exclude: tuple = ()) -> dict:
    """CSV files below data_dir, grouped by folder. Folders in exclude are skipped."""
    excluded = [Path(p).resolve() for p in exclude]
    experiments: dict = {}
    for csv_path in sorted(data_dir.rglob("*.csv")):
        if any(ex in csv_path.resolve().parents for ex in excluded):
            continue
        relative = csv_path.parent.relative_to(data_dir)
        key = relative.as_posix() if relative != Path(".") else data_dir.name
        experiments.setdefault(key, []).append(csv_path)
    return experiments


def select_experiment(data_dir: Path = config.DATA_DIR, exclude: tuple = ()) -> tuple:
    """Ask for a folder in data/ and, if it has several CSV files, for one of them.

    Returns the folder name, which is also used for the results, and the CSV path.
    """
    experiments = discover_experiments(data_dir, exclude)
    if not experiments:
        raise FileNotFoundError(
            f"No CSV file with pathway IDs found below {display_path(data_dir)}/.\n"
            f"Put one into a folder such as data/<experiment_name>/pathways.csv "
            f"with a column '{config.PATHWAY_ID_COLUMN}'."
        )

    names = sorted(experiments)
    print_menu(
        "Available experiment folders (containing CSV files):",
        [
            f"{name.replace('/', ' / ')} "
            f"({len(experiments[name])} CSV file{'s' if len(experiments[name]) > 1 else ''})"
            for name in names
        ],
    )
    name = names[ask_number("Enter experiment number", len(names)) - 1]

    csv_files = experiments[name]
    if len(csv_files) == 1:
        csv_path = csv_files[0]
    else:
        print_menu(f"CSV files in '{name}':", [p.name for p in csv_files])
        csv_path = csv_files[ask_number("Enter file number", len(csv_files)) - 1]

    print(f"\nSelected: {display_path(csv_path)}")
    return name, csv_path


def normalise_pathway_id(raw: str) -> str:
    """'path:hsa04115' and 'HSA04115' both give 'hsa04115'."""
    value = raw.strip()
    if value.lower().startswith("path:"):
        value = value[len("path:"):]
    return value.lower()


def read_pathway_ids(csv_path: Path, column: str = config.PATHWAY_ID_COLUMN) -> list:
    """Read the pathway IDs from a CSV, without empty rows and duplicates.

    Invalid IDs are kept and marked as invalid_id.
    """
    with csv_path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or column not in reader.fieldnames:
            raise ValueError(
                f"{display_path(csv_path)} needs a column '{column}'. "
                f"Found columns: {reader.fieldnames}"
            )
        pathways, seen = [], set()
        for row in reader:
            raw = (row.get(column) or "").strip()
            if not raw:
                continue
            pathway_id = normalise_pathway_id(raw)
            if pathway_id in seen:
                continue
            seen.add(pathway_id)
            pathway = Pathway(pathway_id=pathway_id)
            if not PATHWAY_ID_PATTERN.match(pathway_id):
                pathway.status = "invalid_id"
                pathway.message = f"'{raw}' is not a KEGG pathway ID such as hsa04115"
            pathways.append(pathway)
    return pathways


_last_request = 0.0


def kegg_get(path: str) -> bytes:
    """Request to the KEGG REST API, slowed down to stay within its limit."""
    global _last_request
    wait = config.KEGG_REQUEST_INTERVAL_S - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    request = urllib.request.Request(
        f"{config.KEGG_REST_URL}/{path}", headers={"User-Agent": config.KEGG_USER_AGENT}
    )
    try:
        with urllib.request.urlopen(request, timeout=config.KEGG_TIMEOUT_S) as response:
            return response.read()
    finally:
        _last_request = time.monotonic()


def fetch_all_pathways(organism: str = config.ORGANISM) -> list:
    """All pathway maps of the organism."""
    text = kegg_get(f"list/pathway/{organism}").decode("utf-8")
    pathways = []
    for line in text.splitlines():
        if not line.strip():
            continue
        pathway_id, _, name = line.partition("\t")
        if " - " in name:  # "p53 signaling pathway - Homo sapiens (human)"
            name = name.rsplit(" - ", 1)[0]
        pathways.append(Pathway(pathway_id=normalise_pathway_id(pathway_id), name=name.strip()))
    return pathways


def fetch_kegg_last_update() -> str:
    """Date of the last KEGG PATHWAY update."""
    try:
        text = kegg_get("info/pathway").decode("utf-8")
    except (urllib.error.URLError, OSError) as exc:
        return f"unknown ({exc})"
    for line in text.splitlines():
        if "Last update" in line:
            return line.split("Last update", 1)[1].strip()
    return "unknown"


def summarise_kgml(kgml_path: Path) -> tuple:
    """Title, number of entries and number of relations."""
    root = ET.parse(kgml_path).getroot()
    return root.get("title", ""), len(root.findall("entry")), len(root.findall("relation"))


def fetch_files(pathway: Pathway, cache_dir: Path = config.KEGG_CACHE_DIR) -> int:
    """Download KGML and image if they are not in the cache yet.

    Sets pathway.status and returns the number of downloaded files.
    """
    targets = [
        (cache_dir / f"{pathway.pathway_id}.kgml", "kgml", b"<?xml"),
        (cache_dir / f"{pathway.pathway_id}.png", "image", b"\x89PNG"),
    ]
    downloaded = 0
    for target, option, magic in targets:
        if target.exists() and target.stat().st_size > 0:
            continue
        try:
            content = kegg_get(f"get/{pathway.pathway_id}/{option}")
        except urllib.error.HTTPError as exc:
            pathway.status = "not_found" if exc.code == 404 else "download_failed"
            pathway.message = f"{option}: HTTP {exc.code}"
            return downloaded
        except (urllib.error.URLError, OSError) as exc:
            pathway.status = "download_failed"
            pathway.message = f"{option}: {exc}"
            return downloaded
        if not content.startswith(magic):
            pathway.status = "download_failed"
            pathway.message = f"{option}: unexpected content from KEGG"
            return downloaded
        partial = target.with_name(target.name + ".part")
        partial.write_bytes(content)
        partial.replace(target)
        downloaded += 1

    pathway.kgml_path, pathway.image_path = targets[0][0], targets[1][0]
    try:
        title, n_entries, n_relations = summarise_kgml(pathway.kgml_path)
    except ET.ParseError as exc:
        pathway.status = "invalid_kgml"
        pathway.message = str(exc)
        return downloaded
    pathway.name = title or pathway.name
    pathway.n_entries, pathway.n_relations = n_entries, n_relations
    pathway.status = "ok"
    return downloaded


def reference_ids(pathway_id: str) -> list:
    """hsa00232 gives ec00232 and rn00232."""
    prefix, number = pathway_id[:-5], pathway_id[-5:]
    return [f"{p}{number}" for p in config.REFERENCE_KGML_PREFIXES if p != prefix]


def fetch_reference_kgml(pathway: Pathway, cache_dir: Path = config.KEGG_CACHE_DIR) -> int:
    """Download the ec and rn KGML of a map.

    Only metabolic maps have them. If KEGG answers 404, an empty file is cached so that
    they are not requested again. After other errors the map is used without them.
    """
    downloaded = 0
    pathway.reference_paths = []
    for reference_id in reference_ids(pathway.pathway_id):
        target = cache_dir / f"{reference_id}.kgml"
        if not target.exists():
            try:
                content = kegg_get(f"get/{reference_id}/kgml")
            except urllib.error.HTTPError as exc:
                if exc.code != 404:
                    pathway.message = f"{reference_id}: HTTP {exc.code}"
                    continue
                content = b""
            except (urllib.error.URLError, OSError) as exc:
                pathway.message = f"{reference_id}: {exc}"
                continue
            if content and not content.startswith(b"<?xml"):
                pathway.message = f"{reference_id}: unexpected content from KEGG"
                continue
            partial = target.with_name(target.name + ".part")
            partial.write_bytes(content)
            partial.replace(target)
            downloaded += 1
        if target.stat().st_size > 0:
            pathway.reference_paths.append(target)
    return downloaded


def copy_original_kgml(pathways: list, original_kgml_dir: Path) -> int:
    """Copy the KGML files of all usable pathways to original_kgml/.

    pathway.kgml_path is set to the copy. Returns the number of maps.
    """
    copied = 0
    for pathway in pathways:
        if not pathway.ok:
            continue
        copy = original_kgml_dir / pathway.kgml_path.name
        shutil.copy2(pathway.kgml_path, copy)
        pathway.kgml_path = copy
        for reference in pathway.reference_paths:
            shutil.copy2(reference, original_kgml_dir / reference.name)
        copied += 1
    return copied


MANIFEST_COLUMNS = [
    "pathway_id", "name", "status", "n_entries", "n_relations", "kgml_path", "image_path",
    "message",
]


def write_manifest(data: LoadedData) -> Path:
    """Write pathways.csv, one row per pathway."""
    path = data.run_dir / "pathways.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS)
        writer.writeheader()
        for p in data.pathways:
            writer.writerow({
                "pathway_id": p.pathway_id,
                "name": p.name,
                "status": p.status,
                "n_entries": "" if p.n_entries is None else p.n_entries,
                "n_relations": "" if p.n_relations is None else p.n_relations,
                "kgml_path": display_path(p.kgml_path) if p.kgml_path else "",
                "image_path": display_path(p.image_path) if p.image_path else "",
                "message": p.message,
            })
    return path


def write_run_info(data: LoadedData) -> Path:
    """Write run_info.json, the later steps add their sections to it."""
    path = data.run_dir / "run_info.json"
    info = {
        "timestamp": data.timestamp,
        "mode": data.mode,
        "data_name": data.data_name,
        "source_csv": display_path(data.source_csv) if data.source_csv else None,
        "organism": config.ORGANISM if data.mode == MODE_ALL else None,
        "run_dir": display_path(data.run_dir),
        "kegg_pathway_last_update": data.kegg_last_update,
        "n_pathways": len(data.pathways),
        "n_ok": len(data.usable),
        "status_counts": _count_status(data.pathways),
    }
    path.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return path


def _count_status(pathways: list) -> dict:
    counts: dict = {}
    for p in pathways:
        counts[p.status] = counts.get(p.status, 0) + 1
    return counts


def run_data_loader(
    timestamp: str,
    data_dir: Path = config.DATA_DIR,
    cache_dir: Path = config.KEGG_CACHE_DIR,
    results_root: Path = config.RESULTS_DIR,
    organism: str = config.ORGANISM,
) -> LoadedData:
    """Run step 1."""
    print("\n" + LINE)
    print("STEP 1 - DATA LOADER")
    print(LINE)

    mode = select_mode(organism)
    if mode == MODE_ALL:
        data_name, source_csv = config.ALL_FILES_NAME, None
        print(f"\nFetching the list of all KEGG pathways of '{organism}' ...")
        pathways = fetch_all_pathways(organism)
        print(f"{len(pathways)} pathways found.")
    else:
        data_name, source_csv = select_experiment(data_dir, exclude=(cache_dir,))
        pathways = read_pathway_ids(source_csv)
    if not pathways:
        raise ValueError("The selection contains no pathway IDs.")

    kegg_last_update = fetch_kegg_last_update()
    cache_dir.mkdir(parents=True, exist_ok=True)
    to_fetch = [p for p in pathways if p.status == "pending"]
    print(
        f"\nLoading {len(to_fetch)} pathway(s) (KGML + image, and the ec and rn KGML of "
        f"metabolic maps) into {display_path(cache_dir)}/ "
        f"(KEGG PATHWAY last update: {kegg_last_update}). Files already there are reused."
    )
    for number, pathway in enumerate(to_fetch, start=1):
        downloaded = fetch_files(pathway, cache_dir)
        if pathway.ok:
            downloaded += fetch_reference_kgml(pathway, cache_dir)
        source = "downloaded" if downloaded else "cached"
        detail = pathway.name if pathway.ok else pathway.message
        print(
            f"  [{number:>3}/{len(to_fetch)}] {pathway.pathway_id:<10} "
            f"{pathway.status:<15} {source:<10} {detail}"
        )

    run_dir = build_run_dir(data_name, timestamp, results_root)
    data = LoadedData(
        mode=mode,
        data_name=data_name,
        source_csv=source_csv,
        timestamp=timestamp,
        run_dir=run_dir,
        original_kgml_dir=build_subdir(run_dir, config.ORIGINAL_KGML_DIRNAME),
        kegg_last_update=kegg_last_update,
        pathways=pathways,
    )
    n_copied = copy_original_kgml(pathways, data.original_kgml_dir)
    manifest = write_manifest(data)
    write_run_info(data)

    problems = [p for p in pathways if not p.ok]
    print(f"\nData loader: {len(data.usable)} of {len(pathways)} pathway(s) ready.")
    for p in problems:
        print(f"  ! {p.pathway_id}: {p.status} - {p.message}")
    n_reference = sum(len(p.reference_paths) for p in data.usable)
    print(f"Original KGML:  {display_path(data.original_kgml_dir)}/ ({n_copied} maps, "
          f"{n_reference} ec/rn KGML)")
    print(f"Manifest:       {display_path(manifest)}")
    return data

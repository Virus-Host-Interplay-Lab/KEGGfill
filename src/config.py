"""Settings of the KEGGfill pipeline."""

from __future__ import annotations

from pathlib import Path

VERSION = "0.1.0.dev0"                      # written into the comments in the enriched KGML

# Folders
REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
KEGG_CACHE_DIR = DATA_DIR / "kegg"          # downloaded KGML files and map images
RESULTS_DIR = REPO_ROOT / "results"         # results/<data name>/<timestamp>/
ORIGINAL_KGML_DIRNAME = "original_kgml"
ENRICHED_KGML_DIRNAME = "enriched_kgml"
# EC and reaction version of a map, e.g. ec00232 and rn00232. Unlike the organism KGML
# they have a <reaction> for ortholog boxes too.
REFERENCE_KGML_PREFIXES = ("ec", "rn")

# Run names
TIMESTAMP_FORMAT = "%Y%m%d%H%M%S"
ALL_FILES_NAME = "all_files"                # data name when all pathways are processed

# Pathway selection
ORGANISM = "hsa"                            # for a run on all pathways, only hsa is tested
PATHWAY_ID_COLUMN = "pathway_id"            # required column of a selection CSV

# KEGG REST API
KEGG_REST_URL = "https://rest.kegg.jp"
KEGG_REQUEST_INTERVAL_S = 0.4               # KEGG allows 3 requests per second
KEGG_TIMEOUT_S = 60
KEGG_USER_AGENT = "KEGGfill"

# Step 2: prompts
PROMPT_PATH = DATA_DIR / "prompt.md"
RESPONSE_SCHEMA_PATH = DATA_DIR / "response_schema.json"
PROMPTS_DIRNAME = "prompts"
BATCH_REQUESTS_FILENAME = "batch_requests.jsonl"
MANUAL_PROMPTS_DIRNAME = "manual_prompts"

MODEL = "claude-opus-5-5"
EFFORT = "xhigh"                            # low, medium, high, xhigh or max; default "medium"
MAX_TOKENS = 128000                         # includes thinking tokens

# Image limits of the model, larger maps are skipped
IMAGE_MAX_LONG_EDGE_PX = 2576
IMAGE_MAX_PIXELS = 3_750_000
IMAGE_MAX_BYTES = 5 * 1024 * 1024

# Step 3: API call
CREDENTIALS_PATH = REPO_ROOT / "credentials.env"
CREDENTIALS_TEMPLATE_PATH = REPO_ROOT / "credentials.example.env"
RESPONSES_DIRNAME = "responses"
BATCH_RESULTS_FILENAME = "batch_results.jsonl"
BATCH_POLL_INTERVAL_S = 60
BATCH_MAX_BYTES = 256 * 1000 * 1000         # size limit of one Message Batch

# Step 4: enriched KGML
ENRICHMENTS_FILENAME = "enrichments.csv"
MIN_CONFIDENCE = "low"                      # items below this are not added
KEEP_LABELS_WITHOUT_EDGE = True             # False: only labels with an added edge
PROCESS_ENTRY_PREFIX = "keggfill:"          # e.g. keggfill:process
PROCESS_FGCOLOR = "#E8590C"
PROCESS_BGCOLOR = "#FFE8D6"
RELATION_TYPE = "PPrel"
COMPOUND_RELATION_TYPE = "PCrel"            # if one end is a compound
PROVENANCE_SUBTYPE = "keggfill"             # <subtype name="keggfill" value="<confidence>">
ON_ENTRY_SUBTYPE = "keggfill_on_entry"      # glycan bonds: id of the gene drawn on the bond
LINKAGE_SUBTYPE = "keggfill_linkage"        # glycan bonds: number printed at the residue
LABEL_ON_BOX_PX = 8                         # max. offset between an added label and its ec/rn box
ENZYME_FGCOLOR = "#000000"                  # EC boxes from the ec KGML
ENZYME_BGCOLOR = "#FFFFFF"

# KGML subtype (name, value) for each arrow head and line style
EDGE_SUBTYPES = {
    ("arrow", "solid"): ("activation", "-->"),
    ("arrow", "dashed"): ("indirect effect", "..>"),
    ("bar", "solid"): ("inhibition", "--|"),
    ("bar", "dashed"): ("inhibition", "--|"),
    ("none", "solid"): ("binding/association", "---"),
    ("none", "dashed"): ("indirect effect", "..>"),
}
# Edges through a DNA circle (gene expression), this subtype is written before the one above
DNA_RELATION_TYPE = "GErel"
DNA_SUBTYPES = {"arrow": ("expression", "-->"), "none": ("expression", "-->"), "bar": ("repression", "--|")}

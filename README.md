# KEGGfill

KEGG pathway maps show text labels and arrows that are missing in the KGML files.
KEGGfill adds them.

A vision language model receives the image of a map together with the entries and
relations of its KGML file and returns the missing labels and edges. KEGGfill checks
the answer and adds the accepted items to a copy of the KGML file. It has only been
tested with human maps (`hsa`).

## Installation

Python 3.12 is required.

```bash
python3.12 -m venv KEGGfill_env
source KEGGfill_env/bin/activate
pip install -r requirements.txt
```

To use the Claude API, copy `credentials.example.env` to `credentials.env` and add your
API key.

## Usage

```bash
python scripts/run_KEGGfill.py
```

The script asks for the maps (all maps or a selection) and for the model (Claude API or
another LLM). A selection is a CSV file with the column `pathway_id` in a folder in
`data/`, for example `data/example_data/pathways.csv`. Settings are in `src/config.py`,
the prompt is in `data/prompt.md`.

The Claude API can take up to 24 hours. If the script is stopped while it is waiting,
the results can be fetched later with

```bash
python scripts/get_results_from_API.py
```

For another LLM, the script saves the prompts, the images and instructions in
`manual_prompts/`. Once the answers are saved, run

```bash
python scripts/get_results_after_manual_prompt.py
```

## Results

Each run has a folder `results/<data name>/<timestamp>/` with

| File | Content |
|---|---|
| `original_kgml/` | KGML files from KEGG |
| `enriched_kgml/` | KGML files with the additions |
| `enrichments.csv` | all labels and edges of the answers and whether they were added |
| `responses/` | answers of the model |
| `run_info.json` | settings and counts |

Added labels are entries with the name `keggfill:<kind>`, added edges are relations with
the subtype `keggfill`. On metabolic maps, some arrows are added as reactions and some
labels as enzyme entries, based on the EC and reaction versions of the map. They do not
have this mark, but are listed in `enrichments.csv`.

## Validation

| Script in `validation/` | Purpose |
|---|---|
| `validate.py` | compares the text on the map images, read with OCR, with the KGML files; edges are not checked |
| `create_image_comp.py` | draws map image, original and enriched KGML side by side |
| `create_figures_validation.py` | draws Supplementary Figures 7 and 8 from a run with the maps in `data/example_data/`, after `validate.py` |
| `compare_API_with_manual_prompt.py` | compares the answers of the Claude API with those of another LLM |

The scripts ask for the run and write to `validation/output/`.

## Test

```bash
python -m pytest
```

Runs the pipeline for one map with a made-up answer. Internet access is needed.

## License

The code is licensed under Apache-2.0, see `LICENSE`. KEGG files are subject to the
[KEGG license](https://www.kegg.jp/kegg/legal.html) and are not part of this repository.
Results contain KEGG data and must not be redistributed either.

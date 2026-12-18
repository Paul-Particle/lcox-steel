# lcox-steel: Levelized Cost of Green Steel

`lcox-steel` calculates levelized costs for green-steel plants powered by
captive renewables, a grid connection, or both: the levelized cost of steel
(LCOS) of a process route. It couples three data pipelines and an
optimisation model into one Snakemake workflow:

- **`res_cf`** — hourly renewable capacity factors from ERA5 reanalysis (via atlite).
- **`grid`** — hourly electricity market data from ENTSO-E (Europe) and NEM (Australia).
- **`solve`** — a PyPSA investment model that sizes generation, storage, and one
  steelmaking process route to meet a constant demand at least cost. One solve
  is one run, building one route named by the `route` column of its scenario
  table:
  - `h2-dri-eaf` — electrolyser → H2 → DRI shaft → sponge iron (storable) → EAF → steel
  - `ng-dri-eaf` — fossil benchmark: natural-gas DRI (flat gas price, optional CO2 price) → EAF → steel
  - `mix-dri-eaf` — H2 and NG DRI shafts side by side; the optimiser picks the split
  - `moe-eaf` — molten oxide electrolysis → liquid iron → EAF → steel
  - `ewin-eaf` — low-temperature iron electrowinning → iron plates (storable) → EAF → steel

  Every route also has an `-export` twin that makes its iron at the run's
  origin and melts it at its destination. A route without the suffix makes its
  steel at the origin and, if its run has a destination elsewhere, ships the
  steel there. The route ids live in `workflow/scripts/solve/build_network.py`.
- **`viz`** — an LCOS report per run and per scenario, plus Plotly figures.

## Architecture at a glance

Everything is a Snakemake workflow keyed off a scenario table, one row per input
series of a run. The default table is generated from the input workbook,
`data/assumptions/Assumptions_yaml_inputs.xlsx`, by `python -m
common.generate_inputs`; the demo's is kept by hand (see [Inputs](#inputs)).

A **scenario** is one row of the workbook — one origin, one destination, one
route, one power supply, one renewable setup, one date range — together with its
overlay. It is usually one **run**, one solved network. An area on the grid that
trades through market zones (Australia through its NEM regions) is run once per
zone, and the cheapest zone stands for the scenario. Nothing in the workflow reads
meaning out of a scenario or run name, so **adding a run is a table edit, not a
Snakefile edit**.

```
scenario table ──► res_cf ─┬─► resources/timeseries/*.parquet  (hourly CF) ─┐
               └─► grid   ─┘                        (and grid €/MWh)        │
                                                                            ▼
                         solve (PyPSA optimise) ──► results/{scenario}/.runs/{scenario}_{run}/outputs/*.nc
                                                                            │
                                                    viz ◄───────────────────┘
       results/{scenario}/report_{scenario}.csv  (the run that stands for the scenario)
       results/{scenario}/.runs/                  (every run, complete)
```

A run's rows name its input series: the origin's renewables, and its grid series
if it is on the grid, then the destination market's grid series if it exports.
The first area in a run's rows is its origin and the second its destination.
A run is named after its origin, and an export's after its destination too
(`AUS-DEU`, or `NSW1-DEU` for one of Australia's market zones).

## Project structure

```
lcox-steel/
├── workflow/                       # Snakemake workflow (standard layout)
│   ├── Snakefile                   # configfile + includes + rule all
│   ├── rules/
│   │   ├── grid.smk                # one retrieval rule, dispatching on the area's market
│   │   ├── res_cf.smk              # atlite CF pipeline (shapes → cutout → CF series)
│   │   ├── solve.smk               # PyPSA optimisation rule, one job per run
│   │   └── viz.smk                 # compile_report, pick_best_run + plot rules
│   ├── scripts/
│   │   ├── grid/                   # ENTSO-E + NEM download/process
│   │   │   ├── retrieve_grid_data.py # rule entrypoint: dispatches on the area's market
│   │   │   ├── _entsoe.py          # ENTSO-E: raw months → processed window
│   │   │   ├── download_entsoe.py  # ENTSO-E per-month raw-cache primitives
│   │   │   ├── _nem.py             # NEM: raw months → processed window
│   │   │   ├── download_nem.py     # NEMOSIS download primitives
│   │   │   ├── _nemosis_patches.py # AEMO User-Agent / URL-encoding workarounds
│   │   │   └── _helpers_grid.py    # month iteration, UTC-naive coercion, completeness guard
│   │   ├── res_cf/                 # atlite capacity-factor pipeline (numbered by stage)
│   │   │   ├── a_make_area_geometry.py        # onshore area geometry (GeoParquet)
│   │   │   ├── b_make_offshore_geometry.py    # EEZ-clipped offshore geometry
│   │   │   ├── b2_make_zone_offshore_geometry.py # a sub-national area's share of it, by nearest coast
│   │   │   ├── c_retrieve_area_cutout.py      # ERA5 cutout (honours `_backup.nc`; see below)
│   │   │   ├── d1_area_average.py             # area-average hourly CF per tech
│   │   │   ├── d2_bestsite_p95.py             # best-site P95 + anchored RES-mix CF
│   │   │   ├── d3_anchor_colo.py              # anchor co-located CF
│   │   │   ├── spot_check_cutout.py           # standalone cutout inspection (NOT in the DAG)
│   │   │   ├── _helpers_res_cf.py             # shared helpers for the CF scripts
│   │   │   └── README.md                      # author's notes on the CF methodology (WIP)
│   │   ├── solve/                  # PyPSA investment model
│   │   │   ├── build_network.py    # network construction (pure, importable)
│   │   │   ├── solve_network.py    # rule entrypoint: load → build → solve → write
│   │   │   └── _helpers_solve.py   # annuity factor, electrolyser sizing, a run's inputs
│   │   └── viz/                    # reporting + Plotly figures
│   │       ├── compile_report.py   # post-solve cost accounting → one run's report
│   │       ├── pick_best_run.py    # copies the run that stands for a scenario up into it
│   │       ├── outputs/            # result plots: capacity bars, LCOS breakdown
│   │       ├── diagnostics/        # checks: CF heatmap
│   │       ├── _run_display.py     # run labels, shared by the plots
│   │       └── style.py            # FCA Plotly template + colormap
│   └── common/                     # shared, cross-pipeline Python
│       ├── generate_inputs.py      # writes the scenario table, base and overlays from the input workbook
│       ├── _workbook_translation.py # the workbook's keys and vocabulary → the model's
│       ├── _report_schema.py       # the report's fields + the only reader/writer of its layout
│       ├── _provenance.py          # content digests of a solve's inputs (inputs_hash)
│       ├── _constants.py           # physical constants (e.g. H2 LHV)
│       ├── _logging.py             # configure_logging + tqdm progress wrapper
│       └── _paths.py               # repo-relative path roots
├── config/
│   ├── config.yaml                 # pipeline knobs, the inputs to run, area registry
│   ├── .template.yaml              # complete assumptions: the demo's base, and the generator's
│   ├── .template.csv               # the demo's scenario table
│   ├── overlays/{scenario}.yaml    # optional per-scenario overlay (presence = on); generated ones gitignored
│   └── generated/                  # base assumptions + scenario table from the workbook (gitignored)
├── profiles/
│   ├── default/profile.yaml        # what every machine shares (keep-going, quiet, rerun triggers)
│   └── {machine}/                  # one machine's profile.yaml and its overlay.yaml (solver options)
├── data/                           # raw / external / expensive (not produced here)
│   ├── entsoe_cache/               # ENTSO-E monthly raw cache (+ committed bidding-zone CSV)
│   ├── nem_cache/                  # NEMOSIS cache (+ committed AEMO registration list)
│   └── shapes/                     # raw shapefiles: Natural Earth, EEZ (see Setup)
├── resources/                      # derived, Snakemake-tracked outputs (reproducible)
├── cutouts/                        # atlite ERA5 cutouts (gitignored; see caching note)
├── .atlite-cache/                  # atlite scratch dir (gitignored)
├── results/                        # PyPSA networks (.nc), report CSVs, plots
├── environment.yaml                # conda environment (deprecated; uv.lock replaces it)
├── pyproject.toml                  # the installable package under workflow/ and its dependencies (see Setup)
├── uv.lock                         # the dependencies' locked versions
├── __builtins__.pyi                # tells Pyright/Pylance about the `snakemake` object scripts receive
└── CLAUDE.md                       # Snakefile/.smk style rules
```

Run Snakemake from the repo root — it auto-discovers `workflow/Snakefile`.

## Setup

### 1. Environment and package

The dependencies are declared in `pyproject.toml` and locked in `uv.lock`;
[uv](https://docs.astral.sh/uv/) installs them into the checkout's own `.venv`,
together with the checkout itself as an editable package:

```bash
uv sync
git config core.hooksPath .githooks
uv run plotly_get_chrome -y   # once per machine: Chrome for Testing (~325 MB)
```

Run everything through that environment: `uv run snakemake …`,
`uv run pytest`, or activate it once per shell with `source .venv/bin/activate`
(`.venv\Scripts\activate` on Windows).

HiGHS comes from the fork
[Paul-Particle/highs-hipo](https://github.com/Paul-Particle/highs-hipo), whose
release wheels `pyproject.toml` names under `[tool.uv.sources]`: HiGHS as
released plus options for its interior-point solver HiPO, which stock highspy
rejects. The fork publishes wheels for Python 3.12 on macOS (Apple silicon),
Linux (x86_64 and aarch64) and Windows (x86_64), so these are the platforms the
lock covers. To check that the fork is installed:

```bash
uv run python -c "import highspy; print(highspy.Highs().setOptionValue('hipo_correctors', 3))"
```

prints `HighsStatus.kOk` with the fork and `HighsStatus.kError` with stock
highspy.

On Windows, HiPO needs the
[Microsoft Visual C++ Redistributable](https://aka.ms/vs/17/release/vc_redist.x64.exe)
(x64), which most Windows PCs already have; without it, HiGHS rejects
`solver=hipo`. On CPUs with AVX-512 (some Intel laptops of the 10th and 11th
generation, Xeon workstations, AMD Ryzen 7000 and later), the OpenBLAS in
`highspy-extras` makes HiPO fail at its first iteration ("NaN detected"). The
solve script avoids that by setting `OPENBLAS_CORETYPE=Haswell` on Windows; to
use HiPO outside the model, set it yourself (`setx OPENBLAS_CORETYPE Haswell`,
read by new terminals). Windows' Smart App Control can block parts of the
environment (DLL load failed: "An Application Control policy has blocked this
file"); in that case run the model in WSL2, following the Linux steps.

Static plot export (`write_image`, kaleido v1) needs a Chrome binary. Without one
every PNG/SVG output fails with "Kaleido requires Google Chrome to be installed";
a Chrome already in `/Applications` works as well. HTML outputs need nothing.

> [!TIP]
> The `commit-msg` hook strips email addresses from commit messages for privacy.
> Bypass it for a single commit with `git commit --no-verify`.

### 2. The package, one install per checkout

The code under `workflow/` is an installable package (`pyproject.toml`), with
two top-level packages: `common` and `scripts`. Every module imports the others
through them (`from common._paths import DATA`,
`from scripts.grid._helpers_grid import iso`), in Snakemake scripts and tests
alike, never by a sibling module's bare name or through a `sys.path` insert.
Nothing puts `workflow/` on `sys.path`, so a checkout that is not installed
fails everywhere with `ModuleNotFoundError: No module named 'common'`.

`uv sync` installs the checkout it runs in, into that checkout's `.venv`. Every
further checkout on the machine (git worktrees, copies under `~/lcox-runs`)
needs its own `uv sync`; uv's cache makes that quick. To see which checkout an
environment imports, run `uv run python -c "import common; print(common.__file__)"`.

### The conda environment (deprecated)

`environment.yaml` still builds a working conda environment, including the
HiGHS fork, while the move to uv settles; it will be removed. With it the
package is installed without its dependencies:

```bash
conda env create -f environment.yaml
conda activate lcox-steel
pip install -e . --no-deps
```

With several checkouts on one machine, give each its own venv layered on the
conda environment, so each imports its own code, and run Snakemake and pytest
through it with `python -m snakemake …` and `python -m pytest`:

```bash
conda activate lcox-steel     # the venv needs the env's PROJ_DATA / GDAL_DATA
uv venv --system-site-packages --python "$CONDA_PREFIX/bin/python" .venv
uv pip install --python .venv/bin/python -e . --no-deps
source .venv/bin/activate     # in each new shell, after conda activate
```

### 3. External data files

Geographic datasets must be downloaded manually and dropped in as ZIPs — the
pipeline reads them directly via geopandas, no extraction step needed.

**World EEZ v12** — https://www.marineregions.org/downloads.php (free registration).
Choose "World EEZ v12 (2023)" → Shapefile. Save as
`data/shapes/offshore_zones/eez_v12.zip`. Any v11/v12 works; it needs the
`ISO_TER1` and `POL_TYPE` columns.

**Natural Earth 1:110m Admin-0 countries** —
https://www.naturalearthdata.com/downloads/110m-cultural-vectors/. Save as
`data/shapes/ne_110m_admin_0_countries/ne_110m_admin_0_countries.zip`.

**Natural Earth 1:10m Admin-1 states and provinces** *(for sub-national areas —
the NEM regions, Brazil's submarkets, Alberta and Ontario — whose geometry is the
dissolve of the states their `admin1_names` list; Admin 1 is not published at
1:110m)* — https://www.naturalearthdata.com/downloads/10m-cultural-vectors/. Save as
`data/shapes/ne_10m_admin_1_states_provinces/ne_10m_admin_1_states_provinces.zip`,
or fetch directly:

```bash
curl -sSL --create-dirs -o data/shapes/ne_10m_admin_1_states_provinces/ne_10m_admin_1_states_provinces.zip \
  https://naturalearth.s3.amazonaws.com/10m_cultural/ne_10m_admin_1_states_provinces.zip
```

Those areas' geometries are also committed under `resources/shapes/`, so without
this zip the workflow uses them as they are.

**Natural Earth 1:10m land** *(only for `res_cf.eligibility_source: availabilitymatrix`
— the finer-coastline land-sea mask; the default `indicatormatrix` does not need it)* —
https://www.naturalearthdata.com/downloads/10m-physical-vectors/. Save as
`data/shapes/ne_10m_land/ne_10m_land.zip`, or fetch directly:

```bash
curl -sSL -o data/shapes/ne_10m_land/ne_10m_land.zip \
  https://naturalearth.s3.amazonaws.com/10m_physical/ne_10m_land.zip
```

```bash
mkdir -p data/shapes/offshore_zones data/shapes/ne_110m_admin_0_countries \
  data/shapes/ne_10m_admin_1_states_provinces data/shapes/ne_10m_land
# then drop the ZIPs in with the names above
```

Two cache directories ship with one committed reference file each (everything
else is gitignored):

- **ENTSO-E bidding-zone registry** — `data/entsoe_cache/entsoe_bidding_zones.csv`
  is a hand-maintained list of recognised zone codes (`DE_LU`, `FR`, `NO_1`, …).
  `retrieve_entsoe` validates the `area` wildcard against it before any API call,
  raising on an unrecognised code. Update it by hand when ENTSO-E adds/retires a
  zone. (Deriving it from the `entsoe` library's `Area` enum instead is issue #17.)
- **NEM Registration and Exemption List** —
  `data/nem_cache/NEM Registration and Exemption List.xlsx` is a committed AEMO
  snapshot (~1 MB). AEMO's hosting is flaky (it 403s NEMOSIS's default User-Agent,
  hence the patch in `_nemosis_patches.py`), so a checked-in copy makes
  bootstrapping reliable. If absent, `download_nem.py` falls back to a NEMOSIS
  static download; if that also fails, fetch it manually from
  https://www.aemo.com.au/-/media/Files/Electricity/NEM/Participant_Information/NEM-Registration-and-Exemption-List.xls
  (served as XLSX despite the extension) and drop it into `data/nem_cache/` as
  `.xls` or `.xlsx`.

The downloads — the `data/` caches and shapes, `cutouts/` and `.atlite-cache` —
live in the main checkout, and every git worktree of it reads and writes that one
copy. To keep them elsewhere, such as on a larger disk, add
`LCOX_STORE=/path/to/store` to the main checkout's `.env` (see 4.); an exported
`LCOX_STORE` takes precedence.

### 4. API keys

**ENTSO-E** — email transparency@entsoe.eu with "Restful API access" in the
subject, then add the key to a gitignored `.env` in the repo root:

```
ENTSOE_API_KEY=<your-key>
```

### 5. ERA5 access (atlite cutouts)

Register at https://cds.climate.copernicus.eu and configure `~/.cdsapirc` per the
[atlite CDS setup instructions](https://atlite.readthedocs.io/en/latest/installation.html).

## Running the pipelines

### Quick start — the demo (no credentials, no downloads)

The demo runs the hand-kept template instead of the workbook's scenarios, a small self-contained
**demo** that runs after a fresh clone with **no CDS download, no
EEZ/Natural-Earth zips, and no API keys**. It ships a pre-sliced Victoria
(Australia) cutout at 0.5° for its own `DEMO` area, plus that area's geometry
parquets, and takes the best-site (`d2`) capacity-factor science through a
`solve` to a `viz` report. Its scenarios build `h2-dri-eaf` and `moe-eaf`, each
at home and as the export twin, which melts its iron in `ES_SYN`, a made-up
Spain-like market, and `moe-eaf` once more shipping its steel there, so their
destination figures are illustrative only:

```bash
snakemake --config assumptions=config/.template.yaml scenarios=config/.template.csv --cores 4
```

Outputs land at `results/{scenario}/report_{scenario}.csv`, in a few minutes on a
laptop.

### The workbook scenarios

The default target builds every scenario generated from the input workbook. Write
them first; without `config/generated/`, Snakemake stops on the missing file:

```bash
python -m common.generate_inputs                          # writes config/generated/
snakemake -n                                              # preview the full DAG
snakemake --cores 4                                       # build every scenario
snakemake --cores 4 --verbose                             # loud
```

Building them needs the external data and credentials described under
[Setup](#setup) — ERA5 cutouts via CDS, the EEZ/NE zips, and ENTSO-E, NEM or ONS
access for grid-connected scenarios and for any scenario that builds an `-export`
route, whose furnace stands in the destination market and prices its power there.
With a machine profile selected (see [Machine profiles and solver
settings](#machine-profiles-and-solver-settings)), `--cores` comes from it.

### Targeting one output

```bash
# Grid — ENTSO-E prices + generation mix for DEU (bidding zone DE_LU). Cap concurrent API calls:
snakemake resources/timeseries/DEU_grid_emissions_20250101_20251231.parquet --cores 4 --resources entsoe_api=4

# Grid — NEM prices + generation mix (VIC1, 2025):
snakemake resources/timeseries/VIC1_grid_emissions_20250101_20251231.parquet --cores 4

# res_cf — wind-onshore CF for Germany, 2023:
snakemake resources/timeseries/DEU_wind-onshore_area-average_20250101_20251231.parquet --cores 4

# solve — one run, results/{scenario}/.runs/{scenario}_{run}/outputs/{scenario}_{run}.nc:
snakemake results/demo-moe-eaf/.runs/demo-moe-eaf_DEMO/outputs/demo-moe-eaf_DEMO.nc --config assumptions=config/.template.yaml scenarios=config/.template.csv --cores 4
```

The grid rule reads a per-month raw cache — `data/entsoe_cache/` for ENTSO-E,
NEMOSIS's own `data/nem_cache/` — and once a month is cached it is never
re-fetched. Processing those months into a window is redone per run, and the
rule output holds the result: it is keyed by `{area}_grid_{variant}_{dates}`, so
Snakemake reuses it on a re-run and a different date range simply writes a
different file. Transient month failures are retried 3×
with backoff, then logged and skipped — the rule writes partial output and fails
only if *zero* months succeeded, and the next run re-attempts the gaps. Force a
refresh by deleting cache files:

```bash
rm -rf data/entsoe_cache/DE_LU/2024-12   # one month, one area
rm -rf data/entsoe_cache/*/2024-12       # one month, all areas
```

The `res_cf` chain is `make_area_geometry` → `make_offshore_geometry` →
`retrieve_area_cutout` → `area_average`. The `{tech}` wildcard is
`wind-onshore`, `wind-offshore`, or `solar`. `make_area_geometry` builds an
area's land as its Natural Earth Admin 0 country (by `iso3`), or, for an area
whose registry entry lists `admin1_names`, as the dissolve of those Admin 1
states or provinces — that is how a NEM region or a Brazilian submarket gets its
outline. Such an area's offshore geometry comes from `make_zone_offshore_geometry`
instead: its country's offshore area split among the country's Admin 1 units by
nearest coast, so neighbouring areas never share a cell of sea.

> [!NOTE]
> **Cutout bounds = land ∪ offshore.** `retrieve_area_cutout` reads the pre-built
> `{area}_geo.parquet` and `{area}_offshore_geo.parquet`, unions them, and
> takes the bounding box padded by `res_cf.cutout.bbox_pad_deg`. Unioning the
> offshore zone in matters: it can reach `res_cf.offshore_max_distance_km`
> (~200 km) from the coast — well beyond a land-only bbox + 1° pad — so without
> it the offshore-wind cells get clipped out of the cutout. The mainland_bbox
> filter and EEZ clip are already applied upstream by `make_area_geometry` /
> `make_offshore_geometry` / `make_zone_offshore_geometry`, so the geometry is
> computed once. An area's `cutout_bbox` replaces the box altogether.

### Naming convention

Five identifiers — **route, tech, variant, area, dates** — have one spelling
each, set in the scenario tables, and every layer below spells them the same:
the assumptions blocks, the Snakemake wildcards and rule names, the script
filenames, and the PyPSA component names.

Name scenarios with **dashes** between words (`VIC-2025-solar-ewin`,
`DE-2023-grid-p95`), not underscores. The underscore is the field separator in
the names these compose into (a run's folder is `<scenario>_<run>`), so reserving
it keeps the boundaries legible at a glance. Route, tech and variant follow the
same rule (`moe-eaf`, `wind-onshore`, `area-average`, `anchor-colo-n3`).

The **`area`** column is the exception — it keeps underscores, because official
market-zone codes use them (`DE_LU`). The registry is the top-level `areas:`
block in `config/config.yaml`, and nothing infers anything from the shape of a
code: what an area can be used for follows from its entry.

An area is a country (`DEU`, `FRA`, `ESP`, `AUS`, `BRA`) or a sub-national market
zone (`VIC1`), written as its registry key.

On the grid, an area with no market of its own trades through the `zones:` its
entry lists, so input generation runs a grid scenario there once per zone —
Australia on the grid yields its NEM regions separately, while an islanded
scenario keeps the whole country.

## Inputs

`assumptions` and `scenarios` in `config/config.yaml` name the base assumptions and the scenario table
`snakemake` runs; a scenario's overlay, if it has one, is
`config/overlays/{scenario}.yaml`. There are two sets of them:

| | base assumptions | scenario table | kept by |
|---|---|---|---|
| default | `config/generated/assumptions.yaml` | `config/generated/scenarios.csv` | `python -m common.generate_inputs`; gitignored |
| `--config assumptions=config/.template.yaml scenarios=config/.template.csv` | `config/.template.yaml` | `config/.template.csv` | hand |

The overlays of both live side by side in `config/overlays/`. The generator's
start with a `# GENERATED` line, and it only ever writes over or removes those;
the hand-kept ones are committed with `git add -f`, as the directory is otherwise
gitignored. `python -m common.generate_inputs --include-template` adds the
template's scenarios to the generated table, so one run builds both, on the
generated base.

Like the numbers in the assumptions, the scenarios are placeholders that exercise
the machinery, not a study.

### From the input workbook

`python -m common.generate_inputs [WORKBOOK] [--charges-dir DIR] [--include-template] [--verbose]`
reads the workbook's `assumptions_inputs` and `scenarios_clean` tabs, and the
electricity-charges workbooks in `data/electricity_charges/`, and writes:

- the base assumptions are `config/.template.yaml` with every value the workbook
  holds replaced by the workbook's (in EUR; a USD row stops the generator);
- every row of `scenarios_clean` becomes a scenario named by its `scenario_id`,
  run once per market zone where the row puts such an area on the grid. A mix
  row runs on its anchor's `anchor-colo-n{N}` series, with N from the row's
  `res_partner_cells`, or `res_cf.anchor_colocation.n_candidates` in the config
  (3) where the row gives none;
- a scenario's overlay carries the values of its locations' regions (WACCs, plant
  fixed O&M, battery costs), then the overrides the row names. An override names a
  model key and gives it a number, a `±n%` change, or a sensitivity level or region
  by name (`{"finance.origin_wacc": "+30%", "res.solar.capex_eur_per_mw": "low"}`);
- a scenario's overlay also carries the electricity charges of each area its
  runs draw electricity in that has a charges workbook,
  `data/electricity_charges/{area}.xlsx`, under `electricity_charges.areas`
  (see "Electricity charges" below).

After editing a charges workbook, run the generator again, as after editing the
input workbook: it rewrites only the overlays of the scenarios in that area, so
Snakemake reruns only their solves. A run whose overlay was written from an
older version of a workbook stops and says so.

It stops before writing anything if a row cannot be translated, listing each
problem with the workbook rows that have it. A workbook row named as a model key
is read as that key. Where the names differ, `workflow/common/_workbook_translation.py`
says which row feeds which key; what the scenario tab's words mean, and which rows
give a key its sensitivity levels and regional values, is in the tables of
`generate_inputs.py`. Every workbook row is read or listed in `UNREAD_ROWS` with
the reason it is not; any other row stops the generator.
`--verbose` lists the unread rows and their reasons.

The workbook it reads is the one as received less two example rows,
`SENS_EXAMPLE_wacc-plus30pct` and `SENS_EXAMPLE_multi-override`, whose overrides
name keys the model does not have (`finance.default_wacc`, and
`electrolyser.capex_usd_per_mw` switched to a `_low` row the workbook lacks). A
note on `scenarios_clean!A1` says the same. The workbook as received, with
those rows, is kept in `data/assumptions/as_received/`, which the generator does
not read. The workbook it reads gives the parts of the grid connection and of
the lines from the renewables as rows of their own: `network.*` for the parts
both sides use, `grid.*` for the grid side's alone and `transmission.*` for the
lines from the renewables'; two unfilled rows carry the model's names,
`grid.fee_eur_per_mw_per_year` and `grid.fee_eur_per_mwh`.

The workbook it reads also takes the values that come from Steel IQ from
v3.0.0 (Systemiq, `master_input_v3.0.0.xlsx`) where the workbook as received
has v1.2/v1.3's. The previous version, with v1.2/v1.3's values and otherwise
the same, is kept beside it as
`Assumptions_yaml_inputs_steel_iq_v1.2-v1.3.xlsx`, which the generator does
not read:

| Row | v1.2/v1.3 | v3.0.0 |
|---|---|---|
| `dri.capex_eur_per_t` | 581.28 | 781.10 (× 860/640 USD) |
| `eaf.capex_eur_per_t` | 372.38 | 499.54 (× 550/410) |
| `moe.capex_eur_per_t` | 1453.20 | 1934.58 (× 2130/1600) |
| `ewin.capex_eur_per_t` | 726.60 | 962.75 (× 1060/800) |
| `eaf_dri.iron_t_per_t_steel` | 1.17 | 1.15 (1.1511) |
| `finance.other.eu_wacc` / `noneu_wacc` | 0.071 / 0.111 | 0.075 / 0.122 |
| `finance.res.eu_wacc` / `noneu_wacc` | 0.035 / 0.077 | 0.067 / 0.114 |

The capex rows keep the workbook's own USD-to-EUR conversion. The WACC rows are,
as in the received workbook, unweighted means of Steel IQ's country values over
the 27 EU and the 221 other countries; v3.0.0 gives a WACC per technology, and
its DRI row stands in for "other". The rows Steel IQ v3.0.0 leaves unchanged
(fixed O&M, the energy use of the shaft, EAF and MOE, the 1.04 iron per t steel
of MOE and EWIN, which already is v3.0.0's) and the rows taken from elsewhere
(H2 per t DRI, EWIN electricity, ore and gas prices) are as received. The
generator does not read the `finance.res` rows yet (`UNREAD_ROWS`).

### The demo

The template's five scenarios, `demo-h2-dri-eaf`, `demo-moe-eaf`, their
`-export` twins and `demo-moe-eaf-ship`, which makes its steel at home and ships
it to `ES_SYN`, sit on the shipped Victoria cutout, so they run after a fresh
clone with no CDS download. Each overlay moves one value its route reads — a
salt-cavern H2 store for the H2 routes, a lower MOE turndown for the MOE ones.

Beside them, twelve scenarios are the workbook's in miniature: what the generator
writes for a workbook row with its iron in AUS and its steel in ESP, moved onto
`DEMO` and `ES_SYN`. They take every route at home and abroad, every power
supply (`islanded_res`, `res_grid`, `grid`), each renewable at both site
variants, a mix around an onshore and an offshore anchor, a grid-only scenario
run once per zone, and one row with an override of each form, and their
overlays carry the regional values the generator picks. `DEMO`'s grid is the
same made-up market as `ES_SYN`'s. So the demo checks, in minutes and with no download or key, that every kind of scenario the
generator builds from the workbook solves and reports. `DEMO`'s offshore anchor
lies more than `max_radius_km` (100 km) from any land cell, so that mix finds no
partners and runs on its anchor alone.

### A scenario with several runs

An area on the grid that trades through market zones is run once per zone.
`report.best_run_by` in `config/config.yaml` names the field that decides which
run stands for the scenario, defaulting to `lcos_eur_per_t_steel`, the levelised cost
of steel. The lowest wins, and a run without a value is never picked over one
with it.

`pick_best_run` copies the winner's report, diagnostic, network and assumptions
up into `results/{scenario}/`, so a scenario's folder looks the same whether it
had one run or several, and nothing about zones is left for a reader of
`report_{scenario}.csv` to interpret. The other zones are not lost, because what
they cost is itself a result: every run keeps its complete folder under
`results/{scenario}/.runs/{scenario}_{run}/`, beside `runs.csv`, which lists the
runs and says which one was picked. A scenario with one run has one entry, so
`results/*/.runs/` is the complete record of every run solved.

## Configuration

| File | Holds |
|------|-------|
| `config/config.yaml` | Pipeline knobs: `logging`, `assumptions` and `scenarios` (the base assumptions and scenario table to run), `solving` (HiGHS's options, empty: HiGHS as released), `entsoe` (data types), `nem` (`eur_per_aud` FX), `report` (`best_run_by`), `res_cf` (turbines, CF flags, cutout settings), `areas` (the area registry). |
| `profiles/{machine}/overlay.yaml` | One machine's config overlay, merged over `config/config.yaml` when its profile is selected: its solver options (see [Machine profiles and solver settings](#machine-profiles-and-solver-settings)). |
| `config/.template.yaml` | A complete assumptions file, every key the model reads: the demo runs on it as it stands, and `python -m common.generate_inputs [WORKBOOK]` writes `config/generated/assumptions.yaml` from it, replacing each value the input workbook, `data/assumptions/Assumptions_yaml_inputs.xlsx`, holds with the workbook's (in EUR) and each value `_workbook_translation.py` sets for every workbook scenario with that; the rest are backstop values, copied over as they stand. |
| `config/generated/assumptions.yaml` | Generated from the input workbook and `config/.template.yaml`; edit those instead. Base techno-economics: CAPEX/OPEX, financing periods, the WACC (`finance.origin_wacc` for everything up to the iron, `finance.destination_wacc` for an export route's EAF, steel store and the furnace's grid connection), electrolyser efficiency, plant sizing, the steel process steps (`h2-dri`, `ng-dri`, `eaf`, `moe`, `ewin`, `briquetting`, `iron_store`), natural-gas price/CO2 (`natural_gas`), grid connection charges, and what freight costs (`transport`), with the legs from each origin country to each destination in `transport.distance_km` — a run looks up its own, a market zone shipping as its country, and a pair not listed stops the run. Also the emission factors the report levelises (`emissions`) — accounting only, never priced into a solve. Numbers only — the route is chosen by the scenario table, never here. Loaded by `solve_network` as an **input file**, not a global `configfile:`. Tech keys (`res.wind-onshore`, `res.solar`, …) match the scenario table's `tech`. |
| `config/overlays/{scenario}.yaml` | *Optional* per-scenario overlay, deep-merged onto the base so it carries only the keys it moves. **File presence is the toggle**: the `optional()` shim resolves it at job-evaluation time, and a scenario without one runs on the base as it stands. It never selects a route. The generator writes and removes its own (marked `# GENERATED`); the rest are kept by hand. |
| `config/generated/scenarios.csv`, `config/.template.csv` | The scenario tables: one row per input series of a run. Columns: `scenario, run, route, tech, variant, area, start_date, end_date`. A run's rows name the origin's series first; its first area is its origin and its second its destination, and a third is an error. Route and dates are the same on every row of a run. `#` lines are comments. |

### Machine profiles and solver settings

Snakemake reads two profiles on every run. `profiles/default/profile.yaml`
is the workflow's own and holds only what every machine shares. The other is
the machine's, a folder under `profiles/`, selected once per shell (or in the
shell's startup file):

```bash
export SNAKEMAKE_PROFILE=profiles/ppaul-mac
```

A machine's `profile.yaml` sets its cores, its memory budget and the threads
each solve gets (`set-threads`), and loads the `overlay.yaml` beside it, a
config overlay merged over `config/config.yaml`. That overlay holds the
machine's solver options under `solving.options`, which is empty in
`config/config.yaml`: without a machine profile, solves run HiGHS as released,
with its defaults. Each machine keeps the options its own runs need, HiPO's
included, and a profile folder may carry a `README.md` on why. Beside them,
`solving.fallback_options` (empty in `config/config.yaml`: no second try) are
the options a solve that stops short of an optimum ("Unknown", "Iteration
limit") is run with once more before the run fails; `bennet-wsl` sets HiPO's
defaults with crossover there. Overlays exist
only there; a `--configfile` on the command line would replace the profile's.
Keys of the default profile win over the machine's, so the two set different
keys. A new machine is a copy of an existing folder.

The `hipo_*` options exist only in the HiGHS fork (Setup 1); a solve stops at
once, naming them, if the installed highspy rejects any option. Dispatch
figures (curtailment, generation, storage throughput) can differ between
solvers and options, as the model's dispatch is not unique; costs and
capacities agree. Each run records what solved it: the merged config, the
options HiGHS was given and highspy's version are in the network's `n.meta`,
and in `config/config_used.yaml` beside the run's report.

## Data formats

**Grid** (`resources/timeseries/{area}_grid_{variant}_{start}_{end}.parquet`):
UTC hourly `DatetimeIndex`, leading `price` column (EUR/MWh). Three variants:

| variant | columns | for |
|---|---|---|
| `dayahead` | `price` | a solve, and nothing else |
| `emissions` | `price` + one per carrier, hourly | the default for grid rows — the solve buys at the price, the report weights the mix by the grid emission factors under `emissions` in the assumptions |
| `full` | all data types, native resolution | analysis; adds load, RES forecast and cross-border flows |

The carrier column names are the shared vocabulary the downloaders emit
(`brown_coal`, `hard_coal`, `gas`, `wind_onshore`, …), which is what lets one
factor table serve every market. `full` is not a mix source despite carrying the
carriers: it is at native resolution, so reading an hour off it would take the
`:00` instant for the hour's mean.

Five real sources and the demo's synthetic one sit behind `retrieve_grid_data`,
and they do not all serve all three variants. A scenario's grid row names one
variant for every area it covers, so a
source that has no generation to publish answers an `emissions` request with the
price alone and says so in its log, rather than refusing and taking the price down
with it:

| source | areas | serves | generation mix? |
|---|---|---|---|
| `entsoe` | DEU, ESP, FRA | all three | yes, per carrier |
| `nem` | the five NEM regions | all three | yes, per carrier |
| `synthetic` | ES_SYN | `dayahead`, `emissions` | yes, made up — the demo's destination |
| `ons` | the four SIN submarkets | `dayahead`, `full` | **no** — the balance dataset aggregates everything thermal into one column, and no single emission factor describes gas, coal, oil, biomass and nuclear together |
| `aeso` | AB | `dayahead` | **no** — per-carrier generation needs AESO's keyed API or its bulk metered-volume files |
| `ieso` | ONT | `dayahead` | **no** — Ontario needs a separate XML report |

A run that imports from one of the last three therefore has no emission intensity.
`compile_report` reports its emission fields blank beside
`emissions_unavailable_reason`, which says which area and why — blank on its own
would mean "undefined for this run", which is the schema's existing meaning and the
wrong one here. Everything that does not need a mix is still reported, including
the MWh each user drew. The same goes for a carrier the factor table has no entry
for, except that one is an error: it means the vocabulary has drifted, not that
the data is missing.

**ONS price caveat.** ONS publishes the Marginal Operating Cost (CMO), the shadow
price from the DESSEM dispatch model. Brazil settles on CCEE's PLD, which is the
hourly CMO clipped to an annual floor and cap set by ANEEL, and `_ons.py`
reconstructs PLD by applying those limits (`ons.pld_limits`). The clip is not
cosmetic — a fifth of 2025 SE hours and nearly half of NE hours fall below the
floor — and the reconstruction has been spot-checked against a single published
weekly PLD and is otherwise unvalidated. Raw CMO is kept as `cmo_brl` in the
`full` variant so nothing is lost to the clip.

**Capacity factors** (`resources/timeseries/{area}_{tech}_area-average_{start}_{end}.parquet`):
hourly parquet, `DatetimeIndex` named `time`, one column whose name *is* the tech
key (`solar`, `wind-onshore`, …) with values in [0, 1].

**Results**: each run's folder, `results/{scenario}/.runs/{scenario}_{run}/`,
holds the full solved PyPSA network (`outputs/{scenario}_{run}.nc`), its report
and diagnostic (from `compile_report`) and the assumptions it ran on. The report
carries the levelised cost of steel (€/t) and optimal capacities. `results/{scenario}/` holds the same files of the run that
stands for the scenario (`outputs/{scenario}.nc`, `report_{scenario}.csv`, …).

### The shape of a report

**One column per run, one row per field.** There are far more fields than runs,
so a report reads down the page, and reports put side by side line up. A report
holds one run, named `{scenario}_{run}` like its folder.

```
field,demo-moe-eaf-export_DEMO-ES_SYN
scenario,demo-moe-eaf-export
origin,DEMO
destination,ES_SYN
route,moe-eaf-export
...
lcos_eur_per_t_steel,914.11
```

The **identity fields lead**: the run (`scenario`, `origin` — where the iron is
made — `destination` — where the steel is made, the origin again unless the
route exports — `route, start_date, end_date`; the column's name says which run
it is, and the hidden diagnostic beside the report also carries `run`), one `{tech}_variant` row per input series
(`solar_variant: bestsite-p95`, `wind_onshore_variant: bestsite-p95`), the
`inputs_hash` and `code_hash`, the `run_timestamp` and the `model_run_id`. Everything below them is numbers, so a
reader can skip the block on top and take the rest as a numeric table. The
variant matters because a best-site P95 profile and an area average answer
different questions, and the solved network does not carry it (the solve reads
the parquet, not its name), so `compile_report` takes the scenario table as an
input and reads it back off the run's rows.

`run_timestamp` is when the scenario run was produced: the moment its solve
finished, in ISO 8601 on Europe/Berlin's clock with its UTC offset (e.g.
`2026-10-26T14:03:12+01:00`, or `+02:00` in summer time). It is taken at the
solve, so rebuilding the report from the same solved network does not change
it. It is blank for a run solved before the stamp existed.

`model_run_id` names one solve and no other: the run's `inputs_hash`, the
moment the solve finished on Europe/Berlin's clock, and eight random
characters, as `{inputs_hash}-{YYYYMMDDTHHMMSS}-{random}` (e.g.
`4f2a9c1b8e30-20261026T140312-a1b2c3d4`). Solving the same inputs again gives
the same `inputs_hash` but a new `model_run_id`, so it tells two solves of
identical inputs apart; the random part keeps even two solves finished in the
same second distinct. Like `run_timestamp` it is taken at the solve, so
rebuilding the report does not change it, and it is blank for a run solved
before it existed.

`grid_variant_origin` says whether the plant at the origin was connected to the
grid, and which version of that market's data priced its power. Blank means the
plant was islanded and ran on its own renewables and storage. `emissions`, the
default, means it bought power at the hourly market price and the report works
out that power's CO₂ from the market's hourly generation mix. `dayahead` means
it bought power at the hourly price only, so the run's emission fields are blank
and `emissions_unavailable_reason` says why; a market that publishes no mix
(Brazil, Alberta, Ontario) ends up the same way even when asked for
`emissions`. Only the origin's connection is reported: an export route's
furnace also buys power at its destination, but that series is always
`emissions` and the `destination` field already names the market.

`lcoe_eur_per_mwh` divides the run's whole electricity-system cost per year by
all the electricity that entered the system that year, not by the electricity
the processes used. The denominator contains a) what the solar and wind farms
actually delivered, b) what was bought from the grid, and c) on an export
route, the power the steel furnace buys at its destination. It does not contain
curtailed power, which the farms could have generated but were switched off for,
so it never entered the system; its cost is still in the numerator, because the
farms were paid for. It does count the power lost in the battery's charge and
discharge and on the internal lines, so it is larger than what the processes
used; that difference is reported as `el_losses_gwh`. The `lcoe_*_eur_per_mwh`
parts below it share the same denominator, so they add up to
`lcoe_eur_per_mwh`.

`lcoe_storage_eur_per_mwh_discharged` is the battery's own cost per MWh it
delivered, the companion to its system share `lcoe_storage_eur_per_mwh`. It
divides a) the battery's yearly cost, energy capacity and inverter together,
with its upkeep and the fade bought back, by
b) the electricity it gave back to the plant in a year after the discharge
loss, which the report also gives as `battery_discharged_gwh`. It does not
contain c) the cost of the power that charged it, because that power is already
paid for in the renewables and grid rows, so the figure is what the battery
adds per MWh it delivers, not the full cost of a MWh that came out of it. It is
blank when no battery was built or it never discharged.

On an export route the furnace at the destination buys its power from that
market, and what a MWh delivered to it cost is reported per MWh it drew, in the
same four parts as the cost leaves: a) `destination_grid_price_eur_per_mwh`, the
market price it paid, weighted by the hours it drew in, which is below the
market's yearly average because the furnace chooses cheap hours, and can be
negative where it melted in hours the price was; b)
`destination_grid_fee_eur_per_mwh`, the volumetric grid fee
(`grid.fee_eur_per_mwh`, 0 in the template; in an area with a charges
workbook, its per-MWh charges, see "Electricity charges" below); c)
`destination_grid_connection_capex_eur_per_mwh_imported`, the connection's
annualised capex; and d) `destination_grid_capacity_fee_eur_per_mwh_imported`,
its yearly capacity fee per MW, both spread over the MWh it carried. c) and d)
together are `destination_grid_connection_eur_per_mwh_imported`, a subtotal
never added to them. The four add up to the furnace's whole electricity cost per
MWh, reported as `destination_grid_total_eur_per_mwh_imported`: times the MWh it
drew, they give `cost_destination_electricity_meur`. The
origin's grid has the same set (`grid_price_eur_per_mwh`, `grid_fee_eur_per_mwh`,
`grid_connection_capex_eur_per_mwh_imported`,
`grid_capacity_fee_eur_per_mwh_imported`, and the subtotal
`grid_connection_eur_per_mwh_imported`), per MWh imported at the origin. The
destination's are blank on every route that makes its steel where it made its
iron.

**Electricity charges.** Each area a run draws electricity in, the origin and,
on an export, the destination, is charged in one of two ways:

- `national`, where the area has a charges workbook,
  `data/electricity_charges/{area}.xlsx` (DEU, FRA, ESP): its own tariff.
  `python -m common.generate_inputs` reads the workbook
  (`workflow/common/_tariff.py`) and writes the area's charges into the
  overlay of every scenario that draws electricity in it, under
  `electricity_charges.areas.{area}`: the grid regimes, the charges on
  consumption, the connection costs, and the calendars of the tariff periods,
  off-peak and peak hours as rules, with the workbook's path and SHA-256. The
  solve expands the calendars on the run's own hours
  (scripts/solve/national_fees.py), and stops if the workbook has changed
  since the overlay was written. Such an area's grid connection and the
  lines from its renewables are built from the parts of the assumptions'
  `network` and `transmission` blocks (see *The grid connection and the lines from the
  renewables* below), so a workbook that still prices them
  (`extension_capex`) stops the generator.
- `proxy`, for any other area (AUS, BRA, the NEM and Brazilian zones): the
  generic fees of the assumptions' `grid` block, a capacity fee per MW, a
  volumetric fee per MWh and the connection capex per MW, a line from a RES
  site at `transmission.capex_eur_per_mw_per_km`, and nothing on
  consumption.

The report says which each side was, as `origin_electricity_charges` and
`destination_electricity_charges`; a domestic run's two are the same area's.

The workbook's `model_variable` says what each charge is levied on:

- *the grid connection* (`fee_eur_per_mw_per_year`, `fee_eur_per_mwh`,
  `fee_eur_per_year`, `multiplier`): the Leistungs- and Arbeitspreis, the
  surcharges, metering, the §19 discount. Only a run that buys grid power pays
  them. The rule cuts them into regimes, linear pieces of the bill that each
  hold for a band of utilisation hours and annual energy; what every regime
  charges alike (DEU: the surcharges above the first GWh) is charged on every
  imported MWh, hour by hour, outside the regimes. The solve runs once per regime, each an LP with that
  regime's band as linear constraints, and keeps the cheapest
  (scripts/solve/national_fees.py): five solves for a domestic DEU grid run,
  twenty-five for an export with DEU at both ends. (A single MILP choosing the
  regime with binary variables was tried and dropped: on a full year it ran
  over 50 minutes without proving its optimum.) A grid run is assumed to
  build a connection and import at least 1 GWh a year through it, so the
  tiered surcharges' higher rate on the first GWh sits in the fixed €/yr of
  every regime, and the fixed costs are constants added to every regime's
  cost. The report gives the regime as `grid_tariff_regime` and the hours the
  connection reached as `grid_utilisation_hours`. Utilisation hours are the
  annual import over the connection's size, unless the workbook's settings
  sheet gives `utilisation_window_h`: then over the highest average import
  over that many consecutive hours (FRA: 24, the highest 24-hour rolling
  average). The lower h bound then goes into the LP as one constraint per
  window; an upper h bound cannot, and is refused for such an area.
- *consumption* (`consumption_eur_per_mwh`): the Industriestrompreis and the
  Strompreiskompensation, negative because they are subsidies; only the larger
  of the two is taken. They are paid on the electricity the plant's processes
  drew, own renewables included and battery and line losses not
  (`el_users_gwh`), so a RES-only run in such an area gets them too. They are part of
  the optimisation, and reported as the cost leaf `cost_consumption_charges`
  (and `cost_destination_consumption_charges` for the furnace of an export
  route).
- *charges for connecting* (`connection_capex_eur_per_mw`,
  `connection_capex_eur`): what the tariff charges on top of the connection
  itself, DEU's Baukostenzuschuss, annualised over
  `network.financing_period` at the side's WACC. The part per MW is on the
  connection's size; a fixed sum would be a constant, as every grid run builds
  a connection. Both are in the cost leaf `cost_grid_connection_capex`.
- *the covered share* (`covered_share`, applying to `connection_capex`): the
  share of the grid side of the connection the tariff pays for, FRA's TURPE
  30 %; the plant pays the rest. The lines from its renewables it pays in full.
- *the import in the peak hours* (`peak_import_eur_per_mw_per_year`): FRA's
  `capacity_tax`, a rate on the plant's average import over the peak hours
  of the year's peak days. The workbook's `peak_periods` sheet gives the peak
  hours and how many peak days each season has (FRA: 7–10 h and 17–20 h on
  weekdays, 16 days in Jan–Mar and 6 in Nov–Dec); the solve takes the
  dearest weekdays of the run's prices, so the tax is a €/MWh on the import
  in those hours (rate / number of peak hours, 141 €/MWh for FRA). It is part
  of the grid connection's `fee` leaf.

A discount may hold only for a range of the plant's off-peak share
(`offpeak_min`/`offpeak_max`, FRA's TURPE reduction for anti-cyclical sites).
The workbook's `offpeak_periods` sheet weights every hour of the year in that
share (FRA: the low season's off-peak hours at 1, the high season's at 0.5,
the rest 0), and the solve weights each of the run's hours by it. All
calendar sheets read their hours on the clock of the
`settings` sheet's `timezone`, with the `holidays` sheet's public holidays.

Which rows bill the plant is the workbook's `consumer` column: a row names the
consumer it applies to (DEU: `iron_steel` or `standard`), or none for every
one. Every run is charged as `iron_steel` (`CONSUMER` in
`workflow/common/_tariff.py`): the rows naming it and the rows naming no one.
The `standard` rows (a plant without the energy-intensive reliefs, e.g. to
show what the electricity would cost without them) stay in the workbooks but
are not read. To bring `standard` back, make the consumer a setting again
(`electricity_charges.consumer` in `config/.template.yaml`, with its entry in
`TEMPLATE_BACKSTOPPED_KEYS`), have `build_charges` price each consumer the
workbook names under a `consumers:` level, write the scenario's consumer into
its overlay in `generate_inputs`, and let a row's overrides name it
(`{"electricity_charges.consumer": "standard"}`). Commit 99b2e32 did all of
this.

**The grid connection and the lines from the renewables.** In an area with a
charges workbook (DEU, ESP, FRA) a plant's connection is built from its parts,
the assumptions' `network`, `grid` and `transmission` blocks
(`workflow/scripts/solve/connection.py`):
per grid line, 2 bays at the TSO's substation, a 400 kV double circuit of
`grid.line_length_km` and 2 incoming bays at the plant, as many as the
peak import needs at one circuit's thermal rating (n-1); 400/110 kV
transformers for the peak through the 400 kV busbar plus a spare, each with a
bay at either voltage; per RES site a 110, 220 or 400 kV double circuit,
whichever makes the plant cheapest, with 2 bays at the plant, a 220 kV line
landing on pooled 220/110 kV transformers (n-1) and a 400 kV one on the 400 kV
busbar; and a coupler bay per busbar voltage. Each part costs its annuity over
`network.financing_period`, the grid side and the lines from the
renewables alike, plus a yearly FOM share. An LP prices per MW, so the run is solved in two passes:
every tariff regime with each part priced per MW over one unit's rating (a RES
line as a 220 kV double circuit, `transmission.pass1_reference_kv`), the regimes
compared with the whole units each solution needs in place of that price, and
the cheapest solved once more with those units fixed. Their yearly cost, in no
network cost, is in the network's `meta["connection"]`; the report puts the
grid side in `cost_grid_connection_capex` (or
`cost_destination_grid_connection_capex`) and the lines in
`cost_transmission`, and counts the units (`grid_lines`,
`transformers_400_110`, `{line}_line_kv`, ...). Any other area keeps the
proxies, `grid.connection_capex_eur_per_mw` and
`transmission.capex_eur_per_mw_per_km`, in one pass.

`el_reduction_mwh_per_t_steel` is the electricity that turned ore into iron
over the year, per tonne of steel produced, and `cost_electricity_reduction_eur_per_t_steel`
is the same electricity priced at the system's average cost per MWh. Both
contain a) running the reduction shaft, whether it reduces with hydrogen, gas
or a blend, b) preheating the hydrogen fed into a shaft, and c) the
electrolysis cells on the MOE and EW routes. They do not contain the
electricity that made the hydrogen (`el_electrolyser_mwh_per_t_steel`,
`cost_electricity_electrolyser_eur_per_t_steel`), melting in the furnace, briquetting, or the
battery's and lines' losses. Being per tonne of steel rather than per tonne of
iron, a DRI route's figure carries the furnace's iron yield: about 1.17 t of
iron goes into each tonne of steel (`iron_produced_mt` over `steel_produced_mt`).

`cost_electricity_eur_per_t_iron` is the electricity cost of making the iron,
per tonne of iron. Ironmaking ends at the DRI, liquid iron or plates the shaft
or cells put out. Its numerator is ironmaking's share of the origin's whole
electricity system cost (renewables, battery, grid and transmission). That
share is the electricity drawn by a) the direct reduction shaft furnace or the
MOE or EW cells, b) the hydrogen preheat, and c) the electrolyser, divided by
all the electricity drawn at the origin. The losses in the battery and the
lines are included: ironmaking carries the same share of them as of the
electricity drawn. The briquetting press and the electric arc furnace are left
out: they are steps after ironmaking, and carry the rest of the electricity
and of the losses. The shared system is split by the average-cost rule: every
MWh, whichever step drew it and whenever, is priced at the system's average
cost per MWh, because the model does not track which source supplied which
step. On an export route the furnace melts abroad and draws nothing at the
origin. The denominator is the tonnes of iron the ironmaking step produced
over the year (`iron_produced_mt`): what leaves the shaft or the cells, on
every route, including those that go on to briquette it. The rows below it cut
the same total as the steel's electricity is cut, renewables by technology
into capex and fixed O&M, the battery into power and energy capex, fixed O&M
and the capacity bought back as its cells fade (with time, and with each MWh
cycled), the grid into connection capex, capacity fee, market purchases and
volumetric fee, and transmission, with subtotals beside their parts; they all
end in `_eur_per_t_iron`. Beside them,
`cost_electricity_briquetting_eur_per_t_iron` is the press's own electricity per
tonne of DRI it pressed; it is not part of the iron's total and is never added
to it. Converted to per tonne of steel by the iron per tonne of steel, and
added to the press's and the furnace's own electricity and their share of the
losses, `cost_electricity_eur_per_t_iron` gives back
`cost_electricity_eur_per_t_steel` exactly.

`h2_produced_kg_per_t_steel` is the hydrogen the electrolyser produced over the
year, per tonne of steel produced (`h2_produced_kt` over `steel_produced_mt`).
It is a model result, but on `h2-dri-eaf` it always comes back to the inputs,
the shaft's hydrogen per tonne of iron (`h2-dri.kg_h2_per_t_dri`) times the
iron per tonne of steel, because the hydrogen buffer is lossless and ends the
year where it began. On `mix-dri-eaf` it is the model's own choice of how much
of the reductant is hydrogen, and on the gas, MOE and EW routes it is 0.

`gas_consumed_gwh_lhv` is the natural gas the plant burnt over the year, in
GWh of energy content (LHV). Only the gas and blended DRI shafts burn gas, as
their reducing agent. It is a model result, but on `ng-dri-eaf` it always comes
back to the inputs: the gas shaft's gas per tonne of iron
(`ng-dri.gas_mwh_per_t`) times the iron produced, since that shaft has no
choice of reductant. On `mix-dri-eaf` it is the model's own choice of how much
of the reductant is gas. On the hydrogen, MOE and EW routes it is 0. Per tonne
of steel it is `gas_mwh_per_t_steel`.

`gas_peak_draw_gw` is the highest rate the plant drew gas at in any hour of the
year, in GW LHV: what a gas connection would have to carry. It is 0 on the
routes that burn no gas.

`gas_mwh_per_t_steel` is the natural gas burnt over the year, in MWh LHV, per
tonne of steel produced (`gas_consumed_gwh_lhv` over `steel_produced_mt`). It is a model
result, but on `ng-dri-eaf` it always comes back to the inputs, the gas shaft's
gas per tonne of iron (`ng-dri.gas_mwh_per_t`) times the iron per tonne of
steel, since that shaft has no choice of reductant. On `mix-dri-eaf` it is the
model's own choice, the gas side of the blend whose hydrogen side is
`h2_produced_kg_per_t_steel`. On the hydrogen, MOE and EW routes it is 0.

`lcoi_eur_per_t_iron` is the levelised cost of the iron at the plant gate, per
tonne of iron produced (`iron_produced_mt`: the DRI, liquid iron or plates the
shaft or cells put out). Its numerator is every yearly cost inside a line drawn
round the ironmaking asset, with capital annualised at its own WACC and
financing period: a) the ore, the ironmaking plant's (shaft's or cells') annualised
capex and fixed O&M, the natural gas, and separately the carbon price on the
gas's CO2 (`emissions.co2_price_eur_per_t`, 0 in the template), b) the
hydrogen's electrolyser (annualised capex, fixed O&M and water) and buffer, and
c) ironmaking's electricity, `cost_electricity_eur_per_t_iron`, which already
holds the electrolyser's power, so the hydrogen is counted without it. Storage
goes with what it holds: where the iron can be stored, as EW plates or cooled
MOE iron are, its store is in; hot DRI cannot be stored, and a home-made DRI
route goes straight to the furnace with none. The briquetting press, freight,
the electric arc furnace and the steel side are outside the line. Its parts,
all per tonne of iron, are `cost_ore_eur_per_t_iron`,
`cost_ironmaking_plant_capex_eur_per_t_iron`,
`cost_ironmaking_plant_fom_eur_per_t_iron`, `cost_gas_purchase_eur_per_t_iron`,
`cost_gas_carbon_eur_per_t_iron`, `cost_electrolyser_eur_per_t_iron`,
`cost_h2_buffer_eur_per_t_iron`, `cost_electricity_eur_per_t_iron` and
`cost_iron_store_eur_per_t_iron`, and they add up to it exactly.
`cost_h2_production_eur_per_t_iron` is never one of the parts: it holds the
electrolyser's power a second time. The plant's two halves are also given
together as `cost_ironmaking_plant_eur_per_t_iron`, a subtotal beside them that
is never added to them.

`lcohbi_eur_per_t_hbi` is the levelised cost of the briquettes at the plant
gate, on a route that presses its DRI for export, per tonne of briquettes
produced (`hbi_produced_mt`). Its numerator is a) the iron's whole cost
(`lcoi_eur_per_t_iron` times `iron_produced_mt`), b) the press's annualised
capex and fixed O&M, and its electricity with its share of the battery's and
lines' losses, and c) the stockpile the briquettes wait in before shipping.
Dividing by the briquettes rather than the DRI spreads the cost of the fines
the press screens out over the tonnes that are left. It is blank on every route
that does not briquette. Its parts, all per tonne of briquettes, are
`cost_ironmaking_eur_per_t_hbi` (the iron's whole cost), the press's
`cost_briquetting_plant_capex_eur_per_t_hbi` and
`cost_briquetting_plant_fom_eur_per_t_hbi` (together
`cost_briquetting_plant_eur_per_t_hbi`, a subtotal never added to them),
`cost_electricity_briquetting_eur_per_t_hbi` (the press's electricity with its
share of the losses) and `cost_iron_or_hbi_store_eur_per_t_hbi`, and they add
up to it exactly.

`cost_ironmaking_eur_per_t_hbi` is the cost of making the DRI that went into the
briquettes, per tonne of briquettes. It contains everything in
`lcoi_eur_per_t_iron`: a) the ore, the shaft's annualised capex and fixed O&M,
the natural gas and separately its carbon price, b) the electrolyser
(annualised capex, fixed O&M and water) and the hydrogen buffer, and c)
ironmaking's electricity with its share of the losses. It does not contain the
briquetting press, the press's electricity or the HBI stockpile, which are the
other parts of `lcohbi_eur_per_t_hbi`, nor freight or anything on the steel
side. It is the same yearly cost as `lcoi_eur_per_t_iron` times
`iron_produced_mt`, divided by `hbi_produced_mt` instead, so it is about 2 %
higher per tonne: the press screens out about 2 % of the DRI as fines, and the
iron in them was paid for all the same.

`cost_hbi_eur_per_t_steel` is the cost of the briquettes at the plant gate per
tonne of steel produced: the same yearly cost as `lcohbi_eur_per_t_hbi` times
`hbi_produced_mt`, divided by `steel_produced_mt`. It is made of
`cost_ironmaking_eur_per_t_steel`, `cost_briquetting_plant_eur_per_t_steel`,
`cost_electricity_briquetting_incl_losses_eur_per_t_steel` and
`cost_iron_or_hbi_store_eur_per_t_steel`, and is blank on every route that does
not briquette.

`cost_electricity_briquetting_incl_losses_eur_per_t_steel` is the briquetting
press's electricity per tonne of steel, priced at the system's average cost,
together with the press's share of the battery's and lines' losses. It is
blank on every route that does not briquette. It is not the same as
`cost_electricity_briquetting_eur_per_t_steel`, which is the press's
electricity alone, one of the five job rows that carry the losses as a row of
their own. It is never added to that row, nor to
`cost_electricity_losses_excl_ironmaking_eur_per_t_steel`, which holds the
press's share of the losses already.

`lcoi_delivered_eur_per_t_iron_or_hbi` is the cost of the iron where the
electric arc furnace stands, per tonne arriving there: what left the plant gate
plus the freight that carried it. It has two parts. a)
`cost_plant_gate_eur_per_t_iron_or_hbi` is the cost of what left the gate: on
the three DRI routes that ship it, the briquettes, because hot DRI re-oxidises
and cannot be shipped or stored until it is pressed, so it equals
`lcohbi_eur_per_t_hbi`; on every other route, the iron itself, which MOE iron
and EW plates can be shipped as and a home-made DRI route never ships, so it
equals `lcoi_eur_per_t_iron`. It repeats whichever of the two applies, so that
one row reads the same on every route. b) `cost_transport_eur_per_t_iron_or_hbi`
is the freight per tonne arriving, which is the input freight rate over the
route's distance, and 0 on a home-made route, whose furnace stands at the gate.
Freight on a home-made route's finished steel comes after the furnace and is
not part of it. Freight loses nothing and the stockpile ends the year where it
began, so the tonnes arriving are the tonnes that left the gate.

`cost_h2_production_meur` is the yearly cost of producing the hydrogen, in M€:
a) the electrolyser itself (`cost_electrolyser_meur`), b) the hydrogen buffer
(`cost_h2_buffer_meur`), and c) the electricity the electrolyser used
(`cost_electricity_electrolyser_meur`), priced at the plant's average
electricity cost. It equals `lcoh_eur_per_kg` times `h2_produced_kt`, and each
of the three equals its `lcoh_*_eur_per_kg` row times `h2_produced_kt`. The
electricity is not extra money: it is the electrolyser's slice of the
renewables, battery, grid and transmission costs, which the plant already pays
in `cost_res_meur`, `cost_battery_meur`, `cost_grid_meur` and
`cost_transmission_meur`. So `cost_electricity_electrolyser_meur` and
`cost_h2_production_meur` add only to each other and to the electrolyser and
buffer rows. Adding either to the electricity cost groups or to
`total_annual_cost_meur` counts the electrolyser's power twice.
`cost_h2_production_eur_per_t_steel` is the same total per tonne of steel, made
of `cost_electrolyser_eur_per_t_steel`, `cost_h2_buffer_eur_per_t_steel` and
`cost_electricity_electrolyser_eur_per_t_steel`, and the same warning holds:
its electricity part is already inside `cost_electricity_eur_per_t_steel`, so
it is never added to the seven group totals or to `lcos_eur_per_t_steel`.
`cost_h2_production_eur_per_t_iron` is the same total per tonne of iron, all of
it, since all the hydrogen goes into ironmaking: `cost_electrolyser_eur_per_t_iron`
(itself capex, fixed O&M and water), `cost_h2_buffer_eur_per_t_iron` and
`cost_electricity_electrolyser_eur_per_t_iron`. Its electricity part is already
inside `cost_electricity_eur_per_t_iron`, so it is never added to that.

`lcos_eur_per_t_steel` is the sum of seven parents, each €/t steel:
`cost_feedstock_eur_per_t_steel`, `cost_total_plant_eur_per_t_steel`,
`cost_gas_eur_per_t_steel`, `cost_hydrogen_eur_per_t_steel`,
`cost_electricity_eur_per_t_steel`, `cost_storage_eur_per_t_steel` and
`cost_transport_eur_per_t_steel`.

`total_annual_cost_meur` is the same total per year, in M€
(`lcos_eur_per_t_steel` × `steel_produced_mt`), and splits into the same seven
parents: `cost_feedstock_meur`, `cost_total_plant_meur`, `cost_gas_meur`,
`cost_hydrogen_meur`, `cost_electricity_meur`, `cost_storage_meur` and
`cost_transport_meur`, each its €/t steel parent × `steel_produced_mt`. Below
the parents the M€ block is coarser, by component: feedstock is
`cost_ore_meur` and `cost_eaf_consumables_meur`; hydrogen is
`cost_electrolyser_meur` and `cost_h2_buffer_meur`; electricity is
`cost_res_meur`, `cost_battery_meur`, `cost_grid_meur`,
`cost_transmission_meur` and `cost_destination_electricity_meur`; storage is
`cost_iron_or_hbi_store_meur` and `cost_steel_store_meur`. Gas, total plant
and transport are one component each, so parent and component share a row.

`cost_storage_eur_per_t_steel` is the yearly cost of the plant's stockpiles,
per tonne of steel produced: a) the iron or HBI stockpile after ironmaking
(`cost_iron_or_hbi_store_eur_per_t_steel`) and b) the finished-steel stockpile
(`cost_steel_store_eur_per_t_steel`), each its annualised capex. It does not
contain the battery or the hydrogen buffer, which are in the electricity and
hydrogen parents, nor freight, which is a parent of its own.

`cost_transport_eur_per_t_steel` is the yearly cost of freight, per tonne of
steel produced: shipping the iron or briquettes from the origin to the
destination's furnace on an export route, or the finished steel on a route
that makes its steel at home for a destination elsewhere, at the input freight
rate over the route's distance. It is both a parent of `lcos_eur_per_t_steel`
and its own only part, so it has one row. It is 0 where the steel is made and
wanted in the same place.

`emissions_basis` is the name of the set of emission factors that turned the
energy a run used into CO2, for example t CO2 per MWh of coal, gas or
renewable power. It is a label, not a model result: it says which factors the
emission figures rest on, so that runs built on different factors are not
compared by mistake. Today there is one set, `emissions_agorameter`
(Agora Energiewende's Agorameter factors on the `combustion` basis), which
counts only what comes out of the stack, so renewables and nuclear count as
zero.

`emissions_energy_mt_co2_per_year` is what the energy the plant used emitted
over the year, in Mt CO2, written to four decimals. It is CO2, not CO2e: the
grid's emission factors are what comes out of the stack and the gas's what
burning it gives, and the one thing that would make it CO2e, the methane that
leaks from the gas's supply chain, is not counted. Only the freight rows, which
only the hidden diagnostic carries, are CO2e. It is made of a)
`emissions_scope1_gas_mt_co2_per_year`, the natural gas burned in a gas or
blended shaft, and b) `emissions_scope2_electricity_mt_co2_per_year`, all the
electricity drawn, including the battery's and lines' losses, each MWh counted
at the intensity of the hour it was drawn in: the plant's own wind and solar at
zero, grid power at that hour's market mix (location-based, not market-based:
no certificates or PPAs), battery power at the intensity of what charged it,
and on an export route the furnace's power at the destination market's mix.
Scope 1 is only the gas: the process emissions of the steps themselves, EAF
electrodes, carbon injection, the carbon in the pellets, fluxes and the
carburiser, are outside the model, so the figure is not a CBAM or an ETS
number. Scope 3 is not counted either: not the gas's own supply chain
(`emissions.natural_gas_reductant_t_co2e_per_mwh.upstream`, 0), and not the
freight, which only the hidden diagnostic carries.
`emissions_energy_t_co2_per_t_steel` is what the energy the plant used
emitted over the year, in t CO2 per tonne of steel produced, written to four
decimals: `emissions_energy_mt_co2_per_year` ÷ `steel_produced_mt`. It covers
every step that went into the steel, from the ironmaking (shaft or cells,
hydrogen preheat, electrolyser) through the briquetting press to the electric
arc furnace, with the battery's and lines' losses; on an export route the iron
made at the origin and the melting at the destination are both in it. Like the
annual total it is scope 1 gas plus location-based scope 2 electricity, and
excludes the process emissions of the steps themselves and freight, so it is
not a CBAM or an ETS number. It is made of
`emissions_scope1_gas_t_co2_per_t_steel` and
`emissions_scope2_electricity_t_co2_per_t_steel`, the two annual parts
divided the same way. The scope 1 row is all the gas burned, whichever shaft
burned it, so no per-step row holds any gas: the per-step rows
`emissions_scope2_*_t_co2_per_t_steel` are each step's electricity, the
battery's and lines' losses as rows of their own, and add up to
`emissions_scope2_electricity_t_co2_per_t_steel` exactly. Each step's share of
the total is its `emissions_scope2_*_pct` row, and with the gas's share,
`emissions_scope1_gas_pct`, they add up to 100 %.

`emissions_scope2_reduction_t_co2_per_t_steel` is the CO2 of the electricity
that turned ore into iron, per tonne of steel: a) running the reduction shaft,
whether it reduces with hydrogen, gas or a blend, b) preheating the hydrogen
fed into a shaft, and c) the electrolysis cells on the MOE and EW routes, each
MWh at the intensity of the hour it was drawn in. It holds the same
electricity as `cost_electricity_reduction_eur_per_t_steel`, and like it does
not contain the electrolyser, the briquetting press, the furnace or the losses,
which are rows of their own.

`emissions_scope2_ironmaking_t_co2_per_t_steel` is all the electricity CO2 of
making the iron, per tonne of steel: a) the reduction
(`emissions_scope2_reduction_t_co2_per_t_steel`), b) the electrolyser that
made the hydrogen (`emissions_scope2_electrolyser_t_co2_per_t_steel`), and c)
ironmaking's share of the battery's and lines' losses, in proportion to the MWh
a) and b) drew among all the electricity drawn at the origin, as
`cost_electricity_ironmaking_eur_per_t_steel` takes its share of the bill. It
is a subtotal beside the step rows and is never added to them, since it holds
part of the losses a second time. On an export route the furnace draws its
power at the destination, where there are no losses, so it takes no share.

`emissions_scope2_kg_co2_per_kg_h2` is the emissions of the hydrogen the
electrolyser produced, per kg of hydrogen. Its numerator is a) the emissions of
the electricity the electrolyser drew, each MWh counted at the intensity of the
hour it ran in, plus b) the electrolyser's share of the battery's and lines'
losses, in proportion to the MWh it drew among all the electricity drawn at
the origin, the same rule `emissions_scope2_ironmaking_t_co2_per_t_steel` and
the electricity cost rows use. Its denominator is the hydrogen the electrolyser
produced (`h2_produced_kt`). Both parts sit inside the scope 2 electricity
total, and there is no gas in it. So `emissions_scope2_kg_co2_per_kg_h2` ×
`h2_produced_kt` ÷ 1000 gives the hydrogen's Mt CO2 per year, which is part
of `emissions_scope2_electricity_mt_co2_per_year`. The rest of that total is
the other users of electricity: the shaft, the preheat, the EAF, the press, and
their share of the losses. It is 0 when all the electricity came from sources
the emission factors rate at zero, and blank when the grid's mix is unknown.

`emissions_scope2_kg_co2_per_mwh_el` is the average CO2 of a MWh of
electricity the plant used over the year: all scope 2 emissions divided by all
the electricity drawn. Its numerator is
`emissions_scope2_electricity_mt_co2_per_year`, in kg. Its denominator is all
the electricity drawn (`el_users_gwh`) plus the electricity lost in the battery
and the lines (`el_losses_gwh`); the losses go in both, because they emitted
and were also drawn. So `emissions_scope2_kg_co2_per_mwh_el` ×
(`el_users_gwh` + `el_losses_gwh`) ÷ 1,000,000 =
`emissions_scope2_electricity_mt_co2_per_year`.

`emissions_scope2_reduction_kg_co2_per_mwh_el`,
`emissions_scope2_eaf_kg_co2_per_mwh_el`,
`emissions_scope2_electrolyser_kg_co2_per_mwh_el` and
`emissions_scope2_briquetting_kg_co2_per_mwh_el` are each step's own average
CO2 per MWh it drew: its scope 2 emissions divided by its own electricity,
without any share of the losses. The reduction is the shaft or cells and the
hydrogen preheat together. Each equals its `emissions_scope2_*_t_co2_per_t_steel`
row × 1000 ÷ its MWh per tonne of steel (e.g.
`emissions_scope2_eaf_kg_co2_per_mwh_el` =
`emissions_scope2_eaf_t_co2_per_t_steel` × 1000 ÷ `el_eaf_mwh_per_t_steel`).
They are ratios, not parts, and do not add up to anything. Read against the
plant average `emissions_scope2_kg_co2_per_mwh_el`: a step above it drew more
of its power in dirty hours, one below it in clean hours. On an export route
the furnace's figure is the destination grid's, in the hours it melted. A step
that drew nothing is blank.

**Field names use `_` throughout**, including the part that names a tech or a
link. The network and the scenario tables hyphenate those ids, so the report
puts every one through `field_stem`: the tech `wind-onshore` reports as
`wind_onshore_gw_opt` and `cf_wind_onshore`, the link `h2-dri` as
`annuity_factor_h2_dri` and `el_h2_dri_gwh`. Only the *values* keep the
hyphens (`route: moe-eaf`, `solar_variant: bestsite-p95`) — those are ids, and
they still name files and config keys.

**Every run writes the same fields** whatever route it took. The set and its
order are declared in `workflow/common/_report_schema.py`, and `compile_report`
puts each run's row on it before writing. Otherwise the shape would be the
union of whatever runs a scenario happened to contain: solving only `ng-dri-eaf`
would leave the electrolyser out, adding one `moe-eaf` run would grow every other
run's row, and a consumer asking for a field nobody wrote would get silence.

A cell a run has no value for says which of two things it means:

- **`0`** — an amount, and this run's is nothing. A route without a briquetting
  press reports `cost_briquetting_plant_capex_eur_per_t_steel: 0`; it built none, and zero is what that step
  contributed to the cost of its steel. The cost groups stack to
  `total_annual_cost_meur` for every run.
- **blank** — undefined here: a ratio with nothing in its denominator. The
  capacity factor of a turbine that was not built, `lcoh_*` on a route that
  makes no hydrogen, the utilisation of a plant that is not there.

So a blank never means "not looked at", and `0` never means "missing". A
multi-site run additionally names a generator per candidate site; those fields
are not declared in advance and follow the fixed ones.

**Reading one back**: `common._report_schema.read_report(path)` returns a frame
of one row per run with the numbers as numbers. It is the only thing that undoes
the layout — every plot and every reader goes through it — so how the file
is written stays that module's business alone.

### Tying a result to its inputs

A run's name identifies its inputs but does not pin them: assumptions get
edited and timeseries get rebuilt under the same name, so the same run can
describe two different solves. Each row therefore ends with an **`inputs_hash`** — a digest
over the *contents* of every file the solve read (assumptions base + overlay,
area geometry, each CF and grid parquet), stamped into the network by
`solve_network` at solve time.

Two rows with the same hash were built from byte-identical inputs; two that
differ were not, whatever their keys say. Which file moved is answered by the
per-file map that travels with the network, one content digest per input:

```python
n = pypsa.Network(); n.import_from_netcdf("results/{scenario}/outputs/{scenario}.nc")
n.meta["inputs_hash"]   # '4f2a9c1b8e30' — the value in the report
n.meta["inputs"]        # {'config/generated/assumptions.yaml': 'a91c02...', ...}
```

The chain stops at the solve: the CF parquets are pinned by content, not traced
back to the cutout that produced them.

### Cutout caching

ERA5 cutouts are expensive to (re-)download, so `cutouts/{name}.nc` is **not**
marked `protected()`. Instead, `retrieve_area_cutout` keeps a persistent cache under
`cutouts/cache/`, keyed on the *actual* request parameters (module, bounding box,
`dx`/`dy`, time range) — see `workflow/common/_cutout_cache.py`. On a cache hit it
hardlinks the entry into the rule output and skips CDS; on a miss it downloads,
QC-validates, and stores the result. Keying on the real parameters means a
`mainland_bbox` / `offshore_max_distance_km` edit correctly re-downloads instead
of silently reusing a differently-bounded cutout. The legacy sibling
`cutouts/{name}_backup.nc` still works as a fallback (`mv foo.nc foo_backup.nc`
to pin one) and is promoted into the cache on use. A request no entry matches
exactly is cut out of the smallest cached cutout, of any area and the same window
and resolution, whose box covers it — or linked to it, when the boxes are the
same, as for Brazil's submarkets, which take the national box.

Every finished cutout — freshly downloaded, cached, or from a backup — passes
structural QC (`workflow/common/_cutout_qc.py`) before the rule succeeds:
`expver`/ERA5T-mix marker, exact hourly time coverage, no gaps/duplicates, and no
NaN / fully-NaN timesteps. A partial download or ERA5/ERA5T mix therefore fails
the rule loudly instead of flowing into the CF pipeline.

## Logging & live output

Every rule writes a per-(rule, wildcards) log under `logs/` via the Snakemake
`log:` directive. Scripts log through `workflow/common/_logging.py` — no stray
`print()`s. Long loops show a `tqdm` bar with ETA on a TTY and degrade to a single
start/finish line otherwise.

```
logs/
├── retrieve_grid_data/{area}_{variant}_{start}_{end}.log
├── make_area_geometry/{area}.log
├── make_offshore_geometry/{area}.log
├── make_zone_offshore_geometry/{area}.log
├── retrieve_area_cutout/{area}_{start}_{end}.log
├── area_average/{area}_{tech}_{variant}_{start}_{end}.log
├── solve_network/{scenario}_{area}_{route}_{start}_{end}.log
└── compile_report/{scenario}.log
```

Default level is `INFO`. Crank it up two ways:

```bash
snakemake --cores 4 --config 'logging={level: DEBUG}'
snakemake --cores 4 --verbose
```

Noisy upstream libraries (atlite, cdsapi, urllib3, entsoe, pypsa, linopy, fiona,
matplotlib) sit at `WARNING` by default; lower the threshold via
`logging.third_party_level` in `config.yaml`.

### Watching a run live

```bash
mkdir -p logs
snakemake --cores 4 > logs/snakemake.log 2>&1 &
tail -F logs/snakemake.log logs/*/*.log
```

### Watching CDS / ERA5 cutout downloads

ERA5 downloads (`retrieve_area_cutout`) can take **hours**: CDS allows one running job
per user, each `retrieve_area_cutout` job submits ~5 feature requests (one per ERA5
variable group), and a single request commonly spends 20-25 min actually running
plus queue time. So a full country-year cutout is ~2-2.5 h. This is normal.

`workflow/common/_cds_monitor.py` logs progress into
`logs/retrieve_area_cutout/{area}_{start}_{end}.log`. To avoid drowning the log (and
misleading anyone tailing it), it prints **only on a status change**, plus a
periodic "still working" heartbeat:

```
[+0m]  CDS: monitoring queue (status logged on change; heartbeat every 5m)
[+1m]  CDS: running=1 queued=4 done_this_run=0 failed=0
[+24m] CDS: running=1 queued=3 done_this_run=1 failed=0  (a CDS job completed)
[+30m] CDS: still working — running=1 queued=3 done_this_run=1 failed=0 (unchanged 6m; a normal ERA5 job runs ~20-25 min, so this is expected, not a stall)
```

Read `done_this_run` (completions since this download started, counts up to ~5)
for progress. Tune the poll cadence with `res_cf.cutout.cds_poll_interval_s`.

Check the account-wide queue directly at any time:

```bash
python -c "import cdsapi; from collections import Counter; \
print(dict(Counter(j['status'] for j in cdsapi.Client(quiet=True).client.get_jobs()._json_dict['jobs'])))"
# {'accepted': 4, 'running': 1, 'successful': 2}   # accepted = queued
```

**Gotchas (learned the hard way):**
- **Daytime congestion — schedule big runs overnight.** The CDS-MARS archive has a
  fixed global cap (~460 jobs running at once); during EU daytime the queue behind
  it routinely holds several thousand jobs, so a request can wait **an hour or more
  just to *start* running** even though your own per-user limit is free. The exact
  same cutout that finished in ~20 min overnight can stall for hours mid-afternoon.
  You can see this in the accepted job's metadata (`qos.status.limit`:
  `{queued: 3892, running: 460}`). Nothing is wrong — it drains as EU load drops in
  the evening. Kick off multi-cutout batches overnight (CET) for far better
  throughput.
- **Cost/fair-use scheduling (QoS) — heavy usage slows *you* down.** The CDS runs a
  Quality-of-Service scheduler that queues requests and picks what to run next from
  "the user profile, the type of request, and the expected request cost (volume of
  data, CPU usage, etc.)", with very large requests given very low priority and the
  number of simultaneous requests per user capped ([CDS docs](https://confluence.ecmwf.int/display/CKB/Climate+Data+Store+%28CDS%29+documentation)).
  The exact fair-share formula isn't published, but *observed* behaviour matches it:
  after ~30 jobs across 6 cutouts in one day, later cutouts waited **2-4 h for their
  first run slot even as the global queue shrank** — i.e. the account gets
  deprioritised relative to lighter users once it has consumed a lot recently.
  Practical upshot: it's genuinely per-account, so spreading a big batch over more
  days (or overnight) beats hammering it in one sitting; there's no way to buy back
  priority mid-run.
- **Don't read a single snapshot as a stall.** `running=1 queued=4` holding steady
  for 20+ min is one job legitimately running, not a hang. Look at `done_this_run`
  climbing over time, or the heartbeat's "unchanged Xm" note — not one line.
- **One running job per user.** Launching more downloads doesn't parallelise; they
  queue. Leftover/abandoned jobs from an interrupted run keep occupying the slot —
  cancel them with `cdsapi.Client(quiet=True).client.get_remote(job_id).delete()`.
- **Rate limits (HTTP 429)** appear under rapid polling/many API calls; cdsapi
  retries automatically. Keep `cds_poll_interval_s` at 60s+.
- **Recent years may be incomplete.** A year still partly in ERA5T (preliminary,
  ~5-day-to-3-month latency) can download partial or `expver`-mixed; the cutout QC
  gate catches this and fails the rule rather than passing bad data downstream.

**Batch driver.** `workflow/scripts/res_cf/download_cutouts_batch.sh` downloads a
set of cutouts one at a time through the QC-gated rule, logging to
`logs/overnight_downloads.log` and QC-summarising at the end. It is **resume-safe**:
cutouts already on disk / in `cutouts/cache/` are skipped, so re-running after an
interruption or a VM crash picks up where it left off (the expensive downloads
live in the cache, not the script). Run detached and overnight:

```bash
SMK=path/to/snakemake PY=path/to/python \
  nohup bash workflow/scripts/res_cf/download_cutouts_batch.sh &
```

**For long multi-cutout runs, have an agent babysit.** A batch of country-years is
many hours of mostly-waiting punctuated by rare failures — a good fit for a
Claude Code agent that periodically tails `logs/overnight_downloads.log` +
`logs/retrieve_area_cutout/*.log`, distinguishes "still working" from a real failure
using the signals above, and reports/retries. Run it as a background task and let
it wake on a timer.

## Conventions & roadmap

The Snakefile/`.smk` style rules live in `CLAUDE.md`. Planned work and known
issues are tracked in the GitHub issues.

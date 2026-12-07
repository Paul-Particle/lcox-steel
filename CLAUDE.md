# Project conventions

## The installed package: set it up before running anything
`workflow/` is an installable package (`pyproject.toml`) with two top-level
packages, `common` and `scripts`. Nothing puts `workflow/` on `sys.path` any
more, so without the install every script, test and Snakemake run fails with
`ModuleNotFoundError: No module named 'common'`. That error means the
checkout is not installed, not that code is missing. The steps are in README
"Setup → 2. The package, installed per checkout":

- **One checkout on the machine:** `pip install -e . --no-deps` into the
  `lcox-steel` conda env.
- **Several checkouts** (git worktrees, `~/lcox-runs` copies): a `.venv` per
  checkout layered on the conda env (`uv venv --system-site-packages`, then
  `uv pip install -e . --no-deps`). Activate the conda env first, then the
  venv, and run `python -m snakemake …` / `python -m pytest` with the venv's
  Python, not the bare `snakemake` command. Before running anything in a
  checkout, check it is the one installed: `python -c "import common;
  print(common.__file__)"` must print a path inside that checkout.

Imports are always absolute through the two packages:
`from common._paths import DATA`, `from scripts.grid._helpers_grid import iso`,
`from scripts.viz import compile_report`. Never import a sibling module by bare
name and never add `sys.path` inserts; module names that start with a letter
and digit (`d2_bestsite_p95`) import like any other.

## Logging
- f-strings are fine in log calls (`log.info(f"...")`). The old PyPSA-Eur-style
  "%-style only" rule was dropped — lazy-eval/exception-safety wins don't
  bite at this codebase's scale.
- The `format:` template in `config/config.yaml` stays %-style — that's
  `logging.Formatter`'s own substitution syntax (`%(asctime)s`, `%(message)s`),
  not the same thing as call-site formatting.

## Snakefile / `.smk` style
Keep raw Python in `Snakefile` and `workflow/rules/*.smk` to a minimum.
Inside rule bodies (`input:`, `output:`, `params:`, `log:`, …) and at module
scope, **do not** use:

- f-strings (use Snakemake's wildcard-template strings: `"path/{wildcard}/..."`),
- lambdas,
- list comprehensions,
- input functions (def-based callables passed as `input=...`).

Reach for Snakemake's declarative helpers wherever possible:

- `collect(...)` / `expand(...)` for fan-out over wildcards or dataframe rows.
- `lookup(query=..., within=...)` / `lookup(dpath=..., within=config)` for
  pulling values out of a dataframe or the config dict.

Imports and top-of-Snakefile dataframe loads are fine — the constraint is
about per-rule Python, not the file header.

## Two distinct script patterns — don't conflate them

Every Snakemake-invoked script in this repo carries the **stub-fallback
block** so linters/IDEs can resolve module-level `snakemake.*` references:

```python
if "snakemake" not in globals():
    from common._stubs import snakemake
```

Keep this in **every** script (`grid/`, `solve/`, `res_cf/`, `viz/`).
It's a linter shim — independent of whether the script can actually run
standalone.

The **hardcoded-default block** (`_VAR = "de"` etc. with an
`if "snakemake" in globals() and hasattr(snakemake, "wildcards"): override`
guard) is a *separate* pattern that lets a script run without
Snakemake. Only `res_cf/` scripts use it by design. Don't add it to
`grid/`, `solve/`, or `viz/` — those are Snakemake-only.

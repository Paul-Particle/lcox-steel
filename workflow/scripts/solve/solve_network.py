"""Snakemake entrypoint: assemble inputs, build a PyPSA network, solve it, write netCDF.

The network construction itself lives in `build_network.py` (importable in
isolation). This file is the IO + orchestration shell driven by the
`solve_network` rule in `workflow/rules/solve.smk`.
"""

import json
import logging
import os
import sys
import uuid
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

# Workaround for highspy-extras 1.16.0 on Windows: on CPUs with AVX-512 its OpenBLAS picks
# kernels with which HiPO stops at its first iteration ("NaN detected"); the AVX2 (Haswell)
# kernels solve correctly. OpenBLAS reads the variable when highspy is imported, which pypsa
# does, so it is set before the imports below; a value already set wins. Remove once a
# highspy-extras release fixes it.
if sys.platform == "win32":
    os.environ.setdefault("OPENBLAS_CORETYPE", "Haswell")

# pandas 3.0 defaults to ArrowStringArray for strings; xarray (used by PyPSA
# internally) doesn't support it. Set python-native strings before any import
# that touches pandas string data.
import pandas as pd
pd.options.mode.string_storage = "python"

import geopandas as gpd
import pyarrow.parquet as pq
import pypsa

from scripts.solve import national_fees
from scripts.solve._helpers_solve import find_transport_legs, read_run_inputs
from scripts.solve.build_network import build_network, load_assumptions

from common._logging import configure_logging
from common._paths import REPO_ROOT
from common._provenance import code_manifest, input_manifest

if "snakemake" not in globals():
    from common._stubs import snakemake

configure_logging(snakemake)
log = logging.getLogger(__name__)

# Grid-scale li-ion is built at 1-4 h, so a solved battery charging or discharging
# faster than this is worth a look, though nothing in the model forbids it.
MAX_PLAUSIBLE_C_RATE = 1.0


def _area_representative_point(regions_path: Path) -> tuple[float, float]:
    """(lon, lat) of a point guaranteed to lie inside the area's own geometry.

    The plant sits in the middle of the area it is built in. representative_point
    rather than centroid: a centroid can fall outside a concave or multi-part
    country.
    """
    geometry = gpd.read_parquet(regions_path).union_all()
    point = geometry.representative_point()
    return float(point.x), float(point.y)


def _assemble_multisite_cf(
    cf_paths: list[Path], plant_xy: tuple[float, float]
) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Build the (site, tech)-keyed CF frame, sites table and demand-site id.

    Candidate CF parquets (the `multi-n{N}` and `anchor-colo-n{N}` variants)
    carry columns named `{tech}@{cell}` and a JSON `site_coords` entry in their
    Arrow schema metadata mapping each column to {lat, lon}. The demand site
    comes from one of two places:

    - a `demand_site` Arrow-metadata key naming one of the file's own columns
      (the anchor-colo case): that column's site doubles as the plant bus, so
      the anchor generator sits directly on the demand bus (its HVDC link is
      skipped by build_network);
    - otherwise `plant_xy`, the area's own representative point, added as
      site_id "plant" (the multi-n* sweep case).

    Returns (cf_timeseries with a (site, tech) MultiIndex on columns, sites
    DataFrame indexed by site_id with x=lon / y=lat, demand_site id).
    """
    demand_site = None

    cf_parts: dict[tuple[str, str], pd.Series] = {}
    coords: dict[str, tuple[float, float]] = {}  # site_id -> (lon, lat)
    for p in cf_paths:
        df = pd.read_parquet(p)
        meta = pq.read_schema(p).metadata or {}
        site_coords = json.loads(meta.get(b"site_coords", b"{}"))
        demand_col = meta.get(b"demand_site", b"").decode() or None
        if demand_col is not None:
            if demand_col not in df.columns:
                raise ValueError(
                    f"demand_site metadata '{demand_col}' in {p} names no column"
                )
            tech, cell = demand_col.split("@", 1)
            demand_from_file = f"{tech}-{cell}"
            if demand_site is not None and demand_site != demand_from_file:
                raise ValueError(
                    f"conflicting demand sites across CF inputs: "
                    f"'{demand_site}' vs '{demand_from_file}' (from {p})"
                )
            demand_site = demand_from_file
        for col in df.columns:
            if "@" not in col:
                raise ValueError(
                    f"multi-site CF column '{col}' in {p} is missing the "
                    "'{tech}@{cell}' key — multi-site scenarios need multi-n* inputs"
                )
            tech, cell = col.split("@", 1)
            # A cell id (c00, c01, …) is only unique within a tech's parquet —
            # solar@c00 and wind-onshore@c00 are different physical cells — so the
            # global site id folds the tech in.
            site = f"{tech}-{cell}"
            key = (site, tech)
            if key in cf_parts:
                raise ValueError(f"duplicate (site, tech) key {key} across CF inputs")
            cc = site_coords.get(col)
            if cc is None:
                raise ValueError(f"no coords in metadata for column '{col}' in {p}")
            cf_parts[key] = df[col]
            coords[site] = (cc["lon"], cc["lat"])

    cf_timeseries = pd.DataFrame(cf_parts)
    cf_timeseries.columns = pd.MultiIndex.from_tuples(cf_timeseries.columns)

    if demand_site is None:
        demand_site = "plant"
        coords["plant"] = plant_xy
    sites = pd.DataFrame(
        {
            "x": {s: c[0] for s, c in coords.items()},
            "y": {s: c[1] for s, c in coords.items()},
        }
    )
    return cf_timeseries, sites, demand_site


def _tie_battery_inverter(n: pypsa.Network, snapshots) -> None:
    """Charge and discharge share one inverter rating, both in size and in each hour.

    A grid battery's power electronics are bidirectional and rated in MW at the
    grid terminals, which is what `battery.capex_eur_per_mw` prices. A Link's
    p_nom is measured at its bus0, the grid for the charger but the battery for
    the discharger, so the discharger's rating is scaled by its efficiency to
    put both on the grid side (as PyPSA-Eur's `add_battery_constraints` does).

    Within an hour the two directions share that rating too: charging and
    discharging together stay within it, as a plant of many inverter units, or
    one switching direction within the hour, can run them. Without this the two
    links each run at the full rating at once, twice what the inverter carries.
    """
    p_nom = n.model.variables["Link-p_nom"]
    discharge_efficiency = n.links.at["battery_discharger", "efficiency"]
    n.model.add_constraints(
        p_nom.loc["battery_charger"]
        - discharge_efficiency * p_nom.loc["battery_discharger"] == 0,
        name="battery_inverter_rating",
    )
    link_flow = n.model.variables["Link-p"]
    charge_at_grid = link_flow.sel(name="battery_charger")
    discharge_at_grid = discharge_efficiency * link_flow.sel(name="battery_discharger")
    n.model.add_constraints(
        charge_at_grid + discharge_at_grid - p_nom.loc["battery_charger"] <= 0,
        name="battery_inverter_shared_hourly",
    )


def fail_if_highspy_rejects_solver_options(solver_options: dict) -> None:
    """Stop if the installed highspy lacks an option; linopy ignores HiGHS's refusal and solves without it."""
    import highspy

    highs = highspy.Highs()
    highs.setOptionValue("output_flag", False)
    rejected_options = [name for name, value in solver_options.items()
                        if highs.setOptionValue(name, value) != highspy.HighsStatus.kOk]
    if rejected_options:
        raise RuntimeError(f"highspy {highs.version()} rejects the solver options {rejected_options}; "
                           f"install the HiGHS fork with the HiPO options, and on Windows the Microsoft Visual "
                           f"C++ Redistributable, which HiPO needs (README, Setup)")


# Conditions HiPO ends on when it stops short of an optimum without proving anything.
STALLED_CONDITIONS = ("unknown", "iteration_limit")


def build_highs_fallback_options(hipo_fork: dict, solver_options: dict) -> dict:
    """The options for a second try after HiPO stalls; empty when the fork is off or none are set."""
    if not hipo_fork["enabled"] or not hipo_fork.get("fallback_options"):
        return {}
    fallback_options = dict(hipo_fork["fallback_options"])
    fail_if_highspy_rejects_solver_options(fallback_options)
    if "threads" in solver_options:
        fallback_options["threads"] = solver_options["threads"]
    return fallback_options


def build_highs_solver_options(hipo_fork: dict) -> dict:
    """HiGHS as installed, steered by environment variables, or HiPO with the fork's options if enabled."""
    # Snakemake's --config passes nested values as strings, and "false" would read as on.
    if not isinstance(hipo_fork["enabled"], bool):
        raise TypeError(f"solving.hipo_fork.enabled is {hipo_fork['enabled']!r}, not true or false; "
                        f"enable the fork with --configfile config/hipo_fork.yaml")
    if hipo_fork["enabled"]:
        solver_options = dict(hipo_fork["highs_options"])
        fail_if_highspy_rejects_solver_options(solver_options)
    else:
        solver_options = {}
        # HIGHS_SOLVER selects the algorithm: "ipm" (interior-point / barrier) converges
        # in a small, degeneracy-insensitive iteration count and is far faster than the
        # default simplex on the large degenerate grid+p95 LPs. We only read off the
        # objective and capacities (no basis needed), so crossover to a vertex is skipped
        # unless HIGHS_CROSSOVER=on. Unset => HiGHS default (simplex), best for easy LPs.
        highs_solver = os.environ.get("HIGHS_SOLVER")
        if highs_solver:
            solver_options["solver"] = highs_solver
            if highs_solver == "ipm":
                solver_options["run_crossover"] = os.environ.get("HIGHS_CROSSOVER", "off")
    # HiGHS parallelises across cores by default (not governed by OMP_NUM_THREADS).
    # When running many independent solves in parallel (batch runs), pin each to a
    # single thread via HIGHS_THREADS=1 so N solves use N cores instead of each
    # grabbing all of them and thrashing. Unset => HiGHS default (all cores), which
    # is best for a single interactive solve.
    highs_threads = os.environ.get("HIGHS_THREADS")
    if highs_threads:
        solver_options["threads"] = int(highs_threads)
    return solver_options


def main() -> None:
    """Assemble rule inputs, build and solve the network, export it to netCDF.

    The run's rows in its scenario table say what each input series is for (see
    `read_run_inputs`), so this concatenates the CF columns into one multi-tech
    frame, aligns the price series, merges base+overlay assumptions, then builds,
    optimises (HiGHS), and writes the network for the run's one route.
    """
    scenario = snakemake.wildcards.scenario
    run      = f"{scenario}/{snakemake.wildcards.run}"
    out_path = Path(snakemake.output.network)

    run_inputs = read_run_inputs(Path(snakemake.input.scenario_table), scenario,
                                 snakemake.wildcards.run, list(snakemake.input.timeseries))
    route = run_inputs["route"]
    cf_paths = run_inputs["cf_paths"]
    grid_path = run_inputs["grid_path"]
    # By name, not by position: every variant carries a `price` column, but only
    # `dayahead` carries nothing else, and `emissions` puts the generation mix
    # alongside it.
    price_series = pd.read_parquet(grid_path)["price"] if grid_path is not None else None

    # Multi-site mode (one electricity bus per candidate site, distance-costed
    # HVDC links to the demand site) is triggered by the CF data itself: the
    # multi-n* and anchor-colo-n* variants name their columns '{tech}@{cell}',
    # one column per candidate cell. A single-cell input has no '@' and stays
    # on one bus.
    multisite = any(
        "@" in col for p in cf_paths for col in pq.read_schema(p).names
    )

    sites = None
    demand_site = None
    if cf_paths and multisite:
        cf_timeseries, sites, demand_site = _assemble_multisite_cf(
            cf_paths, _area_representative_point(Path(snakemake.input.regions[0]))
        )
    elif cf_paths:
        cf_parts: dict[str, pd.Series] = {}
        for p in cf_paths:
            df = pd.read_parquet(p)
            # Single- and multi-column parquets are uniform: columns are tech keys.
            # d1_area_average.py names single-column outputs by the tech wildcard.
            for col in df.columns:
                if col in cf_parts:
                    raise ValueError(
                        f"{run}: duplicate tech key '{col}' "
                        f"across CF inputs"
                    )
                cf_parts[col] = df[col]
        cf_timeseries = pd.DataFrame(cf_parts)
    elif price_series is not None:
        cf_timeseries = pd.DataFrame(index=price_series.index)
    else:
        raise ValueError(f"{run}: no CF techs and no grid input")

    if price_series is not None:
        price_series = price_series.reindex(cf_timeseries.index)
        if price_series.isna().any():
            raise ValueError(
                f"Price series has {price_series.isna().sum()} missing values after "
                "aligning to CF index. Check that the grid file covers the same period."
            )

    # optional() yields a Namedlist of 0 or 1 paths: present iff a
    # config/overlays/{scenario}.yaml file exists on disk.
    overlays = list(snakemake.input.assumptions_overlay)
    overlay_path = Path(overlays[0]) if overlays else None
    base_path = Path(snakemake.input.assumptions_base)

    assumptions = load_assumptions(base_path, overlay_path)
    overlay_name = overlay_path.name if overlay_path else "none"
    mode = f"multi-site ({len(sites)} sites)" if sites is not None else "single-site"
    log.info(
        f"building {mode} network for {run}: origin={run_inputs['origin']} "
        f"destination={run_inputs['destination']} route={route} "
        f"techs={list(cf_timeseries.columns)} (overlay={overlay_name})"
    )
    # A run with a destination elsewhere ships its iron (an export) or its steel.
    transport_legs = (
        find_transport_legs(assumptions["transport"]["distance_km"], run_inputs["origin"],
                            run_inputs["destination"], snakemake.config["areas"])
        if run_inputs["destination"] != run_inputs["origin"] else None
    )

    # Where an `-export` route melts its iron: the destination's own market series,
    # which a run without a destination elsewhere does not have.
    destination_path = run_inputs["destination_path"]
    destination_price = None
    if destination_path is not None:
        destination_price = (
            pd.read_parquet(destination_path)["price"].reindex(cf_timeseries.index)
        )
        if destination_price.isna().any():
            raise ValueError(
                f"{run}: {run_inputs['destination']}'s price series has "
                f"{destination_price.isna().sum()} missing values after aligning to "
                f"the run's snapshots, so it covers a different period."
            )

    n = build_network(
        route, assumptions, cf_timeseries, price_series,
        sites=sites, demand_site=demand_site, transport_legs=transport_legs,
        destination_price=destination_price,
    )

    # A national run: each area's own charges, from its charges parquet (see
    # scripts/solve/national_fees.py), in place of the assumptions' `grid` fees
    # build_network priced the connections with. A proxy run reads none and
    # keeps them.
    charged_as = run_inputs["electricity_charges"]
    charge_paths = list(snakemake.input.charges)
    if (charged_as == "national") != bool(charge_paths):
        raise ValueError(f"{run}: charged as {charged_as} with {len(charge_paths)} charges parquets")
    meters, consumption_rates, charge_areas = [], {}, {}
    if charged_as == "national":
        charge_areas = national_fees.read_areas(charge_paths)
        sides = ((national_fees.GRID_IMPORT, run_inputs["origin"], price_series,
                  assumptions["finance"]["origin_wacc"]),
                 (national_fees.DESTINATION_SUPPLY, run_inputs["destination"], destination_price,
                  assumptions["finance"]["destination_wacc"]))
        meters = [national_fees.Meter(name, charge_areas[area], price, wacc)
                  for name, area, price, wacc in sides if name in n.generators.index]
        consumption_rates = national_fees.consumption_rates(
            n, charge_areas, run_inputs["origin"], run_inputs["destination"])

    def extra_functionality(n: pypsa.Network, snapshots) -> None:
        _tie_battery_inverter(n, snapshots)
        national_fees.add_consumption_charges(n, consumption_rates)

    log.info(f"optimising with HiGHS (snapshots={len(n.snapshots)})")
    solver_options = build_highs_solver_options(snakemake.config["solving"]["hipo_fork"])

    fallback_options = build_highs_fallback_options(snakemake.config["solving"]["hipo_fork"], solver_options)

    def solve(n: pypsa.Network, extra) -> tuple[str, str]:
        status, condition = n.optimize(solver_name="highs", solver_options=solver_options,
                                       extra_functionality=extra)
        # HiPO can stall a hair from the optimum; the same LP once more with the
        # fallback options before the run counts as failed. Infeasible stays as is.
        if condition in STALLED_CONDITIONS and fallback_options:
            log.warning(f"{run}: HiPO ended {condition!r}; solving again with {fallback_options}")
            status, condition = n.optimize(solver_name="highs", solver_options=fallback_options,
                                           extra_functionality=extra)
            log.info(f"{run}: the fallback ended with status {status!r}, condition {condition!r}")
        return status, condition

    n.meta["electricity_charges"] = charged_as
    if charged_as == "national":
        # Once per combination of the grid connections' tariff regimes, and the
        # cheapest kept (see national_fees): n from here on, which may be a copy.
        n, combo, tried = national_fees.solve_cheapest(
            n, run, meters, assumptions["grid"], solve, extra_functionality)
        n.meta["electricity_charges"] = charged_as
        n.meta["national_charges"] = national_fees.record(
            n, meters, combo, tried, assumptions["grid"], charge_areas, run_inputs["origin"],
            run_inputs["destination"], consumption_rates)
    else:
        status, condition = solve(n, extra_functionality)
        # Anything short of an optimum exports zero capacities that read as the cheapest run.
        if condition != "optimal":
            raise RuntimeError(f"{run}: the solver ended with status {status!r}, condition {condition!r}")

    battery_energy_mwh = n.stores.at["battery", "e_nom_opt"]
    inverter_mw = n.links.at["battery_charger", "p_nom_opt"]
    if battery_energy_mwh > 1e-3:
        c_rate = inverter_mw / battery_energy_mwh
        if c_rate > MAX_PLAUSIBLE_C_RATE:
            log.warning(
                f"battery C-rate {c_rate:.2f} exceeds {MAX_PLAUSIBLE_C_RATE}: "
                f"{inverter_mw:.0f} MW inverter on {battery_energy_mwh:.0f} MWh"
            )

    # Every file the rule declared, fingerprinted into the network so the result
    # stays tied to what produced it. compile_report lifts `inputs_hash` into a
    # report column; the per-file map stays here.
    n.meta.update(input_manifest([Path(raw) for raw in snakemake.input]))
    # And the code that read them. Snakemake runs this file from a copy under
    # .snakemake/scripts/, so it names its own repo path to be counted.
    n.meta.update(code_manifest(
        REPO_ROOT, extra_paths=(REPO_ROOT / "workflow/scripts/solve/solve_network.py",)
    ))

    # When the run was produced, on Berlin's clock with its UTC offset, so the
    # time reads unambiguously in winter and summer alike. Stamped at the solve
    # rather than at the report, which a rerun of compile_report would move.
    solved_at = datetime.now(ZoneInfo("Europe/Berlin"))
    n.meta["run_timestamp"] = solved_at.isoformat(timespec="seconds")
    # And a name for this solve alone: which inputs, when, and a random part so
    # two solves of the same inputs in the same second still differ.
    n.meta["model_run_id"] = (f"{n.meta['inputs_hash']}-{solved_at:%Y%m%dT%H%M%S}"
                              f"-{uuid.uuid4().hex[:8]}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    n.export_to_netcdf(out_path)
    log.info(f"network saved to {out_path} "
         f"(inputs_hash={n.meta['inputs_hash']}, code_hash={n.meta['code_hash']})")


if __name__ == "__main__":
    main()

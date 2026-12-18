"""Compile one solved run into its report.

Invoked by Snakemake's `script:` directive (compile_report rule in viz.smk).
Writes two files: the report viz reads, and a hidden `_diag.csv` beside it that
also keeps the fields the report holds back. Each run carries the `inputs_hash`
the solve stamped into the network, so a number stays tied to its inputs. What
the files look like is common/_report_schema.py's business.
"""

import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pypsa
import yaml
from snakemake.script import Snakemake

from common._constants import H2_LHV_KWH_PER_KG

from common._logging import configure_logging
from common._report_schema import (
    COST_GROUP_PARENT,
    DIAGNOSTIC_FIELDS,
    ELECTRICITY_USERS,
    IRON_ELECTRICITY_JOBS,
    EMISSION_STEPS,
    FREIGHT_LEGS,
    emission_step,
    LEAF_COSTS,
    LEAF_GROUP,
    LEAF_PARENTS,
    LEAF_SUBTOTALS,
    ORE_LINKS,
    ORIGIN_ELECTRICITY_LEAVES,
    REDUCTION_LINKS,
    PROCESS_LINKS,
    RES_TECHS,
    field_stem,
    plant_stem,
    variant_field,
    write_report_file,
)
from scripts.solve import connection
from scripts.solve._helpers_solve import (
    CONNECTION_CARRIERS, LINE_CARRIER, annuity_factor, deep_merge, electricity_draw_ports, find_transport_legs,
    mean_year_hours, read_run_inputs, supply_chain,
)

log = logging.getLogger(__name__)

# The grid carriers that store rather than generate, as both downloaders name
# them. They are not a source of their own, so they are left out of a mix rather
# than counted in it at zero — see `_grid_intensity`.
STORAGE_CARRIERS = ("energy_storage", "pumped_storage")

# ENTSO-E publishes an "Actual Consumption" figure beside the generation of any
# carrier that has one, which the downloader negates and suffixes `_cons`. It is
# a plant's own draw and not a source, whatever the carrier: Germany reports one
# for solar and onshore wind as well as for its storage.
CONSUMPTION_SUFFIX = "_cons"

# The basis the grid emission factors are read on: what comes out of the stack,
# the workbook's key under each carrier. Every report names the set of factors,
# so no number can be read on the wrong footing.
EMISSION_FACTOR_BASIS = "combustion"
EMISSION_FACTORS_NAME = "emissions_agorameter"

# A link's second electricity draw (on bus3), and the user it is reported under.
# The H2 shaft preheats its own feed; the blend shaft's preheat is a link of its
# own, `reductant-h2`, and both land in the same row.
SECOND_DRAWS = {"h2-dri": "reductant-h2"}


def _carrier_key(carrier: str) -> str:
    """The emission table's key for a generator carrier: `wind-onshore` → `wind_onshore`.

    Orientation-suffixed keys fall back to their base tech, the same way
    `build_network._add_generators` resolves them against the res assumptions.
    """
    return field_stem(re.sub(r"_(east|west)_\d+$|_az\d+$", "", carrier))


def _grid_intensity(
    area: str, grid_mix: pd.DataFrame | None,
    factors: dict[str, float], snapshots: pd.Index,
) -> pd.Series:
    """t CO2e per MWh imported, hour by hour, from the area's own generation mix.

    Returns None when the series carries no mix at all. A grid series solved on
    `variant: emissions` carries the area's generation by carrier, and those
    column names are the factor table's keys — which is what the downloaders'
    shared vocabulary was for. Not every market publishes one, and nothing stands
    in for it: the report says the intensity is unknown rather than inventing a
    number. A `full` series carries the carriers too, but at native resolution
    and beside load and flow columns, so it is not a mix source either.

    Storage carriers are left out of the mix altogether rather than counted at
    zero: what a reservoir gives back was generated in some earlier hour that is
    already in here, so excluding both its discharge and its charging is what
    makes stored energy carry the average of everything else. Counting the
    discharge at a factor of zero would instead dilute the mix.

    A `_cons` column is left out for a related reason: it is what a carrier's own
    plants drew rather than anything they made, so the mix is over gross
    generation. It is a few MW against tens of GW either way.

    Production-based: a zone importing coal power from next door reads as clean
    as its own plants. The cross-border columns are in the `full` series if that
    is ever worth fixing.
    """
    columns = [col for col in (grid_mix.columns if grid_mix is not None else [])
               if col != "price"
               and not col.endswith(CONSUMPTION_SUFFIX)
               and col not in STORAGE_CARRIERS]
    if not columns:
        # No mix to read, which is the source's limit rather than a mistake in the
        # scenario table: ONS publishes an undivided thermal aggregate that no
        # single factor describes, and AESO and IESO publish no generation at all.
        # The caller substitutes NaN and states the reason in the report.
        return None
    unknown = [col for col in columns if col not in factors]
    if unknown:
        raise ValueError(
            f"{area}: its grid series has generation columns the emission factor "
            f"table has no entry for: {sorted(unknown)}. Either they are carriers "
            f"and belong in the `electricity_t_co2e_per_mwh` table under "
            f"`emissions` in "
            f"the assumptions, or the series is not a `variant: emissions` "
            f"one — a `full` series carries load and flow columns too."
        )
    missing = pd.Index(snapshots).difference(grid_mix.index)
    if len(missing):
        raise ValueError(
            f"{area}: its grid series does not cover {len(missing)} of the run's "
            f"snapshots (first {missing[0]}, last {missing[-1]}). The series and the "
            f"solved network are for different windows, so pairing them would report "
            f"an intensity from the wrong year."
        )
    # ENTSO-E publishes the odd negative generation hour; a negative would
    # otherwise pull the weighted mean the wrong way.
    generation = grid_mix[columns].clip(lower=0.0)
    generated = generation.sum(axis=1)
    carried = sum(generation[carrier] * factors[carrier] for carrier in columns)
    # An hour the zone generated nothing at all is an hour with no mix to read,
    # so it carries the neighbouring hours' rather than a fabricated zero.
    hourly = (carried / generated.where(generated > 0)).reindex(snapshots)
    return hourly.ffill().bfill()


def _storage_carbon(
    storage_flow: pd.Series, closing_level: float, eta_in: float, eta_out: float,
    generation_intensity: pd.Series,
) -> tuple[pd.Series, float]:
    """What storage gave back each hour, in t CO2, and what it lost over the year.

    `storage_flow` is signed as seen from the electricity bus — positive when the
    battery supplies it, negative when it charges — and `closing_level` is the
    energy left in the store at the final snapshot.

    A battery emits nothing of its own: what comes out carries what went in,
    mixed with whatever was in the tank already. So the tank is followed hour by
    hour — charging adds that hour's carbon and dilutes what was there,
    discharging draws at the blend. The state of charge is the memory, which is
    why there is no averaging window to pick: a tank that turns over daily
    forgets in a day, a seasonal one carries the winter into the spring.

    Both round-trip losses are charged where they happen, at the intensity of
    the energy that suffered them — the charging loss at the hour's generation,
    the discharge loss at the tank's blend — so what the users are charged plus
    what the losses are charged is what the charging drew.

    Two passes, because the state of charge is cyclic: the carbon in the tank at
    the start of the year is whatever the year ends with. The tank mixes, so by
    the second pass it has forgotten where the first one started.
    """
    hourly_intensity = generation_intensity.to_numpy()
    flow = storage_flow.to_numpy()
    carbon = 0.0
    for pass_number in (1, 2):
        opening = carbon
        level = closing_level
        given_back = np.zeros(len(flow))
        lost = 0.0
        for hour in range(len(flow)):
            drawn = max(-flow[hour], 0.0)
            if drawn:
                carbon += drawn * eta_in * hourly_intensity[hour]
                lost += drawn * (1.0 - eta_in) * hourly_intensity[hour]
                level += drawn * eta_in
            injected = max(flow[hour], 0.0)
            if injected:
                taken = injected / eta_out
                blend = carbon / level if level > 0 else 0.0
                carbon -= taken * blend
                level -= taken
                given_back[hour] = injected * blend
                lost += (taken - injected) * blend
        if pass_number == 1:
            # Open the year at the intensity it closed at — the fixed point
            # when the state of charge is cyclic, which is how it is solved.
            carbon = carbon / level * closing_level if level > 0 else 0.0
    # Carbon the tank still holds over what it opened with was paid for and
    # never used, so it is a loss like the others. Nil on a cyclic year,
    # which is what the model solves.
    return pd.Series(given_back, index=storage_flow.index), lost + (carbon - opening)


def _emissions_breakdown(
    n: pypsa.Network, emissions_cfg: dict,
    area: str, transport_legs: dict | None, grid_mix: pd.DataFrame | None,
    destination_area: str, destination_mix: pd.DataFrame | None,
) -> dict[str, object]:
    """What the run emitted in a year, and who to charge it to.

    `by_step` is the annual t CO2 of each step's electricity, the losses as
    steps of their own, and stacks to `sources["electricity"]`. The gas is in
    no step: whichever shaft burned it, it is `sources["gas"]` alone, so no step
    holds both scopes. `electricity_mwh` and `electricity_t` are each user's
    draw and the emissions of that draw alone. `losses_mwh` is the electricity
    the round trip and the home lines and transformers took, which no user drew,
    and `destination_losses_mwh` what an export furnace's connection took abroad.
    `sources` splits the total into electricity and gas.

    `freight_by_leg` is what delivering the output emitted, and is no part of
    `by_step` or `sources`: the boundary is the plant, and how far a customer
    happens to be is a question asked of a route rather than a property of it.
    It is also the one figure here that does not need a grid mix, so it stands
    when the rest cannot be read.

    Accounting only: nothing here reaches the objective (the optional carbon
    price on gas is set in build_network), so nothing here can move a solve.
    And it covers the run's energy alone — the process steps' own
    direct emissions are outside the model boundary, which is why the result is
    not a CBAM or an ETS figure. See the `emissions` block of the
    assumptions.

    Electricity is attributed hour by hour at the intensity of the system that
    supplied it, so a user that ran when the wind blew carries less than one
    that ran flat out. Two systems can exist: the producing area's, where the
    plant's own renewables mix with whatever it imports, and — on an export
    route — the destination's, which is a grid and nothing else.
    """
    # The one place a missing factor is decided: a carrier's emissions enter the
    # run's total, so a factor given as NaN counts as zero. Below this, a NaN is
    # an intensity that could not be read, and stays one.
    factors = (
        pd.Series({carrier: by_basis[EMISSION_FACTOR_BASIS]
                   for carrier, by_basis in emissions_cfg["electricity_t_co2e_per_mwh"].items()},
                  dtype=float)
        .fillna(0.0)
        .to_dict()
    )
    annual = mean_year_hours(n.snapshots) / len(n.snapshots)

    # PyPSA's netCDF export drops a time-varying column whose every value is the
    # default, so a component that never ran comes back missing from the
    # dispatch frame rather than zero — an optimum that builds no battery is an
    # ordinary outcome, not a reason for the whole report to fail.
    zero_series = pd.Series(0.0, index=n.snapshots)
    generator_p = n.generators_t.p.reindex(columns=n.generators.index, fill_value=0.0)
    link_p0 = n.links_t.p0.reindex(columns=n.links.index, fill_value=0.0)
    link_p1 = n.links_t.p1.reindex(columns=n.links.index, fill_value=0.0)
    store_e = n.stores_t.e.reindex(columns=n.stores.index, fill_value=0.0)

    # The destination is found by who feeds it rather than by name, so the bus
    # can be renamed in build_network without breaking the report: the buses its
    # connection's power passes through, its furnace's busbar last.
    destination_buses = (supply_chain(n, "destination_supply")
                         if "destination_supply" in n.generators.index else [])
    destination_bus = destination_buses[-1] if destination_buses else None
    if destination_bus is not None and destination_mix is None:
        raise ValueError(
            f"this run melts its iron in {destination_area}, but no market series for "
            f"{destination_area} over the run's own window reached the report, so what "
            f"its furnace emitted is unknown. The run's grid row for its destination "
            f"is what carries it (`grid_input` in rule compile_report)."
        )
    # Its furnace carries the destination market's own hours, read the same way
    # as any other grid's — so an export route's melt is as clean as the country
    # it melts in was in the hours it ran, and no differently.
    # An intensity that cannot be read becomes NaN rather than an exception, so
    # everything downstream of it lands blank while the MWh either side of it
    # stay real. `unavailable` carries the reason into the report.
    unavailable = None
    destination_intensity = (
        _grid_intensity(destination_area, destination_mix, factors, n.snapshots)
        if destination_bus is not None else None
    )
    if destination_bus is not None and destination_intensity is None:
        unavailable = (
            f"{destination_area} publishes no generation mix, so what this route's "
            f"furnace emitted melting its iron there is unknown"
        )
        destination_intensity = float("nan")

    home_intensity_series = None
    if "grid_import" in n.generators.index:
        home_intensity_series = _grid_intensity(area, grid_mix, factors, n.snapshots)
        if home_intensity_series is None:
            unavailable = unavailable or (
                f"{area} publishes prices but no generation mix, so the emission "
                f"intensity of this run's imported electricity is unknown"
            )
            home_intensity_series = float("nan")

    # What a MWh on the producing area's electricity buses carried, hour by hour:
    # its own generation at the carriers' factors, its imports at the grid's.
    home_buses = set(n.buses.index[n.buses.carrier == "AC"]) - set(destination_buses)
    home_gens = n.generators.index[n.generators.bus.isin(home_buses)]
    generated = generator_p[home_gens].sum(axis=1)
    carried = pd.Series(0.0, index=n.snapshots)
    for gen in home_gens:
        factor = (home_intensity_series if gen == "grid_import"
                  else factors[_carrier_key(n.generators.at[gen, "carrier"])])
        carried += generator_p[gen] * factor

    # Storage supplies the system like anything else, carrying what charged it
    # (see `_storage_carbon`). Without it an hour supplied out of the battery
    # has nothing generating in it, and everything drawn in that hour comes out
    # free: a solar plant that runs its furnace through the night reports about
    # a third light. An hour with nothing generated in it carries nothing.
    generation_intensity = (carried / generated).where(generated > 0, 0.0)
    # Signed as the electricity bus sees it: the charger's p0 is a withdrawal,
    # and the discharger's p1 is already negative leaving the link, so negating
    # it lands positive. A network built without a battery has neither link.
    has_battery = "battery_charger" in n.links.index
    charged = link_p0["battery_charger"] if has_battery else zero_series
    discharged = -link_p1["battery_discharger"] if has_battery else zero_series
    stored_carried, storage_lost_t = _storage_carbon(
        discharged - charged,
        float(store_e.at[n.snapshots[-1], "battery"]) if has_battery else 0.0,
        float(n.links.at["battery_charger", "efficiency"]) if has_battery else 1.0,
        float(n.links.at["battery_discharger", "efficiency"]) if has_battery else 1.0,
        generation_intensity,
    )
    supplied = generated + discharged
    home_intensity = ((carried + stored_carried) / supplied).where(supplied > 0, 0.0)

    # Which links draw electricity is read off the network by
    # `electricity_draw_ports`, the one place that decides it, so the charges on
    # consumption the solve priced and these rows count the same MWh: on bus0 as
    # their input (an electrolyser, a MOE cell), on bus2 alongside the conversion
    # they exist for (a shaft's auxiliaries, the furnace's melt), on bus3 the H2
    # preheat. PyPSA reads a positive port flow as withdrawn from that bus, so
    # every draw is positive as it stands. The schema's list is what the report
    # has columns for, so a new drawing link is an error here rather than a
    # silent hole in the total. The lines and the battery are no users: what
    # they lose is charged below.
    electricity_mwh = {}
    electricity_by_user = {}
    for link, port, bus in electricity_draw_ports(n):
        if port < 3:
            if link not in ELECTRICITY_USERS:
                raise ValueError(
                    f"{link} draws electricity but the report has no field for it. Add it "
                    f"to ELECTRICITY_USERS in common/_report_schema.py, or its draw goes "
                    f"missing from the run's total while every share still reads 100 %."
                )
            user = link
        else:
            # A second draw on bus3 is reported under the user it is for, not the
            # link it is on: the H2 shaft's preheat sits with the blend shaft's, so
            # the preheat has one row whichever shaft drew it.
            if link not in SECOND_DRAWS:
                raise ValueError(
                    f"{link} draws electricity on bus{port} but the report does not know "
                    f"what for. Name the user it belongs to in SECOND_DRAWS."
                )
            user = SECOND_DRAWS[link]
        # PyPSA's netCDF export drops a port's frame, or a link's column in it,
        # when every value is zero.
        flow = n.links_t[f"p{port}"] if f"p{port}" in n.links_t else pd.DataFrame(index=n.snapshots)
        draw = flow.reindex(columns=n.links.index, fill_value=0.0)[link]
        intensity = destination_intensity if bus == destination_bus else home_intensity
        electricity_mwh[user] = electricity_mwh.get(user, 0.0) + float(draw.sum()) * annual
        electricity_by_user[user] = (electricity_by_user.get(user, 0.0)
                                     + float((draw * intensity).sum()) * annual)
    emissions = dict(electricity_by_user)
    electricity_t = sum(electricity_by_user.values())

    # Gas combustion, whichever link burns it: the gas shaft takes it directly,
    # the blended shaft through its gas feed. Scope 1, so it is kept out of the
    # steps, which are the electricity's; it gives the NG-DRI comparison case a
    # figure to hold the grid runs against.
    gas_factors = emissions_cfg["natural_gas_reductant_t_co2e_per_mwh"]
    gas_t_per_mwh = gas_factors["process"] + gas_factors["upstream"]
    gas_t = sum(float(link_p0[link].sum()) * annual * gas_t_per_mwh
                for link in n.links.index[n.links.bus0 == "gas"])

    # Freight over the run's own legs, each mode at its own factor. A diagnostic:
    # kept out of `emissions` so that no total counts it.
    freight = emissions_cfg["freight_kg_co2e_per_t_km"]
    legs = transport_legs or {}
    t_co2e_per_t = sum(freight[mode] * km for mode, km in legs.items()) / 1000.0
    freight_by_leg = {}
    for link in FREIGHT_LEGS:
        if link not in n.links.index:
            continue
        shipped = float(link_p0[link].sum()) * annual
        freight_by_leg[link] = shipped * t_co2e_per_t

    # Round-trip and line losses are electricity nobody consumed, so they belong
    # to no step. The battery's is charged inside the tank, where the intensity
    # of what suffered it is known; a line's is hour by hour, on the system that
    # fed it that hour. Between them and the storage tank, what the users are
    # charged plus what the losses are charged is what the generation carried.
    losses_mwh = 0.0
    if has_battery:
        emissions["battery_losses"] = storage_lost_t * annual
        electricity_t += emissions["battery_losses"]
        losses_mwh += float((charged - discharged).sum()) * annual
    # The lines' and the transformers' at the system they are in: the furnace's
    # connection abroad at the destination's, every other at home. Only the
    # home ones are MWh the home system generated and nobody drew.
    lines = n.links[n.links.carrier.isin(CONNECTION_CARRIERS)]
    abroad = list(lines.index[lines.bus0.isin(destination_buses)])
    at_home = [link for link in lines.index if link not in abroad]
    destination_losses_mwh = destination_losses_t = 0.0
    if len(lines):
        home_lost = link_p0[at_home].sum(axis=1) + link_p1[at_home].sum(axis=1)
        abroad_lost = link_p0[abroad].sum(axis=1) + link_p1[abroad].sum(axis=1)
        destination_losses_t = (float((abroad_lost * destination_intensity).sum()) * annual
                                if abroad else 0.0)
        emissions["transmission_losses"] = (float((home_lost * home_intensity).sum()) * annual
                                            + destination_losses_t)
        electricity_t += emissions["transmission_losses"]
        losses_mwh += float(home_lost.sum()) * annual
        destination_losses_mwh = float(abroad_lost.sum()) * annual

    if unavailable:
        # What each user drew, and what the losses took, are known whatever the
        # mix was — only what it emitted is not. So the MWh stay and every t of
        # CO2 inside the boundary goes blank, the gas included: it stacks into
        # one total with the electricity, and a total that is part known and part
        # not is the number most likely to be quoted as if it were whole. The
        # freight is a distance and a factor, and no total holds it, so it stands.
        nan = float("nan")
        emissions = {step: nan for step in emissions}
        electricity_by_user = {user: nan for user in electricity_by_user}
        electricity_t = gas_t = destination_losses_t = nan

    return {
        "by_step": emissions,
        "electricity_mwh": electricity_mwh,
        "electricity_t": electricity_by_user,
        "losses_mwh": losses_mwh,
        "destination_losses_mwh": destination_losses_mwh,
        "destination_losses_t": destination_losses_t,
        "sources": {"electricity": electricity_t, "gas": gas_t},
        "freight_by_leg": freight_by_leg,
        "unavailable": unavailable,
    }


def _h2_produced_kg(n: pypsa.Network) -> float:
    """Annual H2 produced by the electrolyser, in kg, scaled to a year.

    Read from the electrolyser link's H2-side output, so it is what was made
    rather than what any one consumer drew.
    """
    t_hours = len(n.snapshots)
    # PyPSA Link sign convention: p1 < 0 when the link injects power into bus1,
    # so -p1 is the (positive) H2 LHV output on the hydrogen bus.
    h2_mwh_lhv = -float(n.links_t.p1["electrolyser"].sum()) * (mean_year_hours(n.snapshots) / t_hours)
    return h2_mwh_lhv / (H2_LHV_KWH_PER_KG / 1000.0)


def _marginal_costs(static: pd.DataFrame, flow_t: pd.DataFrame, mc_t: pd.DataFrame) -> float:
    """Total variable cost over the simulated period for one component class.

    `flow_t` is the priced flow (generators: p; links: p0 — PyPSA applies link
    marginal costs to the input side). Hourly marginal costs (grid import)
    live in `mc_t`; everything else uses its static value.
    """
    total = 0.0
    for name in static.index:
        if name in mc_t.columns:
            mc = mc_t[name]
        else:
            mc = static.at[name, "marginal_cost"]
            if mc == 0.0:
                continue
        if name not in flow_t.columns:
            continue
        total += float((flow_t[name] * mc).sum())
    return total


def _national_bill(n: pypsa.Network, generator: str) -> dict | None:
    """The bill the solve recorded for one grid connection of a national run, or None.

    scripts/solve/national_fees.py writes it to n.meta["national_charges"]: the
    regime the connection was billed under, its rates, the fixed €/yr and the
    connection's fixed sum the network costs do not carry. A proxy run, and a
    connection in an area without a workbook, has none and reads the
    assumptions' `grid` fees.
    """
    return ((n.meta.get("national_charges") or {}).get("meters") or {}).get(generator)


def _outside_network(n: pypsa.Network, generator: str) -> tuple[float, float, float]:
    """A connection's yearly costs in no network cost: (the regime's fixed €/yr
    and its floors' top-ups, the connection's fixed one-off sum per year, the power rates on what it
    contracted below the top tariff period: ESP's P1 to P5). All zero without
    a national bill."""
    bill = _national_bill(n, generator)
    if bill is None:
        return 0.0, 0.0, 0.0
    # The floors' top-ups are billed per MWh, with the regime's fixed €/yr.
    return (float(bill["fixed_eur_per_year"]) + float(bill.get("floor_top_up_eur_per_year") or 0.0),
            float(bill["connection"]["lump_sum_eur_per_year"]),
            float((bill.get("contracted_power") or {}).get("eur_per_year_outside_network") or 0.0))


def _consumption_charge(n: pypsa.Network, side: str) -> float:
    """What a national run's area charged one side's consumption, €/yr (negative
    for a subsidy): `origin`, or `destination` for an export's furnace."""
    consumption = (n.meta.get("national_charges") or {}).get("consumption") or {}
    return float((consumption.get(side) or {}).get("eur_per_year") or 0.0)


def _physical_connection(n: pypsa.Network, side: str) -> dict[str, float]:
    """What a plant's connection cost a year, by side, where it was built from its
    parts (scripts/solve/connection.py): `grid`, its grid lines, 400/110 kV
    transformers and couplers, less what the tariff covers, and `res`, the lines
    from its renewables and what they land on. A proxy plant's `res` is its lines.

    `side` is the plant's: `origin`, or `destination` for an export's furnace.
    What the solve priced per MW is on the links; the whole units the cheapest
    regime was solved again with are in n.meta, on no link.
    """
    plant = next((plant for plant in connection.plants_of(n) if plant.side == side), None)
    if plant is None:
        return {"grid": 0.0, "res": 0.0}
    links = {"grid": [plant.grid_line, plant.transformer("400_110")],
             "res": [*connection.res_lines(n, plant), plant.transformer("220_110")]}
    whole = connection.whole_units_eur_per_year(n, side)

    def capital(names: list[str]) -> float:
        names = [name for name in names if name in n.links.index and bool(n.links.at[name, "p_nom_extendable"])]
        return float((n.links.loc[names, "capital_cost"] * n.links.loc[names, "p_nom_opt"]).sum())
    return {key: capital(names) + whole[key] for key, names in links.items()}


def _connection_units(n: pypsa.Network) -> dict:
    """The whole units each plant's connection was solved with, where built from
    its parts (scripts/solve/connection.py), as report fields: the grid lines,
    transformers, busbar couplers and bays, each line from a RES site's voltage
    and count, and the cheapest regime's objective before and after."""
    meta = n.meta.get("connection") or {}
    fields = {}
    for side, plan in (meta.get("plants_built") or {}).items():
        prefix = "destination_" if side == "destination" else ""
        fields[f"{prefix}grid_lines"] = plan["grid_lines"]
        fields[f"{prefix}transformers_400_110"] = plan["transformers_400_110"]
        if side == "origin":
            fields["transformers_220_110"] = plan["transformers_220_110"]
        fields[f"{prefix}busbar_couplers"] = plan["couplers"]
        fields[f"{prefix}tso_bays"] = plan["tso_bays"]
        for kv, count in plan["plant_bays"].items():
            if side == "origin" or kv != "220":
                fields[f"{prefix}plant_bays_{kv}kv"] = count
        for link, entry in plan["lines"].items():
            fields[f"{field_stem(link)}_line_kv"] = entry["kv"]
            fields[f"{field_stem(link)}_lines"] = entry["lines"]
    if "pass2_objective_eur_per_year" in meta:
        for key in ("pass1_objective", "pass2_objective", "whole_units", "pass1_linear"):
            fields[f"connection_{key}_meur"] = meta[f"{key}_eur_per_year"] / 1e6
    return fields


def _connection_rates(n: pypsa.Network, generator: str, assumptions: dict, wacc: float) -> tuple[float, float]:
    """A grid connection's (annualised capex, capacity charge), € per MW and year,
    as its generator was priced: at the proxy `grid` rates, or a national run's
    tariff regime's."""
    bill = _national_bill(n, generator)
    if bill is None:
        grid_cfg = assumptions["grid"]
        return (annuity_factor(wacc, assumptions["network"]["financing_period"])
                * grid_cfg["connection_capex_eur_per_mw"],
                float(grid_cfg["fee_eur_per_mw_per_year"]))
    connection = bill["connection"]
    return (float(connection["annuity_factor"]) * float(connection["capex_eur_per_mw"]),
            float(bill["capacity_eur_per_mw_per_year"]))


def _cost_breakdown(n: pypsa.Network) -> dict[str, float]:
    """Annualised cost per system component group, €/yr; sums to the total.

    Capital costs are already per-year (annualised CAPEX × p_nom_opt); variable
    costs — grid imports, ore, EAF consumables, electrolyser variable opex —
    are scaled from the simulation period up to a year so levelised costs stay
    meaningful on partial-year runs. The reported total annual cost is the sum
    of these groups, so breakdown and total cannot drift apart.
    """
    t_hours = len(n.snapshots)
    annual_scale = mean_year_hours(n.snapshots) / t_hours

    def link_capital(names) -> float:
        idx = [l for l in names if l in n.links.index and n.links.at[l, "p_nom_extendable"]]
        return float((n.links.loc[idx, "capital_cost"] * n.links.loc[idx, "p_nom_opt"]).sum())

    def link_marginal(names) -> float:
        idx = [l for l in names if l in n.links.index]
        return _marginal_costs(n.links.loc[idx], n.links_t.p0, n.links_t.marginal_cost) * annual_scale

    def store_capital(name: str) -> float:
        if name not in n.stores.index or not n.stores.at[name, "e_nom_extendable"]:
            return 0.0
        return float(n.stores.at[name, "capital_cost"] * n.stores.at[name, "e_nom_opt"])

    gens = n.generators
    # Bought power, not built power: these are priced, so they are not part of
    # the renewables the run chose to build.
    non_res = ("grid_import", "gas_supply", "destination_supply")
    res_idx = gens.index[gens.p_nom_extendable & ~gens.index.isin(non_res)]

    def gen_capital(name: str) -> float:
        if name not in gens.index or not gens.at[name, "p_nom_extendable"]:
            return 0.0
        return float(gens.at[name, "capital_cost"] * gens.at[name, "p_nom_opt"])

    def gen_marginal(name: str) -> float:
        if name not in gens.index:
            return 0.0
        return _marginal_costs(
            gens.loc[[name]], n.generators_t.p, n.generators_t.marginal_cost
        ) * annual_scale

    grid_capital = gen_capital("grid_import")
    # Each plant's connection where built from its parts: the grid side with
    # its grid, the lines from the renewables as transmission.
    origin, destination = _physical_connection(n, "origin"), _physical_connection(n, "destination")

    return {
        "res": float((gens.loc[res_idx, "capital_cost"] * gens.loc[res_idx, "p_nom_opt"]).sum()),
        # Energy on the store, power on the charger — the discharger carries no
        # capex, since the pair shares one inverter rating (see solve_network) —
        # and the wear of every MWh the discharger draws from the store.
        "battery": (store_capital("battery") + link_capital(["battery_charger"])
                    + link_marginal(["battery_discharger"])),
        # Generator marginal costs are zero except grid imports (energy price
        # + volumetric fee) and gas, which gets its own group below — so the
        # generic sum minus gas lands in the grid bucket.
        # Plus, on a national run, what its tariff bills outside the network
        # costs: the regime's fixed €/yr and the connection's fixed one-off sum.
        "grid": grid_capital
        + _marginal_costs(
            gens.drop(index=["gas_supply", "destination_supply"], errors="ignore"),
            n.generators_t.p,
            n.generators_t.marginal_cost,
        ) * annual_scale
        + sum(_outside_network(n, "grid_import"))
        + origin["grid"],
        # Gas bill incl. any carbon price (both live on the gas_supply
        # generator's marginal cost).
        "gas": gen_marginal("gas_supply"),
        "electrolyser": link_capital(["electrolyser"]) + link_marginal(["electrolyser"]),
        "h2_buffer": store_capital("h2_buffer"),
        # Every plant's capital and upkeep together: ironmaking, press, furnace.
        "total_plant": link_capital(PROCESS_LINKS),
        # The ore the ironmaking step bought, and apart from it the furnace's
        # consumables: one is ironmaking's, the other steelmaking's.
        "ore": link_marginal(ORE_LINKS),
        "eaf_consumables": link_marginal(["eaf"]),
        # Named for what it may hold, iron or briquettes; the network's store
        # keeps its own name.
        "iron_or_hbi_store": store_capital("iron_store"),
        "steel_store": store_capital("steel_store"),
        "transmission": origin["res"],
        # Freight has no capex — the whole bill is the per-t-km charge. Only
        # one of the two links ever exists: an export route ships its iron, and
        # every other route ships its steel, if it delivers at all.
        "transport": link_marginal(["iron_transport", "steel_transport"]),
        # The destination furnace's own power, kept out of the grid group so an
        # export run shows what it pays at each end.
        "destination_electricity": (gen_capital("destination_supply")
                              + gen_marginal("destination_supply")
                              + sum(_outside_network(n, "destination_supply"))
                              + sum(destination.values())),
        # What a national run's area charged on the electricity the plant's
        # processes drew, from the grid or its own renewables: negative where a
        # subsidy (DEU's Strompreiskompensation). The origin's users, and on an
        # export the destination's furnace. Part of the objective the solve
        # minimised (scripts/solve/national_fees.py); zero on a proxy run.
        "consumption_charges": _consumption_charge(n, "origin"),
        "destination_consumption_charges": _consumption_charge(n, "destination"),
    }


def _fixed_om_share(wacc: float, cfg: dict, capex_key: str, opex_key: str) -> float:
    """Fixed O&M's share of one component's annual cost, as build_network priced it.

    A `capital_cost` in the network is `annuity x capex + fixed O&M` per unit of
    capacity, so the share carries over unchanged to the annual cost of whatever
    the solve went on to build.
    """
    annual_capex = annuity_factor(wacc, cfg["financing_period"]) * cfg[capex_key]
    total = annual_capex + cfg[opex_key]
    return cfg[opex_key] / total if total else 0.0


def _leaf_breakdown(
    n: pypsa.Network, assumptions: dict, breakdown: dict[str, float], steel_t: float,
    electricity: dict,
) -> dict[str, float]:
    """The cost groups cut as finely as the model allows, as report fields.

    `cost_*_eur_per_t_steel` comes out, one column per priced thing plus what each
    parent group of them comes to, stacking to `lcos_eur_per_t_steel`. So does
    `cost_electricity_*_eur_per_t_steel`, which divides one of those groups — the electricity — by
    the job each euro of it paid for. Both are checked against the total they
    stack to rather than assumed to close.

    Every leaf is one component's own annual cost off the solved network —
    `capital_cost x p_nom_opt` for what was built, `marginal_cost x dispatch` for
    what was consumed. Nothing is apportioned by a share of something else: a
    battery's power and energy halves, a grid connection against its energy, and
    each renewable against the others are each the cost the solve incurred, not a
    ratio of config quotes or of levelised contributions.

    The one place the quotes are needed is the capital/fixed-O&M line
    inside a single component, because `capital_cost` is their sum and the
    network keeps no record of the two parts. `assumptions` must therefore be the
    merged base+overlay the solve itself was given.

    `electricity` carries what `_emissions_breakdown` read off the network: each
    user's annual draw in `by_user`, the round trip and the lines in
    `losses_mwh`, and the generation both are supplied out of in
    `generation_mwh`.
    """
    annual_scale = mean_year_hours(n.snapshots) / len(n.snapshots)
    # The furnace is financed where it stands, everything before it where the
    # iron is made, exactly as build_network financed them. It stands at the
    # destination when it buys that market's power.
    origin_wacc = assumptions["finance"]["origin_wacc"]
    furnace_wacc = (assumptions["finance"]["destination_wacc"]
                    if "destination_supply" in n.generators.index else origin_wacc)
    wacc_of = lambda link: furnace_wacc if link == "eaf" else origin_wacc
    leaves = dict.fromkeys(LEAF_COSTS, 0.0)

    def link_capital(name: str) -> float:
        if name not in n.links.index or not bool(n.links.at[name, "p_nom_extendable"]):
            return 0.0
        return float(n.links.at[name, "capital_cost"] * n.links.at[name, "p_nom_opt"])

    def link_marginal(name: str) -> float:
        if name not in n.links.index or name not in n.links_t.p0.columns:
            return 0.0
        priced = n.links_t.p0[name] * n.links.at[name, "marginal_cost"]
        return float(priced.sum()) * annual_scale

    def store_capital(name: str) -> float:
        if name not in n.stores.index or not bool(n.stores.at[name, "e_nom_extendable"]):
            return 0.0
        return float(n.stores.at[name, "capital_cost"] * n.stores.at[name, "e_nom_opt"])

    def generator_capital(name: str) -> float:
        gens = n.generators
        if name not in gens.index or not bool(gens.at[name, "p_nom_extendable"]):
            return 0.0
        return float(gens.at[name, "capital_cost"] * gens.at[name, "p_nom_opt"])

    # -- feedstock: the ore quote on whichever reduction step was built, and the
    # furnace's consumables. Read off the links that carry them rather than from
    # a list of the routes that have them, so a shaft reducing with a blend pays
    # for its ore here like either single-fuel shaft does.
    leaves["ore"] = sum(link_marginal(link) for link in ORE_LINKS)
    leaves["eaf_consumables"] = link_marginal("eaf")

    # -- process plants, each cut into annualised capital and fixed O&M
    for link in PROCESS_LINKS:
        annual = link_capital(link)
        if not annual:
            continue
        share = _fixed_om_share(wacc_of(link), assumptions[link],
                                "capex_eur_per_t", "fom_eur_per_t_capacity_per_year")
        # Each split on its own quotes; the ironmaking steps land in one pair.
        stem = plant_stem(link)
        leaves[f"{stem}_fom"] += annual * share
        leaves[f"{stem}_capex"] += annual * (1.0 - share)

    # -- natural gas: what was paid for the gas, and separately any carbon price
    # on it. Both ride on the gas generator's marginal cost, so the carbon comes
    # out at the rate it was charged and the purchase is what is left of the
    # group. Not "fuel": a shaft's gas is mostly its reducing agent.
    emissions_cfg = assumptions["emissions"]
    gas_mwh = (float(n.generators_t.p["gas_supply"].sum()) * annual_scale
               if "gas_supply" in n.generators.index else 0.0)
    # Read only by a run that burns gas, as the solve reads it.
    leaves["gas_carbon"] = (gas_mwh * emissions_cfg["co2_price_eur_per_t"]
                            * emissions_cfg["natural_gas_reductant_t_co2e_per_mwh"]["process"]
                            if gas_mwh else 0.0)
    leaves["gas_purchase"] = breakdown["gas"] - leaves["gas_carbon"]

    # -- hydrogen: the electrolyser's water and consumables are its marginal
    # cost, so the network separates them from its capital directly, without
    # going through the hydrogen it made and the efficiency it nominally made it at.
    leaves["electrolyser_water"] = link_marginal("electrolyser")
    electrolyser_capital = link_capital("electrolyser")
    if electrolyser_capital:
        share = _fixed_om_share(origin_wacc, assumptions["electrolyser"],
                                "capex_eur_per_mw", "fom_eur_per_mw_per_year")
        leaves["electrolyser_fom"] = electrolyser_capital * share
        leaves["electrolyser_capex"] = electrolyser_capital * (1.0 - share)
    leaves["h2_buffer"] = breakdown["h2_buffer"]

    # -- the electricity system, by technology and by component
    res_idx = n.generators.index[
        n.generators.p_nom_extendable
        & ~n.generators.index.isin(("grid_import", "gas_supply", "destination_supply"))
    ]

    def res_annual(names) -> float:
        gens = n.generators.loc[list(names)]
        return float((gens["capital_cost"] * gens["p_nom_opt"]).sum()) if len(gens) else 0.0

    named = set()
    for tech in RES_TECHS:
        # A multi-site run names a generator per candidate site, so the tech is a
        # prefix rather than the whole name.
        idx = [gen for gen in res_idx if str(gen).startswith(tech)]
        named.update(idx)
        annual = res_annual(idx)
        if not annual:
            continue
        share = _fixed_om_share(origin_wacc, assumptions["res"][tech],
                                "capex_eur_per_mw", "fom_eur_per_mw_per_year")
        leaves[f"res_{field_stem(tech)}_fom"] = annual * share
        leaves[f"res_{field_stem(tech)}_capex"] = annual * (1.0 - share)
    # A generator none of the three techs names has no capex and O&M split to
    # put it in, and no row of its own: an error, rather than a cost parked
    # somewhere undivided or dropped from the stack.
    unnamed = sorted(str(gen) for gen in res_idx if gen not in named)
    if unnamed:
        raise ValueError(
            f"the run built renewable generators the report has no technology for: "
            f"{unnamed}. Add the technology to RES_TECHS in "
            f"common/_report_schema.py, which gives it its own capex and fixed O&M rows."
        )

    # The inverter rating and the energy are two components the solve sized
    # separately, so what each cost needs no assumption about duration. Each
    # capital_cost is the annuity, the maintenance and, on the energy, the
    # calendar fade bought back, divided on build_network's own quotes.
    battery = assumptions["battery"]
    battery_annuity = annuity_factor(origin_wacc, battery["financing_period"])
    power_annual = link_capital("battery_charger")
    power_capital_cost = battery_annuity * battery["capex_eur_per_mw"] + battery["fom_eur_per_mw_per_year"]
    energy_annual = store_capital("battery")
    energy_parts = {
        "battery_energy_capex": battery_annuity * battery["capex_eur_per_mwh"],
        "battery_fom": battery["fom_eur_per_mwh_per_year"],
        "battery_calendar_fade": battery["calendar_fade_per_year"] * battery["capex_eur_per_mwh"],
    }
    energy_capital_cost = sum(energy_parts.values())
    leaves["battery_power_capex"] = power_annual * battery_annuity * battery["capex_eur_per_mw"] / power_capital_cost
    leaves["battery_fom"] = power_annual * battery["fom_eur_per_mw_per_year"] / power_capital_cost
    for leaf, part in energy_parts.items():
        leaves[leaf] += energy_annual * part / energy_capital_cost
    leaves["battery_cycle_wear"] = link_marginal("battery_discharger")

    # The connection pays annuitised capex plus a yearly charge on the same built
    # MW; the imported energy pays the market price plus a flat charge on every
    # MWh. So each divides at the rate it was charged at, and the market price —
    # the one part that is neither a quote nor a capacity — is the remainder.
    # The same for both connections: the origin's, and on an export route the
    # destination furnace's, each financed where it stands.
    grid_cfg = assumptions["grid"]

    # A national run's connection is priced at its tariff regime's rates rather
    # than the assumptions' (`_connection_rates`), and its bill (n.meta, see
    # `_national_bill`) says what its fees came to: everything it billed but the
    # capacity charge is the `fee` leaf, the per-MWh rates (the hourly fee
    # column, the regime's own rate) and the regime's fixed €/yr; the
    # connection's fixed one-off sum is connection capex. So is a connection
    # built from its parts, its grid line, transformers and couplers
    # (`_physical_connection`).
    def split_connection(generator: str, wacc: float, group_total: float, prefix: str, side: str) -> None:
        connection = generator_capital(generator)
        fixed, lump_sum, contracted = _outside_network(n, generator)
        # The origin's lines from its renewables are transmission; an export
        # furnace's connection has none, so all of it is its grid's.
        parts = _physical_connection(n, side)
        physical = parts["grid"] if side == "origin" else sum(parts.values())
        if connection:
            annual_capex, yearly_fee = _connection_rates(n, generator, assumptions, wacc)
            fee_share = yearly_fee / (annual_capex + yearly_fee) if (annual_capex + yearly_fee) else 0.0
            leaves[f"{prefix}_capacity_fee"] = connection * fee_share
            leaves[f"{prefix}_connection_capex"] = connection * (1.0 - fee_share)
        leaves[f"{prefix}_connection_capex"] += lump_sum + physical
        # ESP's power rates on what was contracted below P6 are capacity fees too.
        leaves[f"{prefix}_capacity_fee"] += contracted
        bill = _national_bill(n, generator)
        if bill is not None:
            leaves[f"{prefix}_fee"] = (float(bill["bill_eur_per_year"])
                                       - float(bill["capacity_eur_per_mw_per_year"]) * float(bill["p_nom_mw"])
                                       - contracted)
        else:
            mwh = (float(n.generators_t.p[generator].sum()) * annual_scale
                   if generator in n.generators.index else 0.0)
            leaves[f"{prefix}_fee"] = mwh * float(grid_cfg["fee_eur_per_mwh"]) + fixed
        leaves[f"{prefix}_market"] = (group_total - connection - lump_sum - physical - contracted
                                      - leaves[f"{prefix}_fee"])

    split_connection("grid_import", origin_wacc, breakdown["grid"], "grid", "origin")
    split_connection("destination_supply", assumptions["finance"]["destination_wacc"],
                     breakdown["destination_electricity"], "destination_grid", "destination")

    # -- what is already as fine as the model cuts it
    for group in ("transmission", "iron_or_hbi_store", "steel_store", "transport",
                  "consumption_charges", "destination_consumption_charges"):
        leaves[group] = breakdown[group]

    # Every group is either split into leaves or carried into one, so the leaves
    # come back to the total annual cost. A group that grows a component with no
    # leaf to put it in would otherwise go missing from the stack while every
    # share on the chart still read 100 % of LCOS.
    total = sum(breakdown.values())
    leaf_total = sum(leaves.values())
    if abs(leaf_total - total) > max(1.0, 1e-9 * abs(total)):
        raise ValueError(
            f"the cost leaves come to {leaf_total:,.0f} EUR/yr against a total annual "
            f"cost of {total:,.0f} EUR/yr. Every cost_*_meur group has to be split "
            f"into leaves or carried into one here; LEAF_COSTS in "
            f"common/_report_schema.py is the list of them."
        )

    fields = {f"cost_{leaf}_eur_per_t_steel": value / steel_t for leaf, value in leaves.items()}
    for parent in LEAF_PARENTS:
        fields[f"cost_{parent}_eur_per_t_steel"] = sum(
            value for leaf, value in leaves.items() if LEAF_GROUP[leaf] == parent
        ) / steel_t
    # A few components' leaves added up, beside them rather than among them.
    for name, parts in LEAF_SUBTOTALS.items():
        fields[f"cost_{name}_eur_per_t_steel"] = sum(leaves[leaf] for leaf in parts) / steel_t

    # -- the electricity bill, divided by the job the electricity did. Two systems
    # can pay it: the plant's own, and — on an export route — the market its
    # furnace stands in, which supplies nothing but that furnace. Each system's
    # whole cost is the megawatt-hours it delivered, so pricing every draw at its
    # own system's rate makes the jobs below close on the bill exactly, with no
    # remainder to take up the slack.
    draws = electricity["by_user"]
    destination_mwh = (float(n.generators_t.p["destination_supply"].sum())
                       * annual_scale if "destination_supply" in n.generators.index
                       else 0.0)
    # What is charged on the origin's consumption is part of its system's cost,
    # and the destination's part of the furnace's.
    home_cost = sum(breakdown[group] for group in
                    ("res", "grid", "battery", "transmission", "consumption_charges"))
    destination_cost = (breakdown["destination_electricity"]
                        + breakdown["destination_consumption_charges"])
    home_mwh = electricity["generation_mwh"] - destination_mwh
    home_rate = home_cost / home_mwh if home_mwh > 0 else 0.0
    # The furnace melts on whichever system it stands in; everything else is at
    # home whatever the route. `draws` is keyed by link id as the network spells
    # it — `h2-dri`, not `h2_dri` — which is what REDUCTION_LINKS names too.
    melts_abroad = destination_mwh > 0
    home_draws = {link: mwh for link, mwh in draws.items()
                  if not (melts_abroad and link == "eaf")}
    reduction_mwh = sum(mwh for link, mwh in home_draws.items()
                        if link in REDUCTION_LINKS)
    electrolyser_mwh = home_draws.get("electrolyser", 0.0)
    melt_mwh = 0.0 if melts_abroad else home_draws.get("eaf", 0.0)
    # The press, by name rather than as whatever is left: a link that fits none
    # of the jobs then fails the check below instead of hiding in this one.
    briquetting_mwh = home_draws.get("briquetting", 0.0)
    # And the electricity nobody drew at all: the battery's round trip and the
    # lines'. Its own job rather than part of another, as no step drew it.
    losses_mwh = electricity["losses_mwh"]
    # Every megawatt-hour the home system generated is in exactly one of those
    # five, or the bands below divide the bill by shares that do not add up to
    # it. Checked rather than left as a remainder: a remainder closes on the
    # total whatever it has absorbed, so a step missing from the five would read
    # as part of the leftovers instead of as an error.
    attributed = (reduction_mwh + electrolyser_mwh + melt_mwh
                  + briquetting_mwh + losses_mwh)
    if home_mwh > 0 and abs(attributed - home_mwh) > max(1.0, 1e-6 * home_mwh):
        raise ValueError(
            f"the electricity jobs account for {attributed:,.0f} MWh of the "
            f"{home_mwh:,.0f} MWh this plant generated. Every drawing link has to be "
            f"in REDUCTION_LINKS or be the furnace, the electrolyser or the "
            f"briquetting press; a new one needs a job of its own in "
            f"ELECTRICITY_JOBS — and `draws` is keyed the way the network spells a "
            f"link id (common/_report_schema.py names the lists)."
        )
    jobs = {
        "reduction": reduction_mwh * home_rate,
        "eaf": destination_cost if melts_abroad else melt_mwh * home_rate,
        "electrolyser": electrolyser_mwh * home_rate,
        "briquetting": briquetting_mwh * home_rate,
        "losses": losses_mwh * home_rate,
    }
    # The same bill the `electricity` leaves price, divided by what it was for
    # rather than by what was bought, so the two cuts have to land on the same
    # number. A job that swallowed another's megawatt-hours would still close on
    # the bill, which is what the megawatt-hour check above is separately for.
    electricity_bill = home_cost + destination_cost
    job_total = sum(jobs.values())
    if abs(job_total - electricity_bill) > max(1.0, 1e-9 * abs(electricity_bill)):
        raise ValueError(
            f"the electricity jobs come to {job_total:,.0f} EUR/yr against an "
            f"electricity bill of {electricity_bill:,.0f} EUR/yr. The jobs divide the "
            f"bill by the megawatt-hours each drew, so they only close while every "
            f"drawing link is in REDUCTION_LINKS or is the furnace, the "
            f"electrolyser or the briquetting press "
            f"(common/_report_schema.py names the lists)."
        )
    fields.update({f"cost_electricity_{job}_eur_per_t_steel": value / steel_t
                   for job, value in jobs.items()})

    # -- ironmaking's share of the origin's electricity, per tonne of iron. Every
    # MWh at the system's average cost, as the jobs above are priced, so the share
    # is the ironmaking steps' draw over everything drawn at the origin — the
    # losses go with it in proportion. Ironmaking stops at the DRI: the press and
    # the furnace after it are steps of their own, with their own shares. On an
    # export route the furnace melts abroad and draws nothing here.
    iron_mwh = reduction_mwh + electrolyser_mwh
    drawn_at_origin = iron_mwh + briquetting_mwh + melt_mwh
    iron_share = iron_mwh / drawn_at_origin if drawn_at_origin > 0 else 0.0
    # The rest of the losses: the press's and the furnace's, at the same rate.
    fields["cost_electricity_losses_excl_ironmaking_eur_per_t_steel"] = (
        losses_mwh * (1.0 - iron_share) * home_rate / steel_t)
    iron_t = _iron_produced_t(n) * annual_scale
    if iron_t > 0:
        per_t_iron = {leaf: leaves[leaf] * iron_share / iron_t for leaf in ORIGIN_ELECTRICITY_LEAVES}
        fields["cost_electricity_eur_per_t_iron"] = sum(per_t_iron.values())
        fields.update({f"cost_electricity_{leaf}_eur_per_t_iron": value
                       for leaf, value in per_t_iron.items()})
        fields.update({f"cost_electricity_{name}_eur_per_t_iron": sum(per_t_iron[leaf] for leaf in parts)
                       for name, parts in LEAF_SUBTOTALS.items()
                       if all(leaf in per_t_iron for leaf in parts)})
        # And by job: each ironmaking job's MWh at the average rate, the losses
        # at ironmaking's share of them, so the three close on the same total.
        iron_jobs = {
            "reduction": reduction_mwh * home_rate,
            "electrolyser": electrolyser_mwh * home_rate,
            "losses": losses_mwh * iron_share * home_rate,
        }
        assert set(iron_jobs) == set(IRON_ELECTRICITY_JOBS)
        fields.update({f"cost_electricity_{job}_eur_per_t_iron": value / iron_t
                       for job, value in iron_jobs.items()})
        # The press beside them, per tonne of the DRI it pressed — its own draw at
        # the average rate, as its per-tonne-of-steel job is, outside the total.
        fields["cost_electricity_briquetting_eur_per_t_iron"] = briquetting_mwh * home_rate / iron_t
        # The hydrogen's own costs per tonne of iron: all of them, since all the
        # hydrogen goes into ironmaking. The total, which also needs the
        # electricity at the LCOH's rate, is written beside the LCOH.
        electrolyser = {part: leaves[f"electrolyser_{part}"] for part in ("capex", "fom", "water")}
        fields["cost_electrolyser_eur_per_t_iron"] = sum(electrolyser.values()) / iron_t
        fields.update({f"cost_electrolyser_{part}_eur_per_t_iron": value / iron_t
                       for part, value in electrolyser.items()})
        fields["cost_h2_buffer_eur_per_t_iron"] = leaves["h2_buffer"] / iron_t

        # -- the levelised cost of the iron at the plant gate: every yearly euro
        # inside a line round the ironmaking asset, capital already annualised at
        # its own WACC and financing period, over the iron the shaft or cells made. The
        # electricity is the iron's share above, so the electrolyser's power is
        # counted there and not again with the hydrogen. A store goes with what
        # it holds: the iron's into the iron, the briquettes' into the briquettes.
        store_holds = n.stores.at["iron_store", "bus"] if "iron_store" in n.stores.index else None
        iron_parts = {
            "ore": leaves["ore"],
            "ironmaking_plant_capex": leaves["ironmaking_plant_capex"],
            "ironmaking_plant_fom": leaves["ironmaking_plant_fom"],
            "gas_purchase": leaves["gas_purchase"],
            "gas_carbon": leaves["gas_carbon"],
            "electrolyser": sum(electrolyser.values()),
            "h2_buffer": leaves["h2_buffer"],
            "electricity": sum(leaves[leaf] for leaf in ORIGIN_ELECTRICITY_LEAVES) * iron_share,
            "iron_store": leaves["iron_or_hbi_store"] if store_holds == "iron" else 0.0,
        }
        iron_cost = sum(iron_parts.values())
        fields["lcoi_eur_per_t_iron"] = iron_cost / iron_t
        # The parts the breakdown adds; the electrolyser, buffer and electricity
        # rows are already written above.
        for part in ("ore", "ironmaking_plant_capex", "ironmaking_plant_fom",
                     "gas_purchase", "gas_carbon", "iron_store"):
            fields[f"cost_{part}_eur_per_t_iron"] = iron_parts[part] / iron_t
        fields["cost_ironmaking_plant_eur_per_t_iron"] = (
            iron_parts["ironmaking_plant_capex"] + iron_parts["ironmaking_plant_fom"]) / iron_t
        # The same iron per tonne of steel, and the two parts of it the steel's
        # breakdown does not already carry.
        fields["cost_ironmaking_eur_per_t_steel"] = iron_cost / steel_t
        fields["cost_electricity_ironmaking_eur_per_t_steel"] = iron_parts["electricity"] / steel_t
        fields["cost_ironmaking_store_eur_per_t_steel"] = iron_parts["iron_store"] / steel_t

        # -- and of the briquettes: the iron, the press with its own electricity
        # and its share of the losses, and the stockpile the briquettes wait in,
        # over the briquettes — so the fines the press screens out are paid for
        # by the tonnes that are left.
        if "briquetting" in n.links.index:
            hbi_t = float(-n.links_t.p1["briquetting"].sum()) * annual_scale
            press_share = briquetting_mwh / drawn_at_origin if drawn_at_origin > 0 else 0.0
            hbi_parts = {
                "ironmaking": iron_cost,
                "briquetting_plant_capex": leaves["briquetting_plant_capex"],
                "briquetting_plant_fom": leaves["briquetting_plant_fom"],
                "electricity_briquetting": (briquetting_mwh + losses_mwh * press_share) * home_rate,
                "iron_or_hbi_store": (leaves["iron_or_hbi_store"]
                                      if store_holds != "iron" and store_holds is not None else 0.0),
            }
            if hbi_t > 0:
                fields["lcohbi_eur_per_t_hbi"] = sum(hbi_parts.values()) / hbi_t
                # Its parts: the iron whole, and what briquetting adds to it.
                fields.update({f"cost_{part}_eur_per_t_hbi": value / hbi_t
                               for part, value in hbi_parts.items()})
                fields["cost_briquetting_plant_eur_per_t_hbi"] = (
                    hbi_parts["briquetting_plant_capex"] + hbi_parts["briquetting_plant_fom"]) / hbi_t
                # The same briquettes per tonne of steel.
                fields["cost_hbi_eur_per_t_steel"] = sum(hbi_parts.values()) / steel_t
                fields["cost_electricity_briquetting_incl_losses_eur_per_t_steel"] = (
                    hbi_parts["electricity_briquetting"] / steel_t)

        # -- and the iron where the furnace stands: what leaves the plant gate —
        # the briquettes where the route presses its DRI, the iron otherwise —
        # plus the freight that carries it, over the tonnes that arrive. A
        # home-made route's furnace stands at the gate and ships nothing before
        # it melts, so there this is the gate's own cost; freight on its steel,
        # after the furnace, is not part of it.
        pressed = "briquetting" in n.links.index
        gate_cost = sum(hbi_parts.values()) if pressed else iron_cost
        gate_t = (float(-n.links_t.p1["briquetting"].sum()) * annual_scale) if pressed else iron_t
        shipped = "iron_transport" in n.links.index
        freight = leaves["transport"] if shipped else 0.0
        arrived_t = (float(-n.links_t.p1["iron_transport"].sum()) * annual_scale) if shipped else gate_t
        if arrived_t > 0:
            fields["lcoi_delivered_eur_per_t_iron_or_hbi"] = (gate_cost + freight) / arrived_t
            fields["cost_plant_gate_eur_per_t_iron_or_hbi"] = gate_cost / arrived_t
            fields["cost_transport_eur_per_t_iron_or_hbi"] = freight / arrived_t

    # The same capital/upkeep split on the carriers, over each carrier's own
    # denominator so the parts stack to the reported part they divide.
    generation_mwh = electricity["generation_mwh"]
    if generation_mwh > 0:
        for part in ("capex", "fom"):
            fields[f"lcoe_res_{part}_eur_per_mwh"] = sum(
                leaves[f"res_{field_stem(tech)}_{part}"] for tech in RES_TECHS
            ) / generation_mwh
    for part in ("capex", "fom", "water"):
        fields[f"cost_electrolyser_{part}_meur"] = leaves[f"electrolyser_{part}"] / 1e6
    h2_kg = _h2_produced_kg(n) if "electrolyser" in n.links.index else 0.0
    if h2_kg > 0:
        for part in ("capex", "fom", "water"):
            fields[f"lcoh_electrolyser_{part}_eur_per_kg"] = leaves[f"electrolyser_{part}"] / h2_kg

    # -- what a tonne of steel took, measured off the run
    fields["el_eaf_mwh_per_t_steel"] = draws.get("eaf", 0.0) / steel_t
    fields["el_reduction_mwh_per_t_steel"] = reduction_mwh / steel_t
    fields["el_electrolyser_mwh_per_t_steel"] = draws.get("electrolyser", 0.0) / steel_t
    fields["gas_mwh_per_t_steel"] = gas_mwh / steel_t
    if "electrolyser" in n.links.index:
        fields["h2_produced_kg_per_t_steel"] = _h2_produced_kg(n) / steel_t
    if "battery" in n.stores.index and "battery_charger" in n.links.index:
        power_mw = float(n.links.at["battery_charger", "p_nom_opt"])
        energy_mwh = float(n.stores.at["battery", "e_nom_opt"])
        if power_mw > 0:
            fields["battery_duration_hours"] = energy_mwh / power_mw
        if energy_mwh > 0:
            fields["max_battery_c_rate"] = power_mw / energy_mwh

    # -- the inputs behind the split, so a cost can be checked against them
    for link in PROCESS_LINKS:
        fields[f"annuity_factor_{field_stem(link)}"] = annuity_factor(
            wacc_of(link), assumptions[link]["financing_period"]
        )
    return fields


def _res_energy(n: pypsa.Network, hours_per_year: float) -> dict[str, float]:
    """What each renewable delivered in a year, and what it was switched off for, GWh.

    Summed over every generator of the tech — a candidate site or a panel
    orientation is a generator of its own, named after the tech — so the pair
    describes the tech whatever the siting. Generated is the denominator of
    `lcoe_{tech}_eur_per_mwh_{tech}`; curtailed is what the built capacity
    could have produced on top of it.
    """
    available = n.get_switchable_as_dense("Generator", "p_max_pu") * n.generators.p_nom_opt
    annual_scale = hours_per_year / len(n.snapshots)
    built = n.generators.index[
        n.generators.p_nom_extendable
        & ~n.generators.index.isin(("grid_import", "gas_supply", "destination_supply"))
    ]
    fields = {}
    for tech in RES_TECHS:
        idx = [g for g in built if str(g).startswith(tech)]
        generated = float(n.generators_t.p[idx].sum().sum()) * annual_scale if idx else 0.0
        potential = float(available[idx].sum().sum()) * annual_scale if idx else 0.0
        fields[f"{field_stem(tech)}_generated_gwh"] = generated / 1e3
        # Clipped at zero: the solver's tolerance can put dispatch a hair above
        # what was available, which is not negative curtailment.
        fields[f"{field_stem(tech)}_curtailed_gwh"] = max(potential - generated, 0.0) / 1e3
    return fields


def _iron_produced_t(n: pypsa.Network) -> float:
    """Tonnes of iron the ironmaking step put out over the snapshots.

    What leaves the shaft or the cells, on every route: DRI, liquid iron or
    plates. A route that briquettes its DRI presses it afterwards and loses a
    little to screening; that is `hbi_produced_mt`, not this. Not annualised.
    """
    return float(sum(-n.links_t.p1[link].sum() for link in ORE_LINKS if link in n.links.index))


def _capacity_fee_share(n: pypsa.Network, generator: str, assumptions: dict, wacc: float) -> float:
    """The yearly capacity fee's share of a grid connection's yearly cost per MW.

    A connection's `capital_cost` is its annuitised capex plus the fee per MW and
    year, so the share carries over to whatever size the solve built. At the
    assumptions' rates, or a national run's tariff regime's (`_connection_rates`).
    """
    annual_capex, yearly_fee = _connection_rates(n, generator, assumptions, wacc)
    return yearly_fee / (annual_capex + yearly_fee) if (annual_capex + yearly_fee) else 0.0


def _fee_eur_per_mwh(n: pypsa.Network, generator: str, grid_cfg: dict) -> float:
    """The €/MWh a connection's imports paid on top of the market price, on average.

    The assumptions' volumetric fee, or on a national run the hourly fee column
    and the regime's own rate (the fixed €/yr is not per MWh and not in it).
    """
    bill = _national_bill(n, generator)
    if bill is None:
        return float(grid_cfg["fee_eur_per_mwh"])
    return float(bill["hourly_fee_eur_per_mwh"]) + float(bill["energy_eur_per_mwh"])


def _store_discharged(n: pypsa.Network, store: str, hours_per_year: float) -> float:
    """What a lossless, cyclic store gave back to its bus in a year, in its own unit.

    A Store's p is positive when it feeds its bus, so the positive hours are its
    discharge; it ends the year where it began, so the same again went in.
    """
    discharge = n.stores_t.p[store].clip(lower=0.0)
    return float(discharge.sum()) * hours_per_year / len(n.snapshots)


def _h2_buffer_discharged_mwh(n: pypsa.Network, hours_per_year: float) -> float:
    """Hydrogen the buffer gave back to the hydrogen bus in a year, MWh LHV."""
    return _store_discharged(n, "h2_buffer", hours_per_year)


def _battery_discharged_mwh(n: pypsa.Network, hours_per_year: float) -> float:
    """What the battery gave back to the plant in a year, MWh, after the discharge loss.

    The discharger's output side, so a MWh lost on the way out is not counted as
    delivered. The denominator of `lcoe_storage_eur_per_mwh_discharged`.
    """
    drawn = float(n.links_t.p0["battery_discharger"].sum())
    return drawn * float(n.links.at["battery_discharger", "efficiency"]) * hours_per_year / len(n.snapshots)


def extract_summary(
    n: pypsa.Network, scenario_name: str, run: dict, assumptions: dict,
    transport_legs: dict | None = None, grid_mix: pd.DataFrame | None = None,
    destination_mix: pd.DataFrame | None = None,
) -> dict:
    """Key sizing, cost and emission metrics as a flat dict (one row of the CSV).

    `run` identifies the row — origin, destination, route, date range and the input variants —
    and leads the columns, so what a number describes reads before the number.

    The headline is the levelised cost of steel (LCOS) over the flat steel
    load; hydrogen's output and cost are reported wherever an electrolyser runs.

    `transport_legs` and `grid_mix` are the run's own freight legs and the
    generation mix behind its imports; both only feed the emission fields, and
    both may be absent — a route that ships nothing has no legs, and a grid
    series solved on `dayahead` has no mix. `destination_mix` is the same thing
    for the market an `-export` route melts in, and is absent for every route
    that melts its iron at home.
    """
    breakdown = _cost_breakdown(n)
    hours_per_year = mean_year_hours(n.snapshots)
    summary = {
        "scenario": scenario_name,
        **run,
        "total_annual_cost_meur": sum(breakdown.values()) / 1e6,
    }
    # How each side's electricity was charged, and the regime each nationally
    # charged connection was billed under (see `_national_bill`). A network
    # solved before the sides were told apart says so for the run as a whole,
    # and one solved before national charges existed was proxy.
    charged_as = (n.meta.get("national_charges") or {}).get("charged_as") or {}
    for side in ("origin", "destination"):
        summary[f"{side}_electricity_charges"] = charged_as.get(side, n.meta.get("electricity_charges", "proxy"))
    for generator, prefix in (("grid_import", "grid"), ("destination_supply", "destination_grid")):
        bill = _national_bill(n, generator)
        if bill is not None:
            summary[f"{prefix}_tariff_regime"] = bill["regime"]
            summary[f"{prefix}_utilisation_hours"] = bill["utilisation_hours"]
    # Per-group annual cost columns, zeros written out: they stack to the total,
    # so a group this route has no component for contributed nothing — which is
    # a result, not a gap. plot_lcos_bars stacks these.
    for group, value in breakdown.items():
        summary[f"cost_{group}_meur"] = value / 1e6
    # And the same money in the seven parents of the €/t steel stack.
    for parent in LEAF_PARENTS:
        summary[f"cost_{parent}_meur"] = sum(
            value for group, value in breakdown.items() if COST_GROUP_PARENT[group] == parent
        ) / 1e6

    total_annual_cost = sum(breakdown.values())

    steel_t_per_h = float(n.loads.at["steel_load", "p_set"])
    steel_t_per_year = steel_t_per_h * hours_per_year
    summary["lcos_eur_per_t_steel"] = total_annual_cost / steel_t_per_year
    summary["steel_produced_mt"] = steel_t_per_year / 1e6
    # The iron the ironmaking step made, and on a route that briquettes it what
    # the press made of that, a little less for the fines it screens out.
    summary["iron_produced_mt"] = _iron_produced_t(n) * hours_per_year / len(n.snapshots) / 1e6
    if "briquetting" in n.links.index:
        summary["hbi_produced_mt"] = (float(-n.links_t.p1["briquetting"].sum())
                                      * hours_per_year / len(n.snapshots) / 1e6)

    if "electrolyser" in n.links.index:
        summary["h2_produced_kt"] = _h2_produced_kg(n) / 1e6

    # Levelised cost of the underlying energy carriers, €/MWh, so LCOS can be read
    # against the electricity and hydrogen that drive it.
    #   LCOE = electricity-system cost (renewables + battery + grid + transmission
    #          + the destination furnace's own power on an export route) per MWh of
    #          electricity generated (renewable dispatch + grid import + that same
    #          destination supply). Route-wide: every megawatt-hour the route draws
    #          is in the denominator, so every one of them has to be paid for in the
    #          numerator: `elec_gens` picks up the destination supply, so `elec_cost`
    #          carries `destination_electricity` alongside it. Numerator and denominator
    #          cover the same generators, or an export route reads cheaper than its
    #          domestic twin by the MWh nobody was charged for.
    # LCOH is further down, after the electricity bill is divided by job.
    annual_scale = hours_per_year / len(n.snapshots)
    elec_gens = [g for g in n.generators.index if g != "gas_supply"]
    elec_mwh = (float(n.generators_t.p[elec_gens].sum().sum()) * annual_scale) if elec_gens else 0.0
    elec_cost = sum(breakdown[k]
                    for k in ("res", "battery", "grid", "transmission", "destination_electricity",
                              "consumption_charges", "destination_consumption_charges"))
    lcoe = elec_cost / elec_mwh if elec_mwh > 0 and elec_cost > 0 else float("nan")
    if lcoe == lcoe:  # not NaN
        summary["lcoe_eur_per_mwh"] = lcoe

    # LCOE decomposition, €/MWh over the same electricity denominator so the parts
    # sum back to LCOE: renewables split by tech, grid split into connection
    # (capacity capital) vs energy (imports). Plus the average grid import price.
    if lcoe == lcoe and elec_mwh > 0:
        res_idx = n.generators.index[
            n.generators.p_nom_extendable & ~n.generators.index.isin(("grid_import", "gas_supply"))
        ]

        def _res_cost(prefix: str) -> float:
            idx = [g for g in res_idx if str(g).startswith(prefix)]
            return float((n.generators.loc[idx, "capital_cost"] * n.generators.loc[idx, "p_nom_opt"]).sum())

        def _res_mwh(prefix: str) -> float:
            idx = [g for g in res_idx if str(g).startswith(prefix)]
            return float(n.generators_t.p[idx].sum().sum()) * annual_scale if idx else 0.0

        grid_conn = grid_energy = grid_mwh = 0.0
        if "grid_import" in n.generators.index:
            gi = n.generators.loc[["grid_import"]]
            if bool(gi.at["grid_import", "p_nom_extendable"]):
                grid_conn = float(gi.at["grid_import", "capital_cost"] * gi.at["grid_import", "p_nom_opt"])
            grid_energy = _marginal_costs(gi, n.generators_t.p, n.generators_t.marginal_cost) * annual_scale
            # A national run's fixed €/yr is billed with the energy, the
            # connection's fixed sum with the connection, so the parts close on
            # the `grid` group.
            fixed, lump_sum, contracted = _outside_network(n, "grid_import")
            grid_conn += lump_sum + contracted
            grid_energy += fixed
            grid_mwh = float(n.generators_t.p["grid_import"].sum()) * annual_scale
        # A connection built from its parts: its grid line, transformers and couplers.
        grid_physical = _physical_connection(n, "origin")["grid"]
        grid_conn += grid_physical

        components = {
            **{f"lcoe_{field_stem(tech)}": _res_cost(tech) for tech in RES_TECHS},
            "lcoe_storage": breakdown["battery"],
            "lcoe_grid_connection": grid_conn,
            "lcoe_grid_energy": grid_energy,
            "lcoe_transmission": breakdown["transmission"],
            # Zero on a domestic route, which builds no destination supply. It is a
            # part like the others so the decomposition still closes on LCOE.
            "lcoe_destination_electricity": breakdown["destination_electricity"],
            # A national run's charges on consumption, both sides, over the same
            # MWh: negative where a subsidy. Zero on a proxy run.
            "lcoe_consumption_charges": (breakdown["consumption_charges"]
                                         + breakdown["destination_consumption_charges"]),
        }
        res_total = sum(components[f"lcoe_{field_stem(tech)}"] for tech in RES_TECHS)
        summary["lcoe_renewables_eur_per_mwh"] = res_total / elec_mwh
        for key, cost in components.items():
            summary[f"{key}_eur_per_mwh"] = cost / elec_mwh

        # Per-technology LCOE (€/MWh over that tech's own generation, not the
        # system total) — a fair unit cost for the renewable itself, distinct from
        # its lcoe_<tech> contribution to the system LCOE above.
        for tech in RES_TECHS:
            cost, mwh = _res_cost(tech), _res_mwh(tech)
            if cost > 0 and mwh > 0:
                summary[f"lcoe_{field_stem(tech)}_eur_per_mwh_{field_stem(tech)}"] = cost / mwh

        # Blended renewable own LCOE (over renewable generation only) — the
        # generation-weighted mean of the per-tech own LCOEs, so it sits between
        # them. Distinct from lcoe_renewables (contribution over all electricity,
        # which grid imports drag below the per-tech figures).
        res_mwh = sum(_res_mwh(tech) for tech in RES_TECHS)
        if res_total > 0 and res_mwh > 0:
            summary["lcoe_renewables_eur_per_mwh_renewables"] = res_total / res_mwh

        # Capacity factors (annual generation / nameplate × hours per year) for the renewables
        # and the grid connection, surfaced next to the built capacities.
        def _res_cap(prefix: str) -> float:
            idx = [g for g in res_idx if str(g).startswith(prefix)]
            return float(n.generators.loc[idx, "p_nom_opt"].sum()) if idx else 0.0

        for tech in RES_TECHS:
            cap = _res_cap(tech)
            if cap > 0:
                summary[f"cf_{field_stem(tech)}"] = _res_mwh(tech) / (cap * hours_per_year)
        if grid_mwh > 0:
            grid_p_nom = float(n.generators.at["grid_import", "p_nom_opt"])
            if grid_p_nom > 0:
                summary["cf_grid_connection"] = grid_mwh / (grid_p_nom * hours_per_year)

        # Split the average priced grid energy into the day-ahead market price and
        # the constant volumetric fee, and levelise the connection capex over the
        # same imported-MWh denominator — so all three are €/MWh *imported* and add
        # up to the all-in delivered electricity price (not mixed bases).
        if grid_mwh > 0:
            if grid_energy > 0:
                fee = _fee_eur_per_mwh(n, "grid_import", assumptions["grid"])
                summary["grid_price_eur_per_mwh"] = max(grid_energy / grid_mwh - fee, 0.0)
                summary["grid_fee_eur_per_mwh"] = fee
            if grid_conn > 0:
                summary["grid_connection_eur_per_mwh_imported"] = grid_conn / grid_mwh
                # Its two halves, as the cost leaves split it: the capital and the
                # capacity fee per MW and year. The parts it was built from are
                # capital alone.
                share = _capacity_fee_share(n, "grid_import", assumptions,
                                            assumptions["finance"]["origin_wacc"])
                charged = grid_conn - grid_physical
                summary["grid_connection_capex_eur_per_mwh_imported"] = (
                    (charged * (1 - share) + grid_physical) / grid_mwh)
                summary["grid_capacity_fee_eur_per_mwh_imported"] = charged * share / grid_mwh

    # What the destination furnace paid for its power, market price only and on
    # the same footing as `grid_price_eur_per_mwh`: its bill over the MWh it
    # drew, less the volumetric fee. Draw-weighted rather than the year's mean,
    # because the furnace picks its hours — which is the whole reason its series
    # is hourly. Not floored at zero: a furnace that ran in the hours the price
    # was negative really was paid to melt, and rounding that up to nothing
    # would report a bill it never had.
    if "destination_supply" in n.generators.index:
        destination_mwh = float(n.generators_t.p["destination_supply"].sum())
        if destination_mwh > 0:
            destination_energy = _marginal_costs(
                n.generators.loc[["destination_supply"]],
                n.generators_t.p, n.generators_t.marginal_cost,
            )
            fee = _fee_eur_per_mwh(n, "destination_supply", assumptions["grid"])
            summary["destination_grid_price_eur_per_mwh"] = destination_energy / destination_mwh - fee
            summary["destination_grid_fee_eur_per_mwh"] = fee
            # The connection's capital and capacity fee over the same MWh, which
            # were drawn over the run and are put on a year to meet a yearly cost.
            connection = (float(n.generators.at["destination_supply", "capital_cost"]
                                * n.generators.at["destination_supply", "p_nom_opt"])
                          if bool(n.generators.at["destination_supply", "p_nom_extendable"]) else 0.0)
            # And where built from its parts, its grid line, transformers and
            # couplers, which are capital alone.
            physical = sum(_physical_connection(n, "destination").values())
            summary["destination_grid_connection_eur_per_mwh_imported"] = (
                (connection + physical) / (destination_mwh * annual_scale))
            share = _capacity_fee_share(n, "destination_supply", assumptions,
                                        assumptions["finance"]["destination_wacc"])
            summary["destination_grid_connection_capex_eur_per_mwh_imported"] = (
                (connection * (1 - share) + physical) / (destination_mwh * annual_scale))
            summary["destination_grid_capacity_fee_eur_per_mwh_imported"] = (
                connection * share / (destination_mwh * annual_scale))
            summary["destination_grid_total_eur_per_mwh_imported"] = (
                summary["destination_grid_price_eur_per_mwh"] + fee
                + summary["destination_grid_connection_eur_per_mwh_imported"])


    # Steel-route process links: capacity in output units (t/h of iron or
    # steel — p_nom is input-side, so scale by the link efficiency) plus
    # utilisation, which shows how far each step actually load-follows.
    # The route's one ironmaking step — whichever of the shafts or cells it built —
    # at full utilisation for a year. Not what it made: that is this times its
    # utilisation.
    summary["ironmaking_capacity_mt_opt"] = sum(
        n.links.at[link, "p_nom_opt"] * n.links.at[link, "efficiency"]
        for link in ORE_LINKS if link in n.links.index
    ) * hours_per_year / 1e6
    if "eaf" in n.links.index:
        summary["steelmaking_capacity_mt_opt"] = (
            n.links.at["eaf", "p_nom_opt"] * n.links.at["eaf", "efficiency"] * hours_per_year / 1e6)
    for link in PROCESS_LINKS:
        if link not in n.links.index:
            continue
        p_nom = n.links.at[link, "p_nom_opt"]
        utilization = float(n.links_t.p0[link].mean() / p_nom) if p_nom > 0 else float("nan")
        if link in ORE_LINKS:
            # One row for the route's ironmaking step, like its capacity.
            summary["ironmaking_utilization"] = utilization
        elif link == "eaf":
            summary["steelmaking_utilization"] = utilization
        else:
            summary[f"{field_stem(link)}_capacity_mt_opt"] = (
                p_nom * n.links.at[link, "efficiency"] * hours_per_year / 1e6)
            summary[f"{field_stem(link)}_utilization"] = utilization

    if "gas_supply" in n.generators.index:
        gas_mwh = float(n.generators_t.p["gas_supply"].sum()) * (hours_per_year / len(n.snapshots))
        summary["gas_consumed_gwh_lhv"] = gas_mwh / 1e3
        summary["gas_peak_draw_gw"] = float(n.generators_t.p["gas_supply"].max()) / 1e3
    # How much of the iron came from the H2 shaft (production share, not capacity
    # share). Emitted for any DRI route so a pure H2-DRI reads 1.0 and a pure
    # NG-DRI 0.0 — not a missing value that downstream would coerce to 0.
    # On mix-dri-eaf the split happens on the reductant bus, one shaft
    # upstream; on the single-fuel routes it is the shafts themselves.
    h2_link, ng_link = (("reductant-h2", "reductant-ng")
                        if "mix-dri" in n.links.index else ("h2-dri", "ng-dri"))
    if h2_link in n.links.index or ng_link in n.links.index:
        from_h2 = -float(n.links_t.p1[h2_link].sum()) if h2_link in n.links.index else 0.0
        from_ng = -float(n.links_t.p1[ng_link].sum()) if ng_link in n.links.index else 0.0
        total = from_h2 + from_ng
        summary["reductant_h2_share"] = from_h2 / total if total else float("nan")
        # The same split on what went in rather than what it reduced: each link's
        # input side is the fuel itself, MWh LHV of hydrogen or of gas.
        h2_fed = float(n.links_t.p0[h2_link].sum()) if h2_link in n.links.index else 0.0
        ng_fed = float(n.links_t.p0[ng_link].sum()) if ng_link in n.links.index else 0.0
        fed = h2_fed + ng_fed
        summary["reductant_h2_share_energy"] = h2_fed / fed if fed > 0 else float("nan")

    if "iron_store" in n.stores.index:
        store_t = n.stores.at["iron_store", "e_nom_opt"]
        summary["iron_or_hbi_store_kt"] = store_t / 1e3
        # Hours of steel the stockpile could keep the furnace making: what it holds
        # over what the furnace draws an hour, which is more than a tonne of iron
        # or briquettes per tonne of steel. The furnace's efficiency is steel per
        # tonne charged, so its reciprocal is the charge per tonne of steel.
        charge_t_per_t_steel = 1.0 / float(n.links.at["eaf", "efficiency"])
        summary["iron_or_hbi_store_duration_hours_steel"] = store_t / (steel_t_per_h * charge_t_per_t_steel)
        # What went through it, and how much of what the route made that was: the
        # briquettes where it holds them, the iron otherwise.
        discharged_t = _store_discharged(n, "iron_store", hours_per_year)
        summary["iron_or_hbi_store_discharged_kt"] = discharged_t / 1e3
        if store_t > 0:
            summary["iron_or_hbi_store_cycles_per_year"] = discharged_t / store_t
        made_t = (float(-n.links_t.p1["briquetting"].sum()) if "briquetting" in n.links.index
                  else _iron_produced_t(n)) * hours_per_year / len(n.snapshots)
        if made_t > 0:
            summary["iron_or_hbi_store_share_pct"] = discharged_t * 100.0 / made_t

    annual = hours_per_year / len(n.snapshots)
    for link, field in (("iron_transport", "iron_or_hbi_shipped_kt"),
                        ("steel_transport", "steel_shipped_kt")):
        if link in n.links.index:
            summary[field] = float(n.links_t.p0[link].sum()) * annual / 1e3
            # The distance behind the freight bill, so the report carries it
            # rather than the reader going back to the assumptions.
            summary["transport_km"] = float(n.links.at[link, "length"])

    if "steel_store" in n.stores.index:
        store_t = n.stores.at["steel_store", "e_nom_opt"]
        summary["steel_store_kt"] = store_t / 1e3
        summary["steel_store_duration_hours_steel"] = store_t / steel_t_per_h
        discharged_t = _store_discharged(n, "steel_store", hours_per_year)
        summary["steel_store_discharged_kt"] = discharged_t / 1e3
        if store_t > 0:
            summary["steel_store_cycles_per_year"] = discharged_t / store_t
        if steel_t_per_year > 0:
            summary["steel_store_share_pct"] = discharged_t * 100.0 / steel_t_per_year

    # Not the gas supply: it is free to size, so the solve's rating for it is any
    # number at or above its peak draw, which `gas_peak_draw_gw` reports instead.
    for gen in n.generators.index[n.generators.p_nom_extendable]:
        if gen != "gas_supply":
            # The destination's connection reports beside the origin's under its
            # name, not the network's (`destination_supply`).
            stem = "destination_grid_import" if gen == "destination_supply" else field_stem(gen)
            summary[f"{stem}_gw_opt"] = n.generators.at[gen, "p_nom_opt"] / 1e3

    summary.update(_res_energy(n, hours_per_year))
    if "grid_import" in n.generators.index:
        summary["grid_imported_gwh"] = (float(n.generators_t.p["grid_import"].sum())
                                        * hours_per_year / len(n.snapshots) / 1e3)

    if "battery" in n.stores.index:
        # Power is the shared inverter rating, energy is the store — now two
        # separate answers from the solve rather than one and a fixed ratio.
        summary["battery_gw"] = n.links.at["battery_charger", "p_nom_opt"] / 1e3
        summary["battery_mwh"] = n.stores.at["battery", "e_nom_opt"]
        discharged_mwh = _battery_discharged_mwh(n, hours_per_year)
        summary["battery_discharged_gwh"] = discharged_mwh / 1e3
        if summary["battery_mwh"] > 0:
            summary["battery_cycles_per_year"] = discharged_mwh / summary["battery_mwh"]
        if discharged_mwh > 0 and breakdown["battery"] > 0:
            summary["lcoe_storage_eur_per_mwh_discharged"] = breakdown["battery"] / discharged_mwh

    if "h2_buffer" in n.stores.index:
        buffer_mwh = n.stores.at["h2_buffer", "e_nom_opt"]
        summary["h2_buffer_gwh"] = buffer_mwh / 1e3
        summary["h2_buffer_kt"] = buffer_mwh * 1000.0 / H2_LHV_KWH_PER_KG / 1e6
        # Additionally as hours of the shaft's mean H₂ draw: what the H2 shaft
        # takes, or on the blend shaft what its hydrogen feed takes.
        h2_demand_mw = sum(float(n.links_t.p0[link].mean())
                           for link in ("h2-dri", "reductant-h2") if link in n.links.index)
        summary["h2_buffer_duration_hours"] = (
            buffer_mwh / h2_demand_mw if buffer_mwh > 0 and h2_demand_mw > 0 else float("nan")
        )
        discharged_mwh = _h2_buffer_discharged_mwh(n, hours_per_year)
        discharged_kg = discharged_mwh * 1000.0 / H2_LHV_KWH_PER_KG
        summary["h2_buffer_discharged_kt"] = discharged_kg / 1e6
        if buffer_mwh > 0:
            summary["h2_buffer_cycles_per_year"] = discharged_mwh / buffer_mwh
        if "electrolyser" in n.links.index and _h2_produced_kg(n) > 0:
            summary["h2_buffer_share_pct"] = discharged_kg * 100.0 / _h2_produced_kg(n)

    if "electrolyser" in n.links.index:
        el_cap = n.links.at["electrolyser", "p_nom_opt"]
        summary["electrolyser_gw"] = el_cap / 1e3
        if el_cap > 0 and "electrolyser" in n.links_t.p0.columns:
            summary["electrolyser_utilization"] = float(
                n.links_t.p0["electrolyser"].mean() / el_cap
            )
        else:
            summary["electrolyser_utilization"] = float("nan")

    # Multi-site only: one column per line from a RES site, its capacity and
    # length, and per-tech built capacity summed across candidate sites. What
    # the lines cost is `cost_transmission_meur`, with the other cost groups.
    for link in n.links.index[n.links.carrier == LINE_CARRIER]:
        summary[f"{field_stem(link)}_gw_opt"] = n.links.at[link, "p_nom_opt"] / 1e3
        summary[f"{field_stem(link)}_km"] = float(n.links.at[link, "length"])
    summary.update(_connection_units(n))

    # A run offered several candidate sites names a generator per site, so no
    # single `{tech}_gw_opt` says what that tech built and the total is reported
    # beside them. Only the sited techs: a grid connection and a gas supply are
    # one generator whatever the siting, and on an export route the destination's
    # supply carries the same `AC` carrier as the home connection — summing those
    # two adds a connection in one country to a connection in another.
    extendable = n.generators[n.generators.p_nom_extendable]
    sited = extendable[extendable["carrier"].isin(RES_TECHS)]
    multi_site = len(sited) > sited["carrier"].nunique()
    if multi_site:
        for carrier, at_sites in sited.groupby("carrier"):
            summary[f"{field_stem(carrier)}_total_gw_opt"] = (
                at_sites["p_nom_opt"].sum() / 1e3
            )

    # Emissions, on EMISSION_FACTOR_BASIS. Reported in kg so the
    # report's two decimals still say something about a clean route.
    emitted = _emissions_breakdown(
        n, assumptions["emissions"],
        run["origin"], transport_legs, grid_mix,
        run["destination"], destination_mix,
    )
    # The breakdown charges each link; the report charges each step, every shaft
    # or cell and the preheat being one `reduction`.
    emissions = {}
    for link, value in emitted["by_step"].items():
        step = emission_step(link)
        emissions[step] = emissions.get(step, 0.0) + value
    electricity_mwh = emitted["electricity_mwh"]
    sources = emitted["sources"]
    summary["emissions_basis"] = EMISSION_FACTORS_NAME
    if emitted["unavailable"]:
        summary["emissions_unavailable_reason"] = emitted["unavailable"]
    emissions_t = sources["electricity"] + sources["gas"]
    freight_by_leg = emitted["freight_by_leg"]
    summary["emissions_energy_mt_co2_per_year"] = emissions_t / 1e6
    summary["emissions_scope2_electricity_mt_co2_per_year"] = sources["electricity"] / 1e6
    summary["emissions_scope1_gas_mt_co2_per_year"] = sources["gas"] / 1e6
    summary["emissions_freight_kt_co2e_per_year"] = sum(freight_by_leg.values()) / 1e3

    # Per tonne of steel, and each step's share of it. The steps stack to the
    # scope 2 row and the gas is the scope 1 row, so a step this route has none
    # of reads 0 rather than blank. The
    # freight sits beside them rather than in them: it is what delivering the
    # tonne added, and no total above counts it.
    summary["emissions_energy_t_co2_per_t_steel"] = emissions_t / steel_t_per_year
    summary["emissions_scope2_electricity_t_co2_per_t_steel"] = (
        sources["electricity"] / steel_t_per_year
    )
    summary["emissions_scope1_gas_t_co2_per_t_steel"] = sources["gas"] / steel_t_per_year
    for step in EMISSION_STEPS:
        summary[f"emissions_scope2_{field_stem(step)}_t_co2_per_t_steel"] = (
            emissions.get(step, 0.0) / steel_t_per_year
        )
    for leg in FREIGHT_LEGS:
        summary[f"emissions_{field_stem(leg)}_kg_co2e_per_t_steel"] = (
            freight_by_leg.get(leg, 0.0) * 1e3 / steel_t_per_year
        )
    if emissions_t > 0:
        for step in EMISSION_STEPS:
            summary[f"emissions_scope2_{field_stem(step)}_pct"] = (
                emissions.get(step, 0.0) * 100.0 / emissions_t
            )
        summary["emissions_scope1_gas_pct"] = sources["gas"] * 100.0 / emissions_t
    # Ironmaking's electricity CO2, with its share of the losses by the MWh it
    # drew among everything drawn at the origin, which is where the losses are:
    # an export route's furnace melts on the destination's grid and has none.
    melts_abroad = "destination_supply" in n.generators.index
    drawn_mwh = {step: 0.0 for step in EMISSION_STEPS}
    for user, mwh in electricity_mwh.items():
        if not (melts_abroad and user == "eaf"):
            drawn_mwh[emission_step(user)] += mwh
    iron_mwh = drawn_mwh["reduction"] + drawn_mwh["electrolyser"]
    origin_mwh = sum(drawn_mwh.values())
    iron_share = iron_mwh / origin_mwh if origin_mwh > 0 else 0.0
    # The origin's losses: an export furnace's connection lost its part abroad.
    losses_t = (emissions.get("battery_losses", 0.0) + emissions.get("transmission_losses", 0.0)
                - emitted["destination_losses_t"])
    summary["emissions_scope2_ironmaking_t_co2_per_t_steel"] = (
        emissions.get("reduction", 0.0) + emissions.get("electrolyser", 0.0)
        + losses_t * iron_share
    ) / steel_t_per_year
    # The hydrogen's own emissions over the hydrogen, not the plant's over the
    # hydrogen: this is the figure that compares to the RFNBO ceiling of
    # 3.38 kg CO2e per kg H2, and only the electrolyser's electricity is in the
    # hydrogen's production chain. On a steel route the furnace is downstream of
    # it and belongs to the steel.
    #
    # The losses ride along in proportion to the MWh the electrolyser drew among
    # everything drawn at the origin, as ironmaking's do above: the battery
    # cycle and the line that delivered its power were incurred to deliver it,
    # and a run whose every MWh exists to make hydrogen would otherwise read a
    # third light against a threshold it is being held to. A run on carriers
    # this basis rates at zero reports 0, the figure the RFNBO ceiling is read
    # against; one whose mix is unknown has a NaN here and stays blank.
    if "electrolyser" in n.links.index:
        h2_kg = _h2_produced_kg(n)
        if h2_kg > 0:
            electrolyser_share = (drawn_mwh["electrolyser"] / origin_mwh
                                  if origin_mwh > 0 else 0.0)
            summary["emissions_scope2_kg_co2_per_kg_h2"] = (
                emissions.get("electrolyser", 0.0) + losses_t * electrolyser_share
            ) * 1e3 / h2_kg

    # Electricity by who drew it, and how dirty their own hours were — the number
    # that separates a user chasing cheap renewable hours from one running flat.
    # The losses are on both sides of the system average: they emitted, and they
    # were MWh the system drew, so a user can sit either side of it.
    all_losses_mwh = emitted["losses_mwh"] + emitted["destination_losses_mwh"]
    total_el_mwh = sum(electricity_mwh.values()) + all_losses_mwh
    if total_el_mwh > 0:
        summary["emissions_scope2_kg_co2_per_mwh_el"] = (
            sources["electricity"] * 1e3 / total_el_mwh
        )
    summary["el_users_gwh"] = sum(electricity_mwh.values()) / 1e3
    step_mwh, step_t = {}, {}
    for user, mwh in electricity_mwh.items():
        summary[f"el_{field_stem(user)}_gwh"] = mwh / 1e3
        step = emission_step(user)
        step_mwh[step] = step_mwh.get(step, 0.0) + mwh
        step_t[step] = step_t.get(step, 0.0) + emitted["electricity_t"][user]
    # Each step's intensity over all its MWh, wherever it drew them: an export
    # route's furnace reads the destination's hours.
    for step, mwh in step_mwh.items():
        if mwh > 0:
            summary[f"emissions_scope2_{field_stem(step)}_kg_co2_per_mwh_el"] = (
                step_t[step] * 1e3 / mwh
            )
    # And what nobody drew, so the draws above account for the whole of what was
    # generated rather than most of it.
    summary["el_losses_gwh"] = all_losses_mwh / 1e3

    # The cost groups cut as finely as the model allows — the two taxonomies the
    # cost-breakdown page plots. Last, because it reads each user's electricity
    # draw off the emissions breakdown above rather than reading the ports a
    # second time.
    summary.update(_leaf_breakdown(
        n, assumptions, breakdown, steel_t_per_year,
        {"by_user": electricity_mwh, "losses_mwh": emitted["losses_mwh"],
         "generation_mwh": elec_mwh},
    ))

    # LCOH = (electrolyser capex/opex + H2 buffer + the electrolyser's electricity)
    # per MWh of H2 produced, LHV. The electricity is the electrolyser's own job of
    # the bill above, `cost_electricity_electrolyser_eur_per_t_steel`: its draw at
    # the rate of the system it stands in, the origin's. On an export route the
    # furnace buys the destination's power, and none of that power made hydrogen.
    if "electrolyser" in n.links.index:
        h2_mwh = _h2_produced_kg(n) * H2_LHV_KWH_PER_KG / 1000.0
        if h2_mwh > 0:
            elec_for_h2 = summary["cost_electricity_electrolyser_eur_per_t_steel"] * steel_t_per_year
            el_cost = breakdown["electrolyser"]
            buf_cost = breakdown["h2_buffer"]
            h2_production_cost = el_cost + buf_cost + elec_for_h2
            lcoh = h2_production_cost / h2_mwh
            summary["lcoh_eur_per_mwh_lhv"] = lcoh
            # And per kg, which is the unit the cost-breakdown page charts
            # hydrogen in.
            summary["lcoh_eur_per_kg"] = lcoh * H2_LHV_KWH_PER_KG / 1000.0
            # LCOH decomposition, €/kg over the same H2 denominator so the parts
            # sum back to `lcoh_eur_per_kg`: the electrolyser plant, its
            # electricity and, where built, the H2 buffer store.
            h2_kg = h2_mwh * 1000.0 / H2_LHV_KWH_PER_KG
            summary["lcoh_electrolyser_eur_per_kg"] = el_cost / h2_kg
            summary["lcoh_electricity_eur_per_kg"] = elec_for_h2 / h2_kg
            if buf_cost > 0:
                summary["lcoh_h2_storage_eur_per_kg"] = buf_cost / h2_kg
            # The same three as yearly M€. Not cost groups: the electricity is
            # part of the electricity groups already, so these add to each
            # other and to `cost_electrolyser_meur` / `cost_h2_buffer_meur` only.
            summary["cost_electricity_electrolyser_meur"] = elec_for_h2 / 1e6
            summary["cost_h2_production_meur"] = h2_production_cost / 1e6
            summary["cost_h2_production_eur_per_t_steel"] = h2_production_cost / steel_t_per_year
            iron_t = _iron_produced_t(n) * annual_scale
            if iron_t > 0:
                summary["cost_h2_production_eur_per_t_iron"] = h2_production_cost / iron_t

    return summary


def input_variants(rows: pd.DataFrame, origin: str) -> dict:
    """Which series each tech contributed to one run, as its `variant_field`s.

    A best-site P95 profile and an area average answer different questions, so a
    cost is not interpretable without knowing which produced it. The table spells
    a tech `wind-onshore`; the field it lands in is `wind_onshore_variant`.

    The grid's is the origin's own connection, so a blank `grid_variant_origin`
    means the plant was islanded. An export run's destination has a grid row too, for
    the furnace that buys its power there; it is always `emissions`, and the
    `destination` field already names the market, so it gets no field of its own
    and must not overwrite the origin's.
    """
    own = rows[(rows["tech"] != "grid") | (rows["area"] == origin)]
    return {variant_field(row.tech): row.variant for row in own.itertuples()}


def main(snakemake: Snakemake) -> None:
    """Summarise one solved run into its report and the hidden diagnostic beside it.

    The run's rows in its scenario table name its origin, destination and route,
    and the variant each tech was solved with; the netCDF name carries none of
    them. One summary row via `extract_summary`, then the two files.
    """
    configure_logging(snakemake)
    scenario_name = snakemake.wildcards.scenario
    run_name = snakemake.wildcards.run
    run_inputs = read_run_inputs(Path(snakemake.input.scenario_table), scenario_name,
                                 run_name, list(snakemake.input.grid_input))
    rows = run_inputs["rows"]
    # The same merge the solve did, so the cost leaves are split on the quotes
    # that priced the run rather than on the base file's.
    base_text = Path(snakemake.input.assumptions_base).read_text()
    overlays = list(snakemake.input.assumptions_overlay)
    overlay_text = Path(overlays[0]).read_text() if overlays else None
    assumptions = deep_merge(yaml.safe_load(base_text), yaml.safe_load(overlay_text or "") or {})
    # The run's own copy of what priced it: the base, the overlay and the merge
    # of them, so a reader does not have to merge the two in their head. The
    # overlay is written even when the scenario has none, because "this changed
    # nothing" is a fact worth recording and an absent file cannot say it.
    Path(snakemake.output.base_assumptions).parent.mkdir(parents=True, exist_ok=True)
    Path(snakemake.output.base_assumptions).write_text(base_text)
    Path(snakemake.output.overlay).write_text(
        overlay_text or f"# {scenario_name} has no overlay: it ran on the base assumptions unchanged.\n"
    )
    Path(snakemake.output.merged_assumptions).write_text(
        "# The base with this scenario's overlay merged in: what actually priced the\n"
        "# run, rather than the two files a reader would have to merge in their head.\n"
        + yaml.safe_dump(assumptions, sort_keys=False)
    )

    run = {
        "run": run_name,
        "origin": run_inputs["origin"],
        "destination": run_inputs["destination"],
        "route": run_inputs["route"],
        "start_date": rows["start_date"].iloc[0],
        "end_date": rows["end_date"].iloc[0],
        **input_variants(rows, run_inputs["origin"]),
    }
    n = pypsa.Network()
    n.import_from_netcdf(Path(snakemake.input.network))
    # And how the solve was set up: the merged config, the machine's overlay
    # included, the options HiGHS was given and the highspy that took them, as
    # the solve recorded them in the network.
    if "config" in n.meta:
        solve_settings = {
            "highspy_version": n.meta["highspy_version"],
            "solver_options": n.meta["solver_options"],
            "config": n.meta["config"],
        }
        config_used_text = ("# The settings this run was solved with, as the solve recorded them.\n"
                            + yaml.safe_dump(solve_settings, sort_keys=False))
    else:
        config_used_text = "# Solved before solves recorded their settings.\n"
    Path(snakemake.output.config_used).write_text(config_used_text)
    read_mix = lambda path: pd.read_parquet(path) if path is not None else None
    # As the solve: only a run with a destination elsewhere has freight legs.
    transport_legs = (
        find_transport_legs(assumptions["transport"]["distance_km"], run_inputs["origin"],
                            run_inputs["destination"], snakemake.config["areas"])
        if run_inputs["destination"] != run_inputs["origin"] else None
    )
    summary = extract_summary(
        n, scenario_name, run, assumptions, transport_legs,
        read_mix(run_inputs["grid_path"]), read_mix(run_inputs["destination_path"]),
    )
    # Trailing the row, because it identifies the inputs rather than describing
    # them: the per-file map it stands for is in the network.
    summary["inputs_hash"] = n.meta["inputs_hash"]
    summary["code_hash"] = n.meta.get("code_hash", "")
    # When the solve produced the run; blank on a network solved before it was
    # stamped.
    summary["run_timestamp"] = n.meta.get("run_timestamp")
    summary["model_run_id"] = n.meta.get("model_run_id")

    # The report is the seam viz reads; the diagnostic keeps every field,
    # including the ones the report is not the place for.
    report = pd.DataFrame([summary])
    write_report_file(report, Path(snakemake.output.diagnostic))
    write_report_file(report, Path(snakemake.output.report), hold_back=DIAGNOSTIC_FIELDS)
    log.info(f"wrote {snakemake.output.report} and {snakemake.output.diagnostic}")


if __name__ == "__main__":
    main(snakemake)

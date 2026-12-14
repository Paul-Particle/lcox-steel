"""Unit tests for turning the input workbook's values into model keys.

The workbook rows are a stand-in for the `assumptions_inputs` tab of
data/assumptions/Assumptions_yaml_inputs.xlsx, indexed by its YAML key column.
"""

import json
import re
import sys

import openpyxl
import pandas as pd
import pytest
import yaml

from common import generate_inputs
from common._workbook_translation import TEMPLATE_BACKSTOPPED_KEYS, UNREAD_ROWS
from common.generate_inputs import (
    CONSUMER_PATH,
    REGIONAL_SOURCES,
    SENSITIVITY_ROWS,
    build_scenarios,
    compact,
    dump,
    flatten,
    read_overrides,
    read_workbook_value,
    set_nested,
)

WORKBOOK_ROWS = pd.DataFrame(
    [("plant.capex_eur_base", 1000, "EUR/t"),
     ("plant.capex_eur_high", 2000, "EUR/t"),
     ("plant.capex_usd_base", 1130, "USD/t"),
     ("plant.empty_mwh", None, "MWh/t"),
     ("plant.lifetime", 20, "years")],
    columns=["key", "value", "unit"],
).set_index("key")


read_with = lambda path, spec: read_workbook_value(WORKBOOK_ROWS, path, spec)


def test_a_key_takes_its_row():
    assert read_with("plant.financing_period", "plant.lifetime") == 20
    assert read_with("plant.capex_eur_per_t", "plant.capex_eur_high") == 2000


def test_a_missing_row_or_value_stops_the_build():
    with pytest.raises(KeyError, match="plant.capex_eur_per_t"):
        read_with("plant.capex_eur_per_t", "plant.capex_eur_low")
    with pytest.raises(ValueError, match="no value"):
        read_with("plant.heat_mwh_per_t", "plant.empty_mwh")


def test_a_currency_the_key_does_not_name_stops_the_build():
    """The model is in EUR: a USD row, a EUR row under a key without `eur`, or the reverse is a wrong row."""
    with pytest.raises(ValueError, match="currency"):
        read_with("plant.capex_eur_per_t", "plant.capex_usd_base")
    with pytest.raises(ValueError, match="currency"):
        read_with("plant.financing_period", "plant.capex_eur_base")
    with pytest.raises(ValueError, match="currency"):
        read_with("plant.capex_eur_per_t", "plant.lifetime")


def test_overrides_survive_excel_curly_quotes():
    assert read_overrides('{“finance.origin_wacc”:“+30%”}') == {"finance.origin_wacc": "+30%"}
    assert read_overrides(float("nan")) == {}


IMPORT_ROW = {
    "scenario_group": "import", "iron_location": "AUS", "steel_location": "ESP", "route": "moe-eaf",
    "power_supply": "islanded_res", "res_configuration": "single", "res_technology": "solar", "res_anchor": None,
    "site_variant": "bestsite-p95", "start_date": 20250101, "end_date": 20251231, "sensitivity_overrides_JSON": "{}",
}
NAMED_INPUTS = ({path: {"noneu": 1.0, "aus": 1.0, "global": 1.0, "bra": 3.0, "eu": 2.0} for path in REGIONAL_SOURCES}
                | {path: {"low": 5.0, "high": 7.0} for path in SENSITIVITY_ROWS})
AREAS = {"AUS": {"zones": ["NSW1", "QLD1"]}, "ESP": {"market": "entsoe"}}


def build_from_rows(changes_by_scenario: dict, charges: dict | None = None) -> tuple[pd.DataFrame, dict]:
    """The scenario table and flattened overlays of AUS->ESP import rows with the given changes, on a base of zeros.

    With `charges` (by area), each scenario is charged as iron_steel unless it overrides
    the consumer; the overlays then come back unflattened, as their charges are nested.
    """
    scenario_rows = pd.DataFrame([{**IMPORT_ROW, "scenario_id": scenario, **changes}
                                  for scenario, changes in changes_by_scenario.items()])
    assumptions, named_inputs = {}, dict(NAMED_INPUTS)
    for path in NAMED_INPUTS:
        set_nested(assumptions, path, 0.0)
    if charges is not None:
        set_nested(assumptions, CONSUMER_PATH, "iron_steel")
        named_inputs[CONSUMER_PATH] = {"iron_steel": "iron_steel", "standard": "standard"}
    scenarios, overlays = build_scenarios(scenario_rows, named_inputs, assumptions, AREAS | {"DEU": {"market": "entsoe"}},
                                          default_partner_cells=4, charges=charges)
    if charges is not None:
        return scenarios, overlays
    flat_overlays = {scenario: flatten(overlay) for scenario, overlay in overlays.items()}
    return scenarios, flat_overlays


def test_an_import_takes_iron_side_values_from_its_iron_location_and_the_furnace_from_its_steel_location():
    """The overrides apply on top, each to the model key it names: changing the region's value,
    switching to another region's, or setting a number."""
    _, overlays = build_from_rows({
        "wacc-up": {"sensitivity_overrides_JSON": json.dumps({"finance.origin_wacc": "+30%",
                                                              "finance.destination_wacc": "+30%"})},
        "rows-overridden": {"sensitivity_overrides_JSON": json.dumps({
            "battery.capex_eur_per_mw": "eu", "moe.fom_eur_per_t_capacity_per_year": "+10%"})},
        "destination-wacc-set": {"sensitivity_overrides_JSON": json.dumps({"finance.destination_wacc": 0.09})},
    })

    wacc_up, rows_overridden, destination_wacc_set = (
        overlays["wacc-up"], overlays["rows-overridden"], overlays["destination-wacc-set"])
    assert wacc_up["finance.origin_wacc"] == pytest.approx(1.3)
    assert wacc_up["finance.destination_wacc"] == pytest.approx(2.6)
    assert wacc_up["moe.fom_eur_per_t_capacity_per_year"] == 1.0
    assert wacc_up["battery.capex_eur_per_mw"] == 1.0
    assert wacc_up["eaf.fom_eur_per_t_capacity_per_year"] == 2.0
    assert rows_overridden["moe.fom_eur_per_t_capacity_per_year"] == pytest.approx(1.1)
    assert rows_overridden["battery.capex_eur_per_mw"] == 2.0
    assert rows_overridden["battery.capex_eur_per_mwh"] == 1.0
    assert destination_wacc_set["finance.origin_wacc"] == 1.0
    assert destination_wacc_set["finance.destination_wacc"] == 0.09


def test_an_override_naming_a_workbook_row_or_an_unknown_region_stops_the_build():
    with pytest.raises(ValueError) as error:
        build_from_rows({
            "workbook-row": {"sensitivity_overrides_JSON": json.dumps({
                "iron.fom_eur_per_t_capacity_per_year_bra": 80})},
            "unknown-region": {"sensitivity_overrides_JSON": json.dumps({"moe.fom_eur_per_t_capacity_per_year": "brazil"})}})
    assert "override key 'iron.fom_eur_per_t_capacity_per_year_bra' is not a model key" in str(error.value)
    assert "moe.fom_eur_per_t_capacity_per_year has no sensitivity level or region 'brazil'" in str(error.value)


def test_the_terms_decide_the_route_and_the_series_each_run_draws_on():
    """Islanded runs draw on the site's renewables; on the grid, an area without a market
    of its own runs once per zone. An import also draws on the destination's grid."""
    scenarios, _ = build_from_rows({
        "islanded-import": {"route": "ewin-eaf", "site_variant": "national-average"},
        "grid-domestic": {"scenario_group": "domestic", "steel_location": "AUS", "power_supply": "res_grid"},
    })

    lines = lambda scenario: list(scenarios.query("scenario == @scenario")[["run", "route", "tech", "variant", "area"]]
                                  .itertuples(index=False, name=None))
    assert lines("islanded-import") == [("AUS-ESP", "ewin-eaf-export", "solar", "area-average", "AUS"),
                                        ("AUS-ESP", "ewin-eaf-export", "grid", "emissions", "ESP")]
    assert lines("grid-domestic") == [("NSW1", "moe-eaf", "solar", "bestsite-p95", "NSW1"),
                                      ("NSW1", "moe-eaf", "grid", "emissions", "NSW1"),
                                      ("QLD1", "moe-eaf", "solar", "bestsite-p95", "QLD1"),
                                      ("QLD1", "moe-eaf", "grid", "emissions", "QLD1")]


def test_a_grid_only_run_draws_on_its_grids_alone_and_names_no_renewables():
    """Run per zone as res_grid is; a renewables column on such a row is a contradiction."""
    no_renewables = {"power_supply": "grid", "res_configuration": None, "res_technology": None,
                     "site_variant": None}
    scenarios, _ = build_from_rows({"grid-import": no_renewables})

    lines = list(scenarios[["run", "route", "tech", "variant", "area"]].itertuples(index=False, name=None))
    assert lines == [("NSW1-ESP", "moe-eaf-export", "grid", "emissions", "NSW1"),
                     ("NSW1-ESP", "moe-eaf-export", "grid", "emissions", "ESP"),
                     ("QLD1-ESP", "moe-eaf-export", "grid", "emissions", "QLD1"),
                     ("QLD1-ESP", "moe-eaf-export", "grid", "emissions", "ESP")]
    with pytest.raises(ValueError, match="res_technology on power_supply 'grid', which has no renewables"):
        build_from_rows({"grid-with-solar": {**no_renewables, "res_technology": "solar"}})


def test_a_mix_is_built_around_its_anchor_with_the_partner_cells_it_names_or_the_configs_without():
    mix = {"res_configuration": "mix", "res_technology": None, "res_anchor": "wind-onshore"}
    scenarios, _ = build_from_rows({"named": {**mix, "res_partner_cells": 3},
                                    "unnamed": {**mix, "res_partner_cells": None}})

    variant_by_scenario = (scenarios.query("tech != 'grid'")
                           .set_index("scenario")[["tech", "variant"]]
                           .apply(tuple, axis=1)
                           .to_dict())
    assert variant_by_scenario == {"named": ("wind-onshore", "anchor-colo-n3"),
                                   "unnamed": ("wind-onshore", "anchor-colo-n4")}


def test_unknown_or_contradicting_terms_stop_the_build():
    with pytest.raises(ValueError) as error:
        build_from_rows({"typo": {"route": "moe-eef"},
                         "grid-only": {"power_supply": "grid_only"},
                         "domestic-abroad": {"scenario_group": "domestic"},
                         "national-zones": {"scenario_group": "domestic", "steel_location": "AUS",
                                            "power_supply": "res_grid", "site_variant": "national-average"}})
    message = str(error.value)
    assert "unknown route 'moe-eef'" in message
    assert "unknown power_supply 'grid_only'" in message
    assert "scenario_group 'domestic' with iron in AUS and steel in ESP" in message
    assert "national-average on the grid of an area that runs per zone" in message


def _charges(area: str) -> dict:
    """An area's charges as read_charges_workbooks gives them, cut down to what the overlay test needs."""
    priced = lambda rate: {"grid": {"regimes": [{"name": "h0-", "energy_by_period_eur_per_mwh": {"P6": rate}}]},
                           "consumption": {"eur_per_mwh": 0.0, "components": {}}}
    return {"area": area, "source": f"data/electricity_charges/{area}.xlsx", "workbook_sha256": "0" * 64,
            "period_calendar": {"timezone": "Europe/Madrid", "holidays": ["2025-01-01"],
                                "periods": [{"period": "P6", "months": [1, 2], "hour_from": 0, "hour_to": 8}]},
            "consumers": {"iron_steel": priced(1.0), "standard": priced(2.0)}}


def test_a_scenario_carries_the_charges_of_each_area_it_draws_electricity_in_that_has_a_workbook():
    """An AUS->ESP import is charged on ESP's tariff where it melts, and at the proxy
    fees in AUS, which has no workbook; a domestic AUS scenario carries no charges.
    Only the consumer the scenario is charged as is written, unless it names another."""
    _, overlays = build_from_rows({
        "import": {},
        "import-standard": {"sensitivity_overrides_JSON": json.dumps({CONSUMER_PATH: "standard"})},
        "domestic-aus": {"scenario_group": "domestic", "steel_location": "AUS"},
    }, charges={"ESP": _charges("ESP"), "DEU": _charges("DEU")})

    esp = overlays["import"]["electricity_charges"]["areas"]
    assert list(esp) == ["ESP"]
    assert list(esp["ESP"]["consumers"]) == ["iron_steel"]
    assert esp["ESP"]["workbook_sha256"] == "0" * 64
    standard = overlays["import-standard"]["electricity_charges"]
    assert standard["consumer"] == "standard"
    assert list(standard["areas"]["ESP"]["consumers"]) == ["standard"]
    assert "electricity_charges" not in overlays["domestic-aus"]


def test_a_consumer_an_area_s_workbook_does_not_price_stops_the_build():
    charges = {"ESP": {**_charges("ESP"), "consumers": {"iron_steel": _charges("ESP")["consumers"]["iron_steel"]}}}
    with pytest.raises(ValueError, match=r"ESP.xlsx has no charges for consumer 'standard'"):
        build_from_rows({"standard": {"sensitivity_overrides_JSON": json.dumps({CONSUMER_PATH: "standard"})}},
                        charges=charges)


def test_the_charges_calendars_are_written_a_row_to_a_line():
    """A calendar's holidays, and each of its rows, on one line each, the regimes as
    blocks; loading the YAML gives back the same values."""
    charges = _charges("ESP")
    text = dump(compact(charges))
    assert "holidays: ['2025-01-01']" in text
    assert "- {period: P6, months: [1, 2], hour_from: 0, hour_to: 8}" in text
    assert "    - name: h0-\n" in text
    assert yaml.safe_load(text) == charges


@pytest.fixture
def outputs_in_tmp(tmp_path, monkeypatch):
    """Run the generator on the real workbook, writing into tmp_path instead of config/."""
    overlays_dir, generated_dir = tmp_path / "overlays", tmp_path / "generated"
    overlays_dir.mkdir()
    monkeypatch.setattr(generate_inputs, "OVERLAYS_DIR", overlays_dir)
    monkeypatch.setattr(generate_inputs, "GENERATED_DIR", generated_dir)
    monkeypatch.setattr(generate_inputs, "ASSUMPTIONS_PATH", generated_dir / "assumptions.yaml")
    monkeypatch.setattr(generate_inputs, "SCENARIOS_PATH", generated_dir / "scenarios.csv")
    monkeypatch.setattr(sys, "argv", ["generate_inputs"])
    return tmp_path


def test_an_overlay_kept_by_hand_under_a_generated_scenario_name_stops_the_build(outputs_in_tmp):
    """Whatever the generated overlay holds, the solve would otherwise read the hand-kept one."""
    (outputs_in_tmp / "overlays" / "domestic-ESP-moe-eaf-solar-p95.yaml").write_text("finance:\n  origin_wacc: 0.05\n")

    with pytest.raises(ValueError, match=r"\['domestic-ESP-moe-eaf-solar-p95'\] .* are kept by hand"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_the_template_values_standing_in_for_the_workbook_are_named_with_the_scenarios_they_reach(
        outputs_in_tmp, caplog):
    """A key every scenario's overlay sets (a regional one) is no stand-in, so no special case is needed."""
    generate_inputs.main()

    warning = next(record.message for record in caplog.records if "as the workbook gives none" in record.message)
    assert re.search(r"briquetting\.yield_t_per_t: \d+", warning)
    assert "finance.origin_wacc" not in warning


def test_every_workbook_row_is_read_or_listed_with_why_it_is_not(outputs_in_tmp, monkeypatch):
    """A row nobody accounted for stops the build, as does a listing the workbook or the reading has outgrown."""
    without_h2_shaft_gas = {row: reason for row, reason in UNREAD_ROWS.items() if row != "dri_h2.ng_mwh_per_t"}
    monkeypatch.setattr(generate_inputs, "UNREAD_ROWS", without_h2_shaft_gas)
    with pytest.raises(ValueError, match=r"\['dri_h2.ng_mwh_per_t'\] are neither read nor listed"):
        generate_inputs.main()

    with_read_and_absent_rows = UNREAD_ROWS | {"dri.capex_eur_per_t": "", "moe.no_such_row": ""}
    monkeypatch.setattr(generate_inputs, "UNREAD_ROWS", with_read_and_absent_rows)
    with pytest.raises(ValueError, match=r"lists \['dri.capex_eur_per_t', 'moe.no_such_row'\]"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_a_row_named_as_a_model_key_is_read_as_it_and_a_sensitivity_takes_its_base_row(
        outputs_in_tmp, monkeypatch):
    """Listing such a row in UNREAD_ROWS keeps it unread, and its key then stands in from the template."""
    workbook_inputs = (pd.read_excel(generate_inputs.DEFAULT_WORKBOOK, sheet_name=generate_inputs.INPUTS_SHEET)
                       .set_index("YAML key")["Value"])
    generate_inputs.main()
    base = flatten(yaml.safe_load(generate_inputs.ASSUMPTIONS_PATH.read_text()))
    assert base["moe.el_mwh_per_t"] == workbook_inputs["moe.el_mwh_per_t"]
    assert base["res.solar.capex_eur_per_mw"] == workbook_inputs["res.solar.capex_eur_per_mw_base"]

    monkeypatch.setattr(generate_inputs, "UNREAD_ROWS", UNREAD_ROWS | {"moe.el_mwh_per_t": ""})
    with pytest.raises(ValueError, match=r"take \['moe.el_mwh_per_t'\] from"):
        generate_inputs.main()


def test_a_placeholder_row_the_workbook_fills_in_stops_the_build(outputs_in_tmp, monkeypatch):
    """Its value would otherwise go unread while the template's stands in under the same warning."""
    workbook = openpyxl.load_workbook(generate_inputs.DEFAULT_WORKBOOK)
    fee_row = next(row for row in workbook[generate_inputs.INPUTS_SHEET].iter_rows(min_row=2)
                   if row[0].value == "grid.fee_eur_per_mwh")
    fee_row[1].value = 4.5
    filled_workbook_path = outputs_in_tmp / "filled.xlsx"
    workbook.save(filled_workbook_path)
    monkeypatch.setattr(sys, "argv", ["generate_inputs", str(filled_workbook_path)])

    with pytest.raises(ValueError, match=r"now gives \['grid.fee_eur_per_mwh'\]"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_every_key_taken_from_the_template_is_listed_with_why(outputs_in_tmp, monkeypatch):
    """An unlisted stand-in stops the build, as does a listed one the workbook or the overlays now set."""
    without_gas_price = {key: reason for key, reason in TEMPLATE_BACKSTOPPED_KEYS.items()
                         if key != "natural_gas.price_eur_per_mwh"}
    monkeypatch.setattr(generate_inputs, "TEMPLATE_BACKSTOPPED_KEYS", without_gas_price)
    with pytest.raises(ValueError, match=r"take \['natural_gas.price_eur_per_mwh'\] from"):
        generate_inputs.main()

    with_read_and_regional_keys = TEMPLATE_BACKSTOPPED_KEYS | {"moe.el_mwh_per_t": "", "finance.origin_wacc": ""}
    monkeypatch.setattr(generate_inputs, "TEMPLATE_BACKSTOPPED_KEYS", with_read_and_regional_keys)
    with pytest.raises(ValueError, match=r"lists \['finance.origin_wacc', 'moe.el_mwh_per_t'\]"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_the_charges_workbooks_reach_the_overlays_of_their_areas_scenarios(outputs_in_tmp):
    """On the real workbooks: the base names no area, a domestic ESP scenario's
    overlay carries ESP's charges with its rates by tariff period, an AUS one none."""
    generate_inputs.main()

    assumptions = yaml.safe_load((outputs_in_tmp / "generated" / "assumptions.yaml").read_text())
    assert assumptions["electricity_charges"] == {"consumer": "iron_steel", "areas": {}}
    overlays = outputs_in_tmp / "overlays"
    esp = yaml.safe_load((overlays / "domestic-ESP-h2-dri-eaf-solar-grid-p95.yaml").read_text())
    charges = esp["electricity_charges"]["areas"]["ESP"]
    assert list(charges["consumers"]) == ["iron_steel"]
    assert charges["source"] == "data/electricity_charges/ESP.xlsx"
    regimes = charges["consumers"]["iron_steel"]["grid"]["regimes"]
    assert all(regime["energy_by_period_eur_per_mwh"]["P6"] > 0 for regime in regimes)
    aus = yaml.safe_load((overlays / "domestic-AUS-h2-dri-eaf-solar-p95.yaml").read_text())
    assert "electricity_charges" not in aus


def test_a_charges_workbook_for_an_area_the_config_does_not_know_stops_the_build(outputs_in_tmp, monkeypatch):
    charges_dir = outputs_in_tmp / "charges"
    charges_dir.mkdir()
    (charges_dir / "XYZ.xlsx").write_bytes((generate_inputs.DEFAULT_CHARGES_DIR / "DEU.xlsx").read_bytes())
    monkeypatch.setattr(sys, "argv", ["generate_inputs", "--charges-dir", str(charges_dir)])

    with pytest.raises(ValueError, match=r"'XYZ' is not an area of config.yaml's `areas`"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_a_charges_workbook_without_connection_costs_stops_the_build(outputs_in_tmp, monkeypatch):
    """Every charges workbook prices building the connection, so one that gives
    none is an error in the workbook, not a cue to fall back on the grid block."""
    build_charges = generate_inputs._tariff.build_charges

    def without_connection_costs(path, area):
        charges = build_charges(path, area)
        if area == "FRA":
            for own in charges["consumers"].values():
                own["connection"] = {"capex_eur_per_mw": 0.0, "capex_eur": 0.0, "components": {}}
        return charges

    monkeypatch.setattr(generate_inputs._tariff, "build_charges", without_connection_costs)
    with pytest.raises(ValueError, match=r"FRA.xlsx gives no connection costs .* for consumers \['iron_steel', 'standard'\]"):
        generate_inputs.main()
    assert not (outputs_in_tmp / "generated").exists()


def test_an_override_naming_a_sensitivity_row_takes_that_level():
    _, overlays = build_from_rows({"solar-low-gas-high": {"sensitivity_overrides_JSON": json.dumps({
        "res.solar.capex_eur_per_mw": "low", "natural_gas.price_eur_per_mwh": "high"})}})

    assert overlays["solar-low-gas-high"]["res.solar.capex_eur_per_mw"] == 5.0
    assert overlays["solar-low-gas-high"]["natural_gas.price_eur_per_mwh"] == 7.0

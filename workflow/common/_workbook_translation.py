"""The input workbook's field names, translated into the model's keys.

A workbook row named as a model key is read as that key and is not listed here;
this file says which row feeds which key where the names differ. What the scenario
tab's terms mean for a scenario, and which rows give a key its sensitivity levels
and regional values, is the generator's business (generate_inputs.py).
"""

# Model key -> the workbook row it is taken from, where the row names the same thing
# in other words.
RENAMED_SOURCES = {
    "h2-dri.kg_h2_per_t_dri": "dri_h2.kg_h2_per_t_dri",
    "ng-dri.gas_mwh_per_t": "dri_ng.gas_mwh_per_t",
    "ng-dri.el_mwh_per_t": "dri_ng.el_mwh_per_t",
}
# Model key -> the workbook row it is taken from, where the model names it for what it
# is in the model.
MODEL_NAMED_SOURCES = {
    "eaf.charge.briquettes.el_mwh_per_t": "eaf_hbi.el_mwh_per_t",
    "eaf.charge.plates.el_mwh_per_t": "eaf_ewin.el_mwh_per_t",
    "eaf.charge.hot.el_mwh_per_t": "eaf_dri.el_mwh_per_t",
    "eaf.charge.liquid.el_mwh_per_t": "eaf_moe.el_mwh_per_t",
    "ewin.iron_t_per_t_steel": "eaf_ewin.iron_t_per_t_steel",
    "moe.iron_t_per_t_steel": "eaf_moe.iron_t_per_t_steel",
    "h2-dri.h2_preheat_el_mwh_per_t": "dri_h2.el_mwh_per_t",
}
# Model key -> the workbook row it is converted from.
CONVERTED_SOURCES = {
    **{f"transport.distance_km.{origin}.{destination}.sea":
       f"shipping.distance_km_{origin.lower()}_{destination.lower()}"
       for origin in ("AUS", "BRA") for destination in ("ESP", "DEU", "FRA")},
}
# Model key -> the workbook row it is taken from, where one row feeds several keys. A
# row renamed or model-named above feeds its own key there and the other keys here.
SHARED_SOURCES = {
    # Renamed above, shared here.
    "mix-dri.kg_h2_per_t_dri": "dri_h2.kg_h2_per_t_dri",
    "h2-dri.el_mwh_per_t": "dri_ng.el_mwh_per_t",
    "mix-dri.el_mwh_per_t": "dri_ng.el_mwh_per_t",
    # Model-named above, shared here.
    "mix-dri.h2_preheat_el_mwh_per_t": "dri_h2.el_mwh_per_t",
    # No one key of the model is the row's own.
    **{f"res.{tech}.financing_period": "res.financing_period" for tech in ("wind-onshore", "solar", "wind-offshore")},
    **{f"{plant}.financing_period": "IS.financing_period" for plant in ("h2-dri", "mix-dri", "ng-dri", "eaf", "moe", "ewin")},
    **{f"{shaft}.capex_eur_per_t": "dri.capex_eur_per_t" for shaft in ("h2-dri", "mix-dri", "ng-dri")},
    **{f"{shaft}.ore_eur_per_t_dri": "dri.ore_eur_per_t" for shaft in ("h2-dri", "mix-dri", "ng-dri")},
    **{f"{shaft}.iron_t_per_t_steel": "eaf_dri.iron_t_per_t_steel" for shaft in ("h2-dri", "mix-dri", "ng-dri")},
    **{f"{store}.{key}": f"iron_steel_store.{key}"
       for store in ("iron_store", "steel_store") for key in ("capex_eur_per_t", "financing_period")},
    **{f"transport.sea.{cargo}.{key}": f"shipping.{key}"
       for cargo in ("iron", "steel") for key in ("cost_eur_per_t", "cost_eur_per_t_per_km")},
}
WORKBOOK_SOURCES = RENAMED_SOURCES | MODEL_NAMED_SOURCES | CONVERTED_SOURCES | SHARED_SOURCES
# Held at 0 in both value and unit: not provided yet, so the template's value stands in.
# Each row already carries the model key it will be read under once given.
ROWS_NOT_PROVIDED_YET = ("grid.fee_eur_per_mw_per_year", "grid.fee_eur_per_mwh")
# Workbook row -> why the generator does not read it, a row named as a model key
# included. A row the generator neither reads nor finds here stops it.
UNREAD_ROWS = {
    **{row: "not provided yet" for row in ROWS_NOT_PROVIDED_YET},
    "steel_store.max_weeks": "set below, in VALUES_OF_KEYS_NOT_REQUIRED_BY_THE_WORKBOOK_SCENARIO_CONFIGURATION",
    **{f"{plant}.p_min_pu": "to be discussed: is a minimum load the right approach?"
       for plant in ("dri", "eaf", "moe", "ewin")},
    **{row: "new in the workbook, not wired into the model yet"
       for row in ("battery.max_hours", "eaf_hbi.iron_t_per_t_steel",
                   "electrolyser.varopex_eur_per_mwh_h2_low", "electrolyser.varopex_eur_per_mwh_h2_high")},
    "finance.res.eu_wacc": "to be discussed: a WACC of its own for the renewables",
    "finance.res.noneu_wacc": "to be discussed: a WACC of its own for the renewables",
    "dri_h2.ng_mwh_per_t": "to be discussed: natural gas into the H2 shaft?",
    **{f"battery.fom_eur_per_{unit}_per_year_{region}": "to be wired with finer origin and destination inputs"
       for unit in ("mw", "mwh") for region in ("eu", "global")},
}
# Model key -> why the template's value stands in for the workbook's scenarios. The
# generator warns with these reasons, and stops on a key it takes from the template that
# is not listed here, or one listed that the workbook or the scenarios' overlays now set.
TEMPLATE_BACKSTOPPED_KEYS = {
    **{f"battery.fom_eur_per_{unit}_per_year": "its regional rows are not read yet; the template's is "
                                               "sourced as maintenance only, apart from the fade"
       for unit in ("mw", "mwh")},
    **{f"battery.{key}": "no workbook row: the cells' fade, sourced in the template"
       for key in ("cycle_fade_per_full_cycle", "calendar_fade_per_year")},
    "briquetting.yield_t_per_t": "no workbook row: the HBI chain's iron losses, sourced in the template",
    "steel.final_demand_mt_per_year": "its workbook row is to be added",
    "natural_gas.price_eur_per_mwh": "the workbook gives only its low and high",
    "grid.connection_capex_eur_per_mw": "the proxy connection of an area without a charges workbook",
    "transmission.pass1_reference_kv": "no workbook row: a modelling choice, the line type the LP's rates "
                                     "of a RES line are spread over",
    **{key: "its workbook row is not provided yet" for key in ROWS_NOT_PROVIDED_YET},
    **{f"{plant}.p_min_pu": "to be discussed: is a minimum load the right approach?"
       for plant in ("h2-dri", "mix-dri", "ng-dri", "moe")},
}

# Model key -> a value every workbook scenario gets so the model has what it needs to
# build and solve, chosen so that it does not affect the outcome. No workbook row is read
# for these keys.
VALUES_OF_KEYS_NOT_REQUIRED_BY_THE_WORKBOOK_SCENARIO_CONFIGURATION = {
    # A cap above a year of output only bounds the store; its cost sizes it.
    "steel_store.max_weeks": 104,
    # Effectively zero, but not exactly, so that the press's size carries a cost and the
    # optimiser's solution space is less degenerate.
    "briquetting.capex_eur_per_t": 1,
    "briquetting.fom_eur_per_t_capacity_per_year": 0.03,
    "briquetting.financing_period": 20,
    # Keys no workbook scenario reads: NaN stops any run that does, and the carbon price is
    # zero because no scenario prices carbon.
    **{f"transport.distance_km.{origin}.ESP.rail": float("nan") for origin in ("DEU", "FRA", "ESP", "AB", "ONT")},
    **{f"transport.distance_km.{origin}.ESP.sea": float("nan") for origin in ("AB", "ONT")},
    "transport.distance_km.DEMO.ES_SYN.sea": float("nan"),
    **{f"transport.rail.{cargo}.{price}": float("nan")
       for cargo in ("iron", "steel") for price in ("cost_eur_per_t", "cost_eur_per_t_per_km")},
    # Diagnostic only: no total counts freight emissions.
    "emissions.freight_kg_co2e_per_t_km.sea": float("nan"),
    "emissions.freight_kg_co2e_per_t_km.rail": float("nan"),
    "emissions.natural_gas_reductant_t_co2e_per_mwh.process": float("nan"),
    "emissions.natural_gas_reductant_t_co2e_per_mwh.upstream": float("nan"),
    "mix-dri.reductant_store_hours": float("nan"),
    "emissions.co2_price_eur_per_t": 0.0,
}

"""Unit tests for turning a tariff sheet into LP regimes.

The check that matters: for any plant size and annual energy, the cheapest
regime whose (h, E) box holds the plant bills exactly what the tariff says.
The rows are a synthetic copy of the German tariff, so the tests need no
workbook.
"""

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scripts.grid import _tariff

COLUMNS = ["component", "model_variable", "value", "unit", "period", "h_min", "h_max",
           "e_min_mwh", "tier_from_mwh", "tier_to_mwh", "offpeak_min", "offpeak_max",
           "consumer", "applies_to", "params"]
NA = float("nan")


def _row(component, variable, value, h=(NA, NA), e_min=NA, tier=(NA, NA), consumer=NA,
         applies_to=NA, params=NA, offpeak=(NA, NA), period=NA):
    return [component, variable, value, _tariff.UNITS[variable], period, h[0], h[1], e_min,
            tier[0], tier[1], offpeak[0], offpeak[1], consumer, applies_to, params]


def _sheet(*rows):
    return pd.DataFrame(list(rows), columns=COLUMNS)


GERMAN = _sheet(
    _row("industriestrompreis", "consumption_eur_per_mwh", -18.72, consumer="iron_steel", params="one_of=ets_or_isp"),
    _row("strompreiskompensation", "consumption_eur_per_mwh", -30.79, consumer="iron_steel", params="one_of=ets_or_isp"),
    _row("netzanschlusskosten", "connection_capex_eur", 1_000_000.0),
    _row("netzanschlusskosten", "connection_capex_eur_per_mw", 4_400.0),
    _row("baukostenzuschuss", "connection_capex_eur_per_mw", 0.0),
    _row("leistungspreis", "fee_eur_per_mw_per_year", 11390, h=(0, 2500)),
    _row("leistungspreis", "fee_eur_per_mw_per_year", 53060, h=(2500, NA)),
    _row("arbeitspreis", "fee_eur_per_mwh", 23.6, h=(0, 2500)),
    _row("arbeitspreis", "fee_eur_per_mwh", 6.9, h=(2500, NA)),
    _row("s19_discount", "multiplier", 0.2, h=(7000, 7500), e_min=10000, applies_to="leistungspreis, arbeitspreis"),
    _row("s19_discount", "multiplier", 0.15, h=(7500, 8000), e_min=10000, applies_to="leistungspreis, arbeitspreis"),
    _row("s19_discount", "multiplier", 0.1, h=(8000, NA), e_min=10000, applies_to="leistungspreis, arbeitspreis"),
    _row("messstellenbetrieb", "fee_eur_per_year", 3629),
    _row("kwkg_surcharge", "fee_eur_per_mwh", 4.46, tier=(NA, 1000)),
    _row("kwkg_surcharge", "fee_eur_per_mwh", 0.669, tier=(1000, NA)),
    _row("s19_surcharge", "fee_eur_per_mwh", 15.59, tier=(NA, 1000)),
    _row("s19_surcharge", "fee_eur_per_mwh", 0.25, tier=(1000, NA), consumer="iron_steel"),
    _row("s19_surcharge", "fee_eur_per_mwh", 0.5, tier=(1000, NA), consumer="standard"),
    _row("stromsteuer", "fee_eur_per_mwh", 0.0, consumer="iron_steel"),
    _row("stromsteuer", "fee_eur_per_mwh", 20.5, consumer="standard"),
)


def _german_bill(p_mw, e_mwh):
    """The steel plant's bill, written out from the tariff by hand."""
    h = e_mwh / p_mw
    capacity, energy = (11390, 23.6) if h < 2500 else (53060, 6.9)
    if e_mwh >= 10000:
        for lo, factor in ((8000, 0.1), (7500, 0.15), (7000, 0.2)):
            if h >= lo:
                capacity, energy = capacity * factor, energy * factor
                break
    tiered = sum(first * min(e_mwh, 1000) + rest * max(e_mwh - 1000, 0)
                 for first, rest in ((4.46, 0.669), (15.59, 0.25)))
    return capacity * p_mw + energy * e_mwh + tiered + 3629


def _cheapest(regimes, p_mw, e_mwh):
    h = e_mwh / p_mw
    fits = [r for r in regimes
            if r.h_min <= h <= r.h_max and r.e_min_mwh <= e_mwh <= r.e_max_mwh]
    return min(r.capacity_eur_per_mw_per_year * p_mw + r.energy_eur_per_mwh * e_mwh
               + r.fixed_eur_per_year for r in fits)


def _regimes(sheet):
    return _tariff.build_regimes(_tariff._select_rows(sheet, "iron_steel", "test"), "test")


@pytest.mark.parametrize("p_mw, e_mwh", [
    (1, 1000), (1, 2400), (1, 2600),
    (10, 20000), (10, 69000), (10, 72000), (10, 77000), (10, 85000),
    (1.2, 8500), (100, 600000), (100, 790000), (500, 4_380_000),
])
def test_the_cheapest_fitting_regime_bills_the_tariff(p_mw, e_mwh):
    assert _cheapest(_regimes(GERMAN), p_mw, e_mwh) == pytest.approx(_german_bill(p_mw, e_mwh))


def test_the_discount_waits_for_its_energy_threshold():
    """8500 h below 10 GWh pays the full rate: no §19 regime fits."""
    regimes = _regimes(GERMAN)
    names = [r.name for r in regimes if r.h_min <= 8500 <= r.h_max and r.e_min_mwh <= 8500 <= r.e_max_mwh]
    assert not any(name.startswith("s19_discount") for name in names)


def test_the_regimes_are_the_bands_the_tiers_and_the_discounts():
    names = [r.name for r in _regimes(GERMAN)]
    assert names == [
        "h0-2500", "h2500-",
        "s19_discount_h7000-7500_e10000-", "s19_discount_h7500-8000_e10000-",
        "s19_discount_h8000-_e10000-",
    ]


def test_every_regime_holds_from_1_gwh_so_a_grid_run_builds_a_connection():
    """A grid run is assumed to import at least 1 GWh a year, so no regime holds
    below it: the first GWh's higher surcharge is exact in the fixed term, and
    a run that would import less, or nothing, fits no regime."""
    regimes = _regimes(GERMAN)
    assert min(r.e_min_mwh for r in regimes) == _tariff.ASSUMED_MIN_ANNUAL_IMPORT_MWH == 1000
    assert not [r for r in regimes if r.e_min_mwh <= 999 <= r.e_max_mwh]
    assert _cheapest(regimes, 1, 1000) == pytest.approx(_german_bill(1, 1000))


def test_the_cheaper_of_two_exclusive_consumption_charges_is_kept():
    rows = _tariff._select_rows(GERMAN, "iron_steel", "test")
    assert _tariff._consumption(rows) == (-30.79, {"strompreiskompensation": -30.79})


def test_only_the_consumers_rows_are_billed():
    standard = _tariff.build_regimes(_tariff._select_rows(GERMAN, "standard", "test"), "test")
    steel = _regimes(GERMAN)
    # 0.5 instead of 0.25 on the §19 surcharge, and 20.5 of electricity tax.
    assert standard[1].energy_eur_per_mwh - steel[1].energy_eur_per_mwh == pytest.approx(20.75)


def test_a_multiplier_above_one_is_refused():
    sheet = _sheet(
        _row("leistungspreis", "fee_eur_per_mw_per_year", 100.0),
        _row("penalty", "multiplier", 1.5, h=(0, 1000), applies_to="leistungspreis"),
    )
    with pytest.raises(ValueError, match="only discounts"):
        _regimes(sheet)


def test_a_multiplier_on_an_unknown_component_is_refused():
    sheet = _sheet(
        _row("leistungspreis", "fee_eur_per_mw_per_year", 100.0),
        _row("s19_discount", "multiplier", 0.5, h=(7000, NA), applies_to="leistungpreis"),
    )
    with pytest.raises(ValueError, match="unknown components"):
        _regimes(sheet)


# The French TURPE as far as commit 1 reads it: an energy rate and €/yr fees, a
# reduction that scales all of them, and the CTA on three of the fees after it.
TURPE = "drawing_electricity, metering_point, customer_management, second_feed"
FRENCH = _sheet(
    _row("drawing_electricity", "fee_eur_per_mwh", 4.2),
    _row("metering_point", "fee_eur_per_year", 3927.0),
    _row("customer_management", "fee_eur_per_year", 11930.88),
    _row("second_feed", "fee_eur_per_year", 0.0),
    _row("turpe_reduction", "multiplier", 0.19, h=(7000, NA), e_min=10000, applies_to=TURPE),
    _row("pension_charge", "percent_of", 5.0, applies_to="customer_management, metering_point, second_feed"),
)


def test_a_discount_scales_the_yearly_fees_it_names_too():
    base, reduced = _regimes(FRENCH)
    assert reduced.name == "turpe_reduction_h7000-_e10000-"
    fees = 3927.0 + 11930.88
    assert base.fixed_eur_per_year == pytest.approx(fees * 1.05)
    assert reduced.fixed_eur_per_year == pytest.approx(fees * 0.19 * 1.05)
    assert reduced.energy_eur_per_mwh == pytest.approx(4.2 * 0.19)


def test_a_share_is_worked_out_on_the_fees_after_the_discount():
    base, reduced = _regimes(FRENCH)
    # Its own line in each regime, 5 % of the three fees as that regime bills
    # them; the energy rate it does not name stays out of it.
    assert base.components["pension_charge"] == pytest.approx(
        {"capacity_eur_per_mw_per_year": 0.0, "energy_eur_per_mwh": 0.0,
         "fixed_eur_per_year": 0.05 * (3927.0 + 11930.88)})
    assert reduced.components["pension_charge"]["fixed_eur_per_year"] == pytest.approx(
        0.05 * 0.19 * (3927.0 + 11930.88))
    # The components still add up to what the solve prices.
    for regime in (base, reduced):
        assert sum(parts["fixed_eur_per_year"] for parts in regime.components.values()) == \
            pytest.approx(regime.fixed_eur_per_year)


def test_a_share_of_a_rate_is_a_rate():
    sheet = _sheet(
        _row("arbeitspreis", "fee_eur_per_mwh", 10.0),
        _row("leistungspreis", "fee_eur_per_mw_per_year", 1000.0),
        _row("surcharge", "percent_of", 5.0, applies_to="arbeitspreis, leistungspreis"),
    )
    (regime,) = _regimes(sheet)
    assert regime.energy_eur_per_mwh == pytest.approx(10.5)
    assert regime.capacity_eur_per_mw_per_year == pytest.approx(1050.0)


@pytest.mark.parametrize("applies_to, match", [
    ("metering_pont", "unknown components"),
    ("other_share", "unknown components"),  # a share of a share
    (NA, "no applies_to"),
])
def test_a_share_must_name_the_fees_it_is_a_share_of(applies_to, match):
    sheet = _sheet(
        _row("metering_point", "fee_eur_per_year", 3927.0),
        _row("other_share", "percent_of", 1.0, applies_to="metering_point"),
        _row("pension_charge", "percent_of", 5.0, applies_to=applies_to),
    )
    with pytest.raises(ValueError, match=match):
        _regimes(sheet)


def test_a_share_with_a_condition_of_its_own_is_refused():
    sheet = _sheet(
        _row("metering_point", "fee_eur_per_year", 3927.0),
        _row("pension_charge", "percent_of", 5.0, h=(7000, NA), applies_to="metering_point"),
    )
    with pytest.raises(NotImplementedError, match="percent_of"):
        _regimes(sheet)


def test_a_gap_in_a_components_hour_bands_is_refused():
    sheet = _sheet(
        _row("leistungspreis", "fee_eur_per_mw_per_year", 100.0, h=(0, 2500)),
        _row("leistungspreis", "fee_eur_per_mw_per_year", 50.0, h=(3000, NA)),
    )
    with pytest.raises(ValueError, match="no rate for 2500–3000 h"):
        _regimes(sheet)


def test_a_wrong_unit_is_refused():
    sheet = _sheet(_row("arbeitspreis", "fee_eur_per_mwh", 6.9))
    sheet.loc[0, "unit"] = "ct/kWh"
    with pytest.raises(ValueError, match="expected 'EUR/MWh'"):
        _regimes(sheet)


def test_an_off_peak_condition_on_a_rate_is_not_silently_dropped():
    sheet = _sheet(_row("arbeitspreis", "fee_eur_per_mwh", 6.9, offpeak=(0.4, NA)))
    with pytest.raises(NotImplementedError, match="only multipliers carry one"):
        _regimes(sheet)


def test_an_off_peak_share_in_percent_is_refused():
    """44 where 0.44 was meant would hold for no plant at all."""
    sheet = _sheet(
        _row("leistungspreis", "fee_eur_per_mw_per_year", 100.0),
        _row("anticyclical", "multiplier", 0.26, offpeak=(44, NA), applies_to="leistungspreis"),
    )
    with pytest.raises(ValueError, match="between 0 and 1"):
        _regimes(sheet)


# The TURPE reduction's three rows, on stand-in TURPE fees.
ANTICYCLICAL = _sheet(
    _row("power_fee", "fee_eur_per_mw_per_year", 1000.0),
    _row("drawing_electricity", "fee_eur_per_mwh", 4.2),
    _row("customer_management", "fee_eur_per_year", 11930.88),
    _row("turpe_reduction", "multiplier", 0.19, h=(7000, NA), e_min=10000,
         applies_to="power_fee, drawing_electricity, customer_management"),
    _row("turpe_reduction", "multiplier", 0.26, e_min=10000, offpeak=(0.44, NA),
         applies_to="power_fee, drawing_electricity, customer_management"),
    _row("turpe_reduction", "multiplier", 0.24, e_min=500000, offpeak=(0.40, 0.44),
         applies_to="power_fee, drawing_electricity, customer_management"),
)


def test_a_discount_for_an_off_peak_range_carries_it_into_its_regime():
    """No base regime has an off-peak bound; each of the anti-cyclical discounts
    holds in every h band for its own share range, scaling what it names."""
    regimes = {r.name: r for r in _regimes(ANTICYCLICAL)}
    assert list(regimes) == ["h0-", "turpe_reduction_h7000-_e10000-",
                             "turpe_reduction_h0-_e10000-_op0.44-",
                             "turpe_reduction_h0-_e500000-_op0.4-0.44"]
    assert (regimes["h0-"].offpeak_min, regimes["h0-"].offpeak_max) == (0.0, math.inf)
    low = regimes["turpe_reduction_h0-_e500000-_op0.4-0.44"]
    assert (low.offpeak_min, low.offpeak_max) == (0.4, 0.44)
    assert low.energy_eur_per_mwh == pytest.approx(0.24 * 4.2)
    assert low.fixed_eur_per_year == pytest.approx(0.24 * 11930.88)
    written = regimes["turpe_reduction_h0-_e10000-_op0.44-"].to_dict()
    assert written["offpeak_min"] == 0.44 and written["offpeak_max"] is None


# The FRA workbook's offpeak_periods sheet: off-peak weekday nights and every weekend
# and holiday hour, the high season's at half weight, the low season's at full.
FRENCH_CALENDAR = {
    "timezone": "Europe/Paris",
    "holidays": ["2025-01-01", "2025-05-01", "2025-07-14", "2025-12-25", "2026-01-01"],
    "periods": [
        {"period": "offpeak_high", "months": [1, 2, 3, 11, 12], "daytypes": ["weekday"],
         "hour_from": 22, "hour_to": 24, "offpeak_weight": 0.5},
        {"period": "offpeak_high", "months": [1, 2, 3, 11, 12], "daytypes": ["weekday"],
         "hour_from": 0, "hour_to": 6, "offpeak_weight": 0.5},
        {"period": "offpeak_high", "months": [1, 2, 3, 11, 12], "daytypes": ["weekend", "holiday"],
         "hour_from": 0, "hour_to": 24, "offpeak_weight": 0.5},
        {"period": "offpeak_low", "months": list(range(4, 11)), "daytypes": ["weekday"],
         "hour_from": 2, "hour_to": 6, "offpeak_weight": 1.0},
        {"period": "offpeak_low", "months": list(range(4, 11)), "daytypes": ["weekday"],
         "hour_from": 12, "hour_to": 16, "offpeak_weight": 1.0},
        {"period": "offpeak_low", "months": list(range(4, 11)), "daytypes": ["weekend", "holiday"],
         "hour_from": 0, "hour_to": 24, "offpeak_weight": 1.0},
        {"period": "day", "months": [1, 2, 3, 11, 12], "daytypes": ["weekday"],
         "hour_from": 6, "hour_to": 22, "offpeak_weight": 0.0},
        {"period": "day", "months": list(range(4, 11)), "daytypes": ["weekday"],
         "hour_from": 0, "hour_to": 2, "offpeak_weight": 0.0},
        {"period": "day", "months": list(range(4, 11)), "daytypes": ["weekday"],
         "hour_from": 6, "hour_to": 12, "offpeak_weight": 0.0},
        {"period": "day", "months": list(range(4, 11)), "daytypes": ["weekday"],
         "hour_from": 16, "hour_to": 24, "offpeak_weight": 0.0},
    ],
}


@pytest.mark.parametrize("utc, weight", [
    ("2025-01-07 21:00", 0.5),  # a Tuesday in January, 22 h in Paris (UTC+1): high-season night
    ("2025-01-07 20:00", 0.0),  # 21 h in Paris: day
    ("2025-01-01 12:00", 0.5),  # New Year's Day, a Wednesday: a holiday, off-peak all day
    ("2025-07-08 00:00", 1.0),  # a Tuesday in July, 2 h in Paris (UTC+2): low-season night
    ("2025-07-08 11:00", 1.0),  # 13 h in Paris: the low season's afternoon off-peak
    ("2025-07-08 15:00", 0.0),  # 17 h in Paris: day
    ("2025-07-12 15:00", 1.0),  # a Saturday in July
    ("2025-07-14 08:00", 1.0),  # Bastille Day, a Monday
    ("2025-03-31 22:00", 0.0),  # 0 h on 1 April in Paris: the low season, before its night off-peak
])
def test_each_hour_is_weighted_on_the_local_clock(utc, weight):
    index = pd.date_range("2025-01-01", "2025-12-31 23:00", freq="h")
    weights = _tariff.offpeak_weights(FRENCH_CALENDAR, index)
    assert weights[pd.Timestamp(utc)] == weight


def test_the_off_peak_share_counts_the_low_seasons_hours_in_full_and_the_high_seasons_by_half():
    """A plant drawing the same every hour of 2025: about 52 % of the hours are
    off-peak, but the high season's count half, so its rate is lower, between
    the 40 % and 44 % of the TURPE reduction's lower step."""
    index = pd.date_range("2025-01-01", "2025-12-31 23:00", freq="h")
    weights = _tariff.offpeak_weights(FRENCH_CALENDAR, index)
    assert 0.40 < weights.mean() < 0.44
    assert 0.5 < (weights > 0).mean() < 0.55


def test_an_hour_in_no_period_or_in_two_is_refused():
    index = pd.date_range("2025-01-01", periods=48, freq="h")
    gap = {**FRENCH_CALENDAR, "periods": FRENCH_CALENDAR["periods"][1:]}
    with pytest.raises(ValueError, match="no period"):
        _tariff.offpeak_weights(gap, index)
    overlap = {**FRENCH_CALENDAR, "periods": FRENCH_CALENDAR["periods"] + FRENCH_CALENDAR["periods"][:1]}
    with pytest.raises(ValueError, match="more than one period"):
        _tariff.offpeak_weights(overlap, index)


def test_a_year_without_holidays_is_refused():
    """Its holidays would be read as weekdays."""
    index = pd.date_range("2027-01-01", periods=48, freq="h")
    with pytest.raises(ValueError, match=r"no holiday in \['2027'\]"):
        _tariff.offpeak_weights(FRENCH_CALENDAR, index)


def test_the_hour_that_spills_into_next_year_needs_no_holidays_of_its_own():
    """A 2025 run ends at 23 h UTC on 31 December, already 2026 in Paris."""
    calendar = {**FRENCH_CALENDAR, "holidays": ["2025-01-01"]}
    index = pd.date_range("2025-12-31", periods=24, freq="h")
    assert _tariff.offpeak_weights(calendar, index).iloc[-1] == 0.5


def test_the_charges_parquet_carries_the_hours_weights():
    index = pd.date_range("2025-07-08", periods=24, freq="h")
    charges = {"area": "FRA", "source": "test", "offpeak_calendar": FRENCH_CALENDAR,
               **_tariff._consumer_charges(ANTICYCLICAL, "iron_steel", "test")}
    table, _ = _tariff.charges_frame(charges, index)
    # 2-6 h and 12-16 h in Paris are 0-4 h and 10-14 h UTC in July.
    assert list(table[_tariff.OFFPEAK_COLUMN]) == [1.0] * 4 + [0.0] * 6 + [1.0] * 4 + [0.0] * 10


def test_open_bounds_are_written_as_null():
    regime = _regimes(GERMAN)[-1].to_dict()
    assert regime["h_max"] is None and regime["e_max_mwh"] is None
    assert regime["capacity_eur_per_mw_per_year"] == pytest.approx(5306)
    assert not math.isinf(regime["e_min_mwh"])


def test_the_connection_costs_are_read_per_mw_and_once_by_component():
    connection = _tariff._consumer_charges(GERMAN, "iron_steel", "test")["connection"]
    assert connection["capex_eur_per_mw"] == pytest.approx(4_400.0)
    assert connection["capex_eur"] == pytest.approx(1_000_000.0)
    assert connection["components"] == {
        "netzanschlusskosten": {"capex_eur_per_mw": 4_400.0, "capex_eur": 1_000_000.0},
        "baukostenzuschuss": {"capex_eur_per_mw": 0.0, "capex_eur": 0.0},
    }


def test_every_consumer_the_sheet_names_gets_its_own_charges():
    """iron_steel and standard each get the rows that name them plus the rows that
    name no one; the run picks one by name."""
    area = {"area": "DEU", "source": "test", "national_terms": {},
            "consumers": {consumer: _tariff._consumer_charges(GERMAN, consumer, "test")
                          for consumer in ("iron_steel", "standard")}}
    steel, standard = (_tariff.for_consumer(area, consumer) for consumer in ("iron_steel", "standard"))
    assert (steel["consumer"], standard["consumer"]) == ("iron_steel", "standard")
    assert steel["consumption"]["eur_per_mwh"] == pytest.approx(-30.79)
    assert standard["consumption"]["eur_per_mwh"] == 0
    # The standard consumer pays the Stromsteuer, and the higher §19 surcharge
    # above the first GWh, on every MWh.
    steel_rate = steel["grid"]["regimes"][0]["energy_eur_per_mwh"]
    assert standard["grid"]["regimes"][0]["energy_eur_per_mwh"] - steel_rate == pytest.approx(20.5 + 0.25)
    with pytest.raises(ValueError, match="no charges for consumer 'chemicals'"):
        _tariff.for_consumer(area, "chemicals")


def test_an_area_without_a_workbook_charges_every_consumer_the_configs_grid_fees():
    charges = _tariff.for_consumer(_tariff.default_charges("AUS"), "standard")
    assert charges["consumer"] == "standard" and charges["source"] == "config"
    assert charges["grid"]["regimes"] is None and charges["connection"] is None
    assert charges["consumption"]["eur_per_mwh"] == 0.0


# -- The capacity tax ---------------------------------------------------------

SETTINGS = pd.DataFrame({"name": ["timezone"], "value": ["Europe/Paris"]})
HOLIDAYS = pd.DataFrame({"date": pd.to_datetime(["2025-01-01", "2025-11-11", "2025-12-25"])})
# The FRA workbook's peak_periods sheet.
PEAK_PERIODS = pd.DataFrame({
    "months": ["1-3", "1-3", "11-12", "11-12"],
    "daytypes": ["weekday"] * 4,
    "hour_from": [7, 17, 7, 17],
    "hour_to": [10, 20, 10, 20],
    "peak_days": [16, 16, 6, 6],
})


def _peak_calendar(periods=PEAK_PERIODS):
    sheets = {"settings": SETTINGS, "holidays": HOLIDAYS, "peak_periods": periods}
    return _tariff.read_peak_calendar(Path("test.xlsx"), sheets)


def test_the_peak_periods_sheet_reads_as_two_seasons():
    calendar = _peak_calendar()
    assert calendar["timezone"] == "Europe/Paris"
    assert [(season["months"], season["peak_days"], len(season["hours"])) for season in calendar["seasons"]] == [
        ([1, 2, 3], 16, 2), ([11, 12], 6, 2)]


def test_a_season_with_two_day_counts_is_refused():
    periods = PEAK_PERIODS.copy()
    periods.loc[1, "peak_days"] = 15
    with pytest.raises(ValueError, match="different peak_days"):
        _peak_calendar(periods)


def test_an_empty_calendar_sheet_is_no_calendar():
    """Excel saves a sheet that was added but not filled in as an empty one."""
    assert _peak_calendar(pd.DataFrame()) is None
    assert _tariff.read_offpeak_calendar(Path("test.xlsx"), {"offpeak_periods": pd.DataFrame()}) is None


def test_the_offpeak_calendar_is_read_from_the_offpeak_periods_sheet():
    periods = pd.DataFrame({"period": ["all"], "months": [NA], "daytypes": ["weekday|weekend|holiday"],
                            "hour_from": [0], "hour_to": [24], "offpeak_weight": [1.0]})
    sheets = {"settings": SETTINGS, "holidays": HOLIDAYS, "offpeak_periods": periods}
    calendar = _tariff.read_offpeak_calendar(Path("test.xlsx"), sheets)
    assert calendar["periods"][0]["months"] == list(range(1, 13))
    # A periods sheet without weights is the tariff periods' only (ESP before the P6 condition).
    unweighted = periods.drop(columns="offpeak_weight")
    assert _tariff.read_offpeak_calendar(Path("test.xlsx"), {"periods": unweighted}) is None


def test_the_offpeak_weights_may_come_from_the_periods_sheet():
    """ESP: the cargos discount counts the consumption in P6, its tariff periods' cheapest."""
    periods = pd.DataFrame({"period": ["P1", "P6"], "months": [NA, NA], "daytypes": ["weekday", "weekend|holiday"],
                            "hour_from": [0, 0], "hour_to": [24, 24], "offpeak_weight": [0.0, 1.0]})
    sheets = {"settings": SETTINGS, "holidays": HOLIDAYS, "periods": periods}
    calendar = _tariff.read_offpeak_calendar(Path("test.xlsx"), sheets)
    assert [(row["period"], row["offpeak_weight"]) for row in calendar["periods"]] == [("P1", 0.0), ("P6", 1.0)]
    with pytest.raises(ValueError, match="both the offpeak_periods and the periods sheet"):
        _tariff.read_offpeak_calendar(Path("test.xlsx"), {**sheets, "offpeak_periods": periods})
    with pytest.raises(ValueError, match="of the periods sheet has no offpeak_weight"):
        _tariff.read_offpeak_calendar(Path("test.xlsx"), {**sheets, "periods": periods.assign(offpeak_weight=[NA, 1.0])})


def _winter_price():
    """2025, hourly: 50 €/MWh, and dearer on a few chosen days."""
    index = pd.date_range("2025-01-01", "2025-12-31 23:00", freq="h")
    price = pd.Series(50.0, index=index)
    # A Monday in February, dearest of all; a Saturday in January, dearer still
    # but a weekend; Armistice Day, a Tuesday but a holiday.
    for day, value in (("2025-02-03", 500.0), ("2025-01-04", 900.0), ("2025-11-11", 900.0)):
        price[day] = value
    return price


def test_the_peak_hours_are_those_of_the_dearest_weekdays_in_each_season():
    peak = _tariff.capacity_peak_hours(_peak_calendar(), _winter_price())
    assert peak.sum() == (16 + 6) * 6
    days = set(peak[peak].index.strftime("%Y-%m-%d"))
    assert "2025-02-03" in days
    assert not {"2025-01-04", "2025-11-11"} & days
    # 7-10 h and 17-20 h in Paris are 6-9 h and 16-19 h UTC in winter.
    assert set(peak[peak].index.hour) == {6, 7, 8, 16, 17, 18}
    assert set(peak[peak].index.month) <= {1, 2, 3, 11, 12}


def test_a_run_too_short_for_its_peak_days_is_refused():
    price = _winter_price()["2025-01-01":"2025-01-31"]
    with pytest.raises(ValueError, match="need 6 capacity peak days"):
        _tariff.capacity_peak_hours(_peak_calendar(), price)


def test_the_capacity_tax_is_its_own_charge_outside_the_regimes():
    """No discount scales it, so no regime carries it."""
    sheet = pd.concat([ANTICYCLICAL, _sheet(_row("capacity_tax", "peak_import_eur_per_mw_per_year", 18646.63))],
                      ignore_index=True)
    charges = _tariff._consumer_charges(sheet, "iron_steel", "test")
    assert charges["capacity_tax"] == {"eur_per_mw_per_year": 18646.63, "components": {"capacity_tax": 18646.63}}
    assert not any("capacity_tax" in regime["components"] for regime in charges["grid"]["regimes"])


def test_a_capacity_tax_without_peak_periods_is_refused(tmp_path):
    path = tmp_path / "FRA.xlsx"
    sheet = _sheet(_row("drawing_electricity", "fee_eur_per_mwh", 4.2, consumer="iron_steel"),
                   _row("capacity_tax", "peak_import_eur_per_mw_per_year", 18646.63)).assign(national_term=NA)
    with pd.ExcelWriter(path) as writer:
        sheet.to_excel(writer, sheet_name="tariff", index=False)
        pd.DataFrame().to_excel(writer, sheet_name="peak_periods", index=False)
    with pytest.raises(ValueError, match="no 'peak_periods' sheet, or an empty one"):
        _tariff.build_charges(path, "FRA")


def test_a_months_range_excel_turned_into_a_date_is_refused():
    """Typed into a cell not formatted as text, "4-10" is saved as 4 October."""
    with pytest.raises(ValueError, match="format the cell as text"):
        _tariff._months(pd.Timestamp("2026-10-04"), "test")


@pytest.mark.parametrize(("value", "window"), [(24, 24), (24.0, 24), (1, None), (NA, None)])
def test_the_utilisation_window_is_read_from_the_settings_sheet(value, window):
    settings = pd.DataFrame({"name": ["timezone", _tariff.UTILISATION_WINDOW], "value": ["Europe/Paris", value]})
    assert _tariff.read_utilisation_window({_tariff.SETTINGS_SHEET: settings}, "test") == window


def test_no_utilisation_window_without_the_setting():
    assert _tariff.read_utilisation_window({_tariff.SETTINGS_SHEET: SETTINGS}, "test") is None
    assert _tariff.read_utilisation_window({}, "test") is None


@pytest.mark.parametrize("value", [0, 2.5, "a day"])
def test_a_utilisation_window_that_is_no_whole_number_of_hours_is_refused(value):
    settings = pd.DataFrame({"name": [_tariff.UTILISATION_WINDOW], "value": [value]})
    with pytest.raises(ValueError, match="whole number of hours"):
        _tariff.read_utilisation_window({_tariff.SETTINGS_SHEET: settings}, "test")


# -- Tariff periods (ESP: P1 to P6) ------------------------------------------

# The Spanish peninsula's six periods: 0-8 h and weekends and national holidays
# P6, the weekday hours by season (Circular 3/2020).
def _spanish_calendar():
    periods = [{"period": "P6", "months": list(range(1, 13)), "daytypes": ["weekday", "weekend", "holiday"],
                "hour_from": 0, "hour_to": 8},
               {"period": "P6", "months": list(range(1, 13)), "daytypes": ["weekend", "holiday"],
                "hour_from": 8, "hour_to": 24}]
    for months, low, high in (([1, 2, 7, 12], "P2", "P1"), ([3, 11], "P3", "P2"),
                              ([6, 8, 9], "P4", "P3"), ([4, 5, 10], "P5", "P4")):
        for start, end, period in ((8, 9, low), (9, 14, high), (14, 18, low), (18, 22, high), (22, 24, low)):
            periods.append({"period": period, "months": months, "daytypes": ["weekday"],
                            "hour_from": start, "hour_to": end})
    return {"timezone": "Europe/Madrid", "holidays": ["2025-01-01", "2025-01-06", "2025-12-25"],
            "periods": periods}


SPANISH_CALENDAR = _spanish_calendar()
P = ["P1", "P2", "P3", "P4", "P5", "P6"]
PEAJES = [8.427, 3.946, 1.458, 0.716, 0.038, 0.004]
CARGOS = [2.848, 2.109, 1.139, 0.57, 0.365, 0.228]
# The peajes and cargos energy rates by period, a flat fee, and the cargos
# discount for electro-intensive plants from 1 GWh: it scales the cargos only.
def _spanish(e_min=1000):
    return _sheet(
        *[_row("electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, PEAJES)],
        *[_row("system_charges_electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, CARGOS)],
        _row("ancillary_services", "fee_eur_per_mwh", 15.78),
        _row("power_fee", "fee_eur_per_mw_per_year", 12250.0),
        _row("system_charges_discount", "multiplier", 0.487875, e_min=e_min, consumer="iron_steel",
             applies_to="system_charges_electricity_fee"),
    )


SPANISH = _spanish()
# The same discount from 10 GWh, which every regime does not reach: it stays a
# regime of its own beside the base one, so the cargos differ between regimes.
SPANISH_FROM_10_GWH = _spanish(e_min=10_000)

@pytest.mark.parametrize("utc, period", [
    ("2025-01-07 08:00", "P1"),  # a Tuesday in January, 9 h in Madrid (UTC+1): high season, dearest
    ("2025-01-07 07:00", "P2"),  # 8 h in Madrid
    ("2025-01-07 06:00", "P6"),  # 7 h in Madrid: night
    ("2025-01-06 10:00", "P6"),  # Epiphany, a Monday: a national holiday, P6 all day
    ("2025-07-12 10:00", "P6"),  # a Saturday in July
    ("2025-04-08 08:00", "P4"),  # a Tuesday in April, 10 h in Madrid (UTC+2): low season's dear hours
    ("2025-03-11 13:00", "P3"),  # a Tuesday in March, 14 h in Madrid (UTC+1)
])
def test_each_hour_falls_in_its_tariff_period_on_the_local_clock(utc, period):
    index = pd.date_range("2025-01-01", "2025-12-31 23:00", freq="h")
    assert _tariff.period_labels(SPANISH_CALENDAR, index)[pd.Timestamp(utc)] == period


def test_a_year_of_spanish_hours_is_mostly_p6():
    """Every night and every weekend: over half the year."""
    index = pd.date_range("2025-01-01", "2025-12-31 23:00", freq="h")
    labels = _tariff.period_labels(SPANISH_CALENDAR, index)
    assert set(labels) == set(P)
    assert 0.5 < (labels == "P6").mean() < 0.6


def test_an_hour_in_no_tariff_period_is_refused():
    index = pd.date_range("2025-01-01", periods=48, freq="h")
    with pytest.raises(ValueError, match="no period of the periods sheet"):
        _tariff.period_labels({**SPANISH_CALENDAR, "periods": SPANISH_CALENDAR["periods"][1:]}, index)


def test_a_regime_carries_the_rates_by_period_and_the_discount_scales_its_own():
    regimes = {regime.name: regime for regime in _regimes(SPANISH_FROM_10_GWH)}
    assert set(regimes) == {"h0-", "system_charges_discount_h0-_e10000-"}
    base, discounted = regimes["h0-"], regimes["system_charges_discount_h0-_e10000-"]
    for p, peaje, cargo in zip(P, PEAJES, CARGOS):
        assert base.energy_by_period[p] == pytest.approx(peaje + cargo)
        assert discounted.energy_by_period[p] == pytest.approx(peaje + 0.487875 * cargo)
    # The flat rates are the regime's flat €/MWh, as before.
    assert base.energy_eur_per_mwh == pytest.approx(15.78)
    assert base.capacity_eur_per_mw_per_year == pytest.approx(12250.0)
    assert discounted.components["electricity_fee"][_tariff.BY_PERIOD] == dict(zip(P, PEAJES))


def test_a_discount_from_the_1_gwh_every_regime_assumes_replaces_its_base_regime():
    """Every regime holds from 1 GWh, so the cargos discount from 1 GWh holds
    for every plant: the undiscounted regime could never win and is not solved."""
    (only,) = _regimes(SPANISH)
    assert only.name == "system_charges_discount_h0-_e1000-"
    assert only.e_min_mwh == _tariff.ASSUMED_MIN_ANNUAL_IMPORT_MWH
    assert only.energy_by_period == pytest.approx({p: peaje + 0.487875 * cargo
                                                   for p, peaje, cargo in zip(P, PEAJES, CARGOS)})


def test_a_discount_in_only_part_of_its_band_keeps_the_base_regime():
    """§19's discounts start at 7000 h: below, only the base regime fits."""
    names = [regime.name for regime in _regimes(GERMAN)]
    assert "h2500-" in names and "h0-2500" in names


def test_a_share_of_rates_by_period_is_a_rate_by_period():
    sheet = pd.concat([SPANISH_FROM_10_GWH, _sheet(_row("excise", "percent_of", 5.0,
                                                        applies_to="electricity_fee, ancillary_services"))],
                      ignore_index=True)
    base = next(regime for regime in _regimes(sheet) if regime.name == "h0-")
    excise = base.components["excise"]
    assert excise["energy_eur_per_mwh"] == pytest.approx(0.05 * 15.78)
    assert excise[_tariff.BY_PERIOD] == pytest.approx({p: 0.05 * rate for p, rate in zip(P, PEAJES)})


def test_rates_alike_in_every_regime_go_into_the_hourly_fee_by_period():
    """The peajes are the same in both regimes: the column charges each hour its
    period's peaje. The cargos differ (discounted in one), so they stay in the
    regimes, by period, and the parquet says each hour's period."""
    index = pd.date_range("2025-01-07", periods=24, freq="h")  # a Tuesday in January
    charges = {"area": "ESP", "source": "test", "period_calendar": SPANISH_CALENDAR,
               **_tariff._consumer_charges(SPANISH_FROM_10_GWH, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, index)
    hourly = metadata["hourly_fee"]
    assert hourly["components"]["electricity_fee"] == dict(zip(P, PEAJES))
    assert hourly["components"]["ancillary_services"] == 15.78
    assert "system_charges_electricity_fee" not in hourly["components"]
    labels = table[_tariff.PERIOD_COLUMN]
    assert list(labels.iloc[7:10]) == ["P2", "P1", "P1"]  # 8, 9 and 10 h in Madrid
    expected = 15.78 + labels.map(dict(zip(P, PEAJES)))
    assert np.allclose(table[_tariff.FEE_COLUMN], expected)
    for regime in metadata["grid"]["regimes"]:
        assert "electricity_fee" not in regime["components"]
        factor = 0.487875 if regime["name"].startswith("system_charges_discount") else 1.0
        assert regime["energy_by_period_eur_per_mwh"] == pytest.approx(
            {p: factor * rate for p, rate in zip(P, CARGOS)}, abs=1e-6)  # rounded to 6 decimals
        assert regime["energy_eur_per_mwh"] == 0


def test_with_one_regime_every_rate_by_period_is_the_hourly_fee():
    """With the discount from 1 GWh there is one regime, so the discounted
    cargos are charged alike in all of them and go into the column too."""
    index = pd.date_range("2025-01-07", periods=24, freq="h")
    charges = {"area": "ESP", "source": "test", "period_calendar": SPANISH_CALENDAR,
               **_tariff._consumer_charges(SPANISH, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, index)
    assert metadata["hourly_fee"]["eur_per_mwh_by_period"] == pytest.approx(
        {p: peaje + 0.487875 * cargo for p, peaje, cargo in zip(P, PEAJES, CARGOS)}, abs=1e-6)
    (regime,) = metadata["grid"]["regimes"]
    assert regime["energy_by_period_eur_per_mwh"] == {}


def test_a_period_on_a_share_of_tariff_components_is_not_modelled_yet():
    """Only a share of the price alone may differ by period (ESP's losses)."""
    sheet = _sheet(_row("power_fee", "fee_eur_per_mw_per_year", 100.0),
                   _row("surcharge", "percent_of", 1.6, period="P1", applies_to="power_fee"))
    with pytest.raises(NotImplementedError, match=r"a period on \['surcharge'\]"):
        _tariff._select_rows(sheet, "iron_steel", "test")


LOSSES = [1.6, 1.6, 1.6, 1.6, 1.5, 1.7]
EXCISE = 0.766904448
# Spain's network losses, a percentage of the price by period, and the excise:
# a percentage of the price, of the losses on it, and of the tariff's components.
SPANISH_PRICE = _sheet(
    *[_row("network_losses", "percent_of", loss, period=p, applies_to="wholesale") for p, loss in zip(P, LOSSES)],
    *[_row("electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, PEAJES)],
    _row("ancillary_services", "fee_eur_per_mwh", 15.78),
    _row("excise", "percent_of", EXCISE, consumer="iron_steel",
         applies_to="wholesale, network_losses, electricity_fee, ancillary_services"),
)


def test_the_losses_are_a_share_of_the_price_by_period_and_the_excise_one_of_the_price_and_the_losses():
    (regime,) = _regimes(SPANISH_PRICE)
    losses = regime.components["network_losses"]
    assert losses[_tariff.PRICE_SHARE_BY_PERIOD] == pytest.approx({p: loss / 100 for p, loss in zip(P, LOSSES)})
    excise = regime.components["excise"]
    share = EXCISE / 100
    # On the price itself, flat; on the losses, by period; on the tariff's rates, as a rate.
    assert excise[_tariff.PRICE_SHARE] == pytest.approx(share)
    assert excise[_tariff.PRICE_SHARE_BY_PERIOD] == pytest.approx({p: share * loss / 100 for p, loss in zip(P, LOSSES)})
    assert excise["energy_eur_per_mwh"] == pytest.approx(share * 15.78)
    assert excise[_tariff.BY_PERIOD] == pytest.approx({p: share * rate for p, rate in zip(P, PEAJES)})
    # In an hour of P6 at 80 €/MWh: 1.7 % losses, and 0.77 % of price and losses.
    p6 = regime.price_share + regime.price_share_by_period["P6"]
    assert 80 * p6 == pytest.approx(80 * 0.017 + share * 80 * 1.017)


def test_the_price_shares_survive_the_regime_dict_unrounded():
    (regime,) = _regimes(SPANISH_PRICE)
    written = regime.to_dict()
    share = EXCISE / 100
    assert written[_tariff.PRICE_SHARE_BY_PERIOD]["P6"] == pytest.approx(0.017 + share * 0.017, rel=1e-9)
    assert written["components"]["excise"][_tariff.PRICE_SHARE_BY_PERIOD]["P6"] == pytest.approx(
        share * 0.017, rel=1e-9)


def test_a_share_of_a_share_of_anything_but_the_price_is_still_refused():
    sheet = _sheet(_row("power_fee", "fee_eur_per_mw_per_year", 100.0),
                   _row("pension", "percent_of", 5.0, applies_to="power_fee"),
                   _row("tax", "percent_of", 1.0, applies_to="pension"))
    with pytest.raises(ValueError, match=r"tax applies to unknown components \['pension'\]"):
        _regimes(sheet)


def test_a_discount_on_the_price_is_refused():
    sheet = _sheet(_row("power_fee", "fee_eur_per_mw_per_year", 100.0),
                   _row("rebate", "multiplier", 0.5, applies_to="wholesale"))
    with pytest.raises(ValueError, match=r"rebate applies to unknown components \['wholesale'\]"):
        _regimes(sheet)


POWER_PEAJES = [6606.205, 3935.625, 987.554, 686.109, 20.376, 13.971]
POWER_CARGOS = [1299.24, 650.162, 472.451, 472.451, 472.451, 216.54]
# Spain's power rates by period, the peajes' and the cargos', with the cargos
# discount scaling the cargos' power rates as well as their energy rates.
SPANISH_POWER = _sheet(
    *[_row("power_fee", "fee_eur_per_mw_per_year", rate, period=p) for p, rate in zip(P, POWER_PEAJES)],
    *[_row("system_charges_power_fee", "fee_eur_per_mw_per_year", rate, period=p)
      for p, rate in zip(P, POWER_CARGOS)],
    *[_row("system_charges_electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, CARGOS)],
    _row("system_charges_discount", "multiplier", 0.487875, e_min=1000, offpeak=(0.46, NA), consumer="iron_steel",
         applies_to="system_charges_power_fee, system_charges_electricity_fee"),
)


def test_power_rates_by_period_are_carried_by_period_and_the_discount_scales_them():
    regimes = {regime.name: regime for regime in _regimes(SPANISH_POWER)}
    base = regimes["h0-"]
    discounted = regimes["system_charges_discount_h0-_e1000-_op0.46-"]
    for p, peaje, cargo in zip(P, POWER_PEAJES, POWER_CARGOS):
        assert base.capacity_by_period[p] == pytest.approx(peaje + cargo)
        assert discounted.capacity_by_period[p] == pytest.approx(peaje + 0.487875 * cargo)
    # None of it is on p_nom as a flat rate, and none of it is energy.
    assert base.capacity_eur_per_mw_per_year == 0
    assert base.components["power_fee"][_tariff.CAPACITY_BY_PERIOD] == dict(zip(P, POWER_PEAJES))
    assert _tariff.BY_PERIOD not in base.components["power_fee"]


def test_a_component_mixing_power_and_energy_rates_by_period_is_refused():
    sheet = _sheet(_row("peaje", "fee_eur_per_mw_per_year", 6606.205, period="P1"),
                   _row("peaje", "fee_eur_per_mwh", 8.427, period="P2"))
    with pytest.raises(ValueError, match="rows by period mix"):
        _regimes(sheet)


def test_a_component_with_and_without_periods_is_refused():
    sheet = _sheet(_row("electricity_fee", "fee_eur_per_mwh", 8.427, period="P1"),
                   _row("electricity_fee", "fee_eur_per_mwh", 1.0))
    with pytest.raises(ValueError, match="rows with a period and rows without one"):
        _regimes(sheet)


def _write_spanish(path, periods_rows, sheet=SPANISH, order=None):
    sheet = sheet.assign(national_term=NA)
    settings = pd.DataFrame({"name": ["timezone", _tariff.CONTRACTED_POWER_ORDER],
                             "value": ["Europe/Madrid", order]})
    holidays = pd.DataFrame({"date": pd.to_datetime(SPANISH_CALENDAR["holidays"]), "name": "holiday"})
    periods = pd.DataFrame([{"period": row["period"],
                             "months": ", ".join(str(m) for m in row["months"]),
                             "daytypes": "|".join(row["daytypes"]),
                             "hour_from": row["hour_from"], "hour_to": row["hour_to"],
                             # as ESP.xlsx: P6 counts for the cargos discount's 46 % condition
                             "offpeak_weight": 1.0 if row["period"] == "P6" else 0.0} for row in periods_rows])
    with pd.ExcelWriter(path) as writer:
        sheet.to_excel(writer, sheet_name="tariff", index=False)
        settings.to_excel(writer, sheet_name="settings", index=False)
        holidays.to_excel(writer, sheet_name="holidays", index=False)
        periods.to_excel(writer, sheet_name="periods", index=False)


def test_the_period_calendar_is_read_from_the_periods_sheet(tmp_path):
    path = tmp_path / "ESP.xlsx"
    _write_spanish(path, SPANISH_CALENDAR["periods"])
    charges = _tariff.build_charges(path, "ESP")
    assert charges["period_calendar"] == SPANISH_CALENDAR
    assert _tariff.for_consumer(charges, "iron_steel")["period_calendar"] == SPANISH_CALENDAR


def test_a_period_the_calendar_has_no_hours_for_is_refused(tmp_path):
    path = tmp_path / "ESP.xlsx"
    _write_spanish(path, [{**row, "period": "P2"} if row["period"] == "P1" else row
                          for row in SPANISH_CALENDAR["periods"]])
    with pytest.raises(ValueError, match=r"names periods \['P1'\] that the periods sheet has no hours for"):
        _tariff.build_charges(path, "ESP")


def test_power_rates_by_period_need_the_order_the_contracted_powers_rise_in(tmp_path):
    path = tmp_path / "ESP.xlsx"
    _write_spanish(path, SPANISH_CALENDAR["periods"], sheet=SPANISH_POWER)
    with pytest.raises(ValueError, match="no contracted_power_order"):
        _tariff.build_charges(path, "ESP")
    _write_spanish(path, SPANISH_CALENDAR["periods"], sheet=SPANISH_POWER, order="P1, P2, P3, P4, P6")
    with pytest.raises(ValueError, match="must name each period of the periods sheet once"):
        _tariff.build_charges(path, "ESP")
    _write_spanish(path, SPANISH_CALENDAR["periods"], sheet=SPANISH_POWER, order="P1, P2, P3, P4, P5, P6")
    charges = _tariff.build_charges(path, "ESP")
    assert charges[_tariff.CONTRACTED_POWER_ORDER] == P
    assert _tariff.for_consumer(charges, "iron_steel")[_tariff.CONTRACTED_POWER_ORDER] == P


def test_a_tariff_without_power_rates_by_period_needs_no_order(tmp_path):
    path = tmp_path / "ESP.xlsx"
    _write_spanish(path, SPANISH_CALENDAR["periods"])
    assert _tariff.build_charges(path, "ESP")[_tariff.CONTRACTED_POWER_ORDER] is None


# -- Floors (min_eur_per_mwh): ESP's cargos after the discount and its steel
# excise, each at least 0.5 €/MWh imported.

SPANISH_FLOORS = _sheet(
    *[_row("system_charges_electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, CARGOS)],
    _row("ancillary_services", "fee_eur_per_mwh", 15.78),
    _row("system_charges_discount", "multiplier", 0.487875, e_min=1000, offpeak=(0.46, NA), consumer="iron_steel",
         applies_to="system_charges_electricity_fee", params="min_eur_per_mwh=0.5"),
    _row("excise", "percent_of", EXCISE, consumer="iron_steel",
         applies_to="system_charges_electricity_fee, ancillary_services", params="min_eur_per_mwh=0.5"),
)


def test_each_regime_carries_the_floors_that_hold_in_it():
    regimes = {regime.name: regime for regime in _regimes(SPANISH_FLOORS)}
    excise_floor = {"name": "excise", "components": ["excise"], "min_eur_per_mwh": 0.5, "floored_share": 1.0,
                    "surcharges": {}}
    # The excise's floor holds in every regime, the cargos' only with the discount,
    # and the excise is charged on the cargos' top-up too.
    assert regimes["h0-"].floors == [excise_floor]
    assert regimes["system_charges_discount_h0-_e1000-_op0.46-"].floors == [
        {"name": "system_charges_discount", "components": ["system_charges_electricity_fee"],
         "min_eur_per_mwh": 0.5, "floored_share": 1.0, "surcharges": {"excise": pytest.approx(EXCISE / 100)}},
        excise_floor]


def test_a_discount_with_a_floor_does_not_replace_its_base_regime():
    """The floor can make the discounted regime the dearer one."""
    sheet = _sheet(_row("fee", "fee_eur_per_mwh", 1.0),
                   _row("rebate", "multiplier", 0.1, applies_to="fee", params="min_eur_per_mwh=0.5"))
    assert [regime.name for regime in _regimes(sheet)] == ["h0-", "rebate_h0-_e1000-"]


def test_a_floor_on_a_rate_is_refused():
    sheet = _sheet(_row("fee", "fee_eur_per_mwh", 1.0),
                   _row("tax", "percent_of", 1.0, applies_to="fee"),
                   _row("other", "fee_eur_per_mwh", 1.0, params="min_eur_per_mwh=0.5"))
    sheet["params"] = sheet["params"].astype(object)
    with pytest.raises(ValueError, match="only a discount or a share"):
        _regimes(sheet)


def test_a_share_on_part_of_a_floored_discount_is_refused():
    sheet = _sheet(_row("fee_a", "fee_eur_per_mwh", 1.0), _row("fee_b", "fee_eur_per_mwh", 1.0),
                   _row("rebate", "multiplier", 0.5, applies_to="fee_a, fee_b", params="min_eur_per_mwh=0.5"),
                   _row("tax", "percent_of", 1.0, applies_to="fee_a"))
    with pytest.raises(NotImplementedError, match="part of the components"):
        _regimes(sheet)


def test_a_component_alike_in_every_regime_flat_and_by_period_moves_its_flat_rate():
    """ESP's excise for a standard consumer: one regime, so all of it is alike;
    its share of grid stability moves to the hourly fee, its share of the peajes stays by period."""
    sheet = _sheet(*[_row("electricity_fee", "fee_eur_per_mwh", rate, period=p) for p, rate in zip(P, PEAJES)],
                   _row("ancillary_services", "fee_eur_per_mwh", 15.78),
                   _row("excise", "percent_of", 5.0, applies_to="electricity_fee, ancillary_services"))
    index = pd.date_range("2025-01-07", periods=24, freq="h")
    charges = {"area": "ESP", "source": "test", "period_calendar": SPANISH_CALENDAR,
               **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, index)
    assert metadata["hourly_fee"]["components"]["excise"] == pytest.approx(0.05 * 15.78)
    (regime,) = metadata["grid"]["regimes"]
    assert regime["components"]["excise"][_tariff.BY_PERIOD] == pytest.approx(
        {p: 0.05 * rate for p, rate in zip(P, PEAJES)})
    assert regime["energy_by_period_eur_per_mwh"] == pytest.approx({p: 0.05 * rate for p, rate in zip(P, PEAJES)})



# ESP's electro-intensive aid is a grant paid after the bill, on the 60.25 % of
# the cargos that are eligible, which the plant must still bear at 0.5 €/MWh.
SPANISH_GRANT = SPANISH_FLOORS.copy()
SPANISH_GRANT["params"] = SPANISH_GRANT["params"].astype(object)
SPANISH_GRANT.loc[SPANISH_GRANT["component"] == "system_charges_discount", "params"] = \
    "min_eur_per_mwh=0.5; eligible_share=0.6025; grant=true"


def test_a_grants_floor_is_on_the_eligible_part_it_leaves_and_carries_no_surcharge():
    regimes = {regime.name: regime for regime in _regimes(SPANISH_GRANT)}
    floor = regimes["system_charges_discount_h0-_e1000-_op0.46-"].floors[0]
    # The 85 % comes off the eligible 60.25 % alone: 0.090375 of the full
    # cargos is left of it, of the 0.487875 the discount leaves.
    assert floor["floored_share"] == pytest.approx((0.6025 - 0.6025 * 0.85) / 0.487875)
    assert floor["surcharges"] == {}


def test_a_share_is_charged_on_the_bill_before_a_grant():
    """The excise is on the full cargos: the same in both regimes."""
    regimes = {regime.name: regime for regime in _regimes(SPANISH_GRANT)}
    base, granted = regimes["h0-"], regimes["system_charges_discount_h0-_e1000-_op0.46-"]
    full = {p: EXCISE / 100 * rate for p, rate in zip(P, CARGOS)}
    assert granted.components["excise"][_tariff.BY_PERIOD] == pytest.approx(full)
    assert base.components["excise"][_tariff.BY_PERIOD] == pytest.approx(full)
    # The cargos themselves are discounted all the same.
    assert granted.components["system_charges_electricity_fee"][_tariff.BY_PERIOD] == pytest.approx(
        {p: 0.487875 * rate for p, rate in zip(P, CARGOS)})


def test_without_a_grant_the_share_is_on_the_discounted_charges():
    regimes = {regime.name: regime for regime in _regimes(SPANISH_FLOORS)}
    granted = regimes["system_charges_discount_h0-_e1000-_op0.46-"]
    assert granted.components["excise"][_tariff.BY_PERIOD] == pytest.approx(
        {p: EXCISE / 100 * 0.487875 * rate for p, rate in zip(P, CARGOS)})


@pytest.mark.parametrize("params, match", [
    ("min_eur_per_mwh=0.5; eligible_share=0.4", "must lie between"),   # takes off more than is eligible
    ("eligible_share=0.6025", "only a discount with a min_eur_per_mwh"),
    ("grant=maybe", "must be true or false"),
])
def test_wrong_grant_params_are_refused(params, match):
    sheet = SPANISH_GRANT.copy()
    sheet.loc[sheet["component"] == "system_charges_discount", "params"] = params
    with pytest.raises(ValueError, match=match):
        _regimes(sheet)


def test_a_grant_on_a_share_is_refused():
    sheet = SPANISH_GRANT.copy()
    sheet.loc[sheet["component"] == "excise", "params"] = "grant=true"
    with pytest.raises(ValueError, match="only a discount may have"):
        _regimes(sheet)

wildcard_constraints:
    start_date=r"\d{8}",
    end_date=r"\d{8}",
    variant=r"dayahead|emissions|full",


rule retrieve_grid_data:
    output:
        # Not temp(): this file is the processed cache. It is keyed by the whole
        # run, so a re-run reuses it and a changed date range writes a new name
        # instead of invalidating anything.
        "resources/timeseries/{area}_grid_{variant}_{start_date}_{end_date}.parquet",
    log:
        "logs/retrieve_grid_data/{area}_{variant}_{start_date}_{end_date}.log",
    params:
        # Empty for an area with no price series — the script turns that into a
        # clear error rather than picking a source.
        market=lookup(dpath="areas/{area}/market", within=config, default=""),
        market_area=lookup(dpath="areas/{area}/market_area", within=config, default=""),
        eur_per_aud=config["nem"]["eur_per_aud"],
        eur_per_cad=config["canada"]["eur_per_cad"],
        eur_per_brl=config["ons"]["eur_per_brl"],
        pld_limits=config["ons"]["pld_limits"],
    resources:
        # ENTSO-E rate limit; harmless for NEM areas, which make no API calls.
        entsoe_api=2,
    script:
        "../scripts/grid/retrieve_grid_data.py"


rule build_electricity_charges:
    """One area's electricity charges, for every consumer its workbook names.

    Runs because build_national_charges asks for an area's YAML, and again
    whenever the workbook is saved, which rebuilds every charges parquet and
    reruns every national solve that reads it.
    """
    input:
        # One workbook per country. An area without one gets a file that leaves
        # its grid on the config's `grid` fees and charges nothing on consumption.
        workbook=optional("data/electricity_charges/{area}.xlsx"),
    output:
        # Generated and not committed (.gitignore); the workbook is the source.
        charges="resources/electricity_charges/{area}.yaml",
    log:
        "logs/build_electricity_charges/{area}.log",
    script:
        "../scripts/grid/build_electricity_charges.py"


rule build_national_charges:
    """One area's charges parquet for a period: what a national run reads.

    The hourly €/MWh on grid imports in the column `fee_per_mwh`, and the grid
    regimes, the charges on consumption and the connection costs in the
    parquet's metadata. The base time series stay as they are; a national run
    reads this file next to them, one per area it draws electricity in.
    """
    input:
        charges="resources/electricity_charges/{area}.yaml",
    params:
        # Which of the workbook's consumers the run is charged as.
        consumer=lookup(dpath="electricity_charges/consumer", within=config),
    output:
        "resources/electricity_charges/{area}_{start_date}_{end_date}.parquet",
    log:
        "logs/build_national_charges/{area}_{start_date}_{end_date}.log",
    script:
        "../scripts/grid/build_national_charges.py"

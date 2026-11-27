wildcard_constraints:
    scenario=r"[^/]+",
    run=r"[^/]+",


rule solve_network:
    input:
        # The run's rows are read back from here by the script: they say which
        # input series is the origin's, which the destination's, and the route.
        scenario_table=lookup(dpath="scenarios", within=config),
        assumptions_base=lookup(dpath="assumptions", within=config),
        assumptions_overlay=optional("config/overlays/{scenario}.yaml"),
        # The plant sits at the origin's own representative point, so multi-site
        # runs need no hand-placed demand site. The origin is where the run's
        # renewables are.
        regions=collect(
            "resources/shapes/{item.area}_geo.parquet",
            item=lookup(
                query="scenario == '{scenario}' and run == '{run}' and tech != 'grid'",
                within=scenarios_df,
            ),
        ),
        # A national run's charges: one parquet per area it draws electricity
        # in, its grid regimes, its charges on consumption and its connection
        # costs (see scripts/solve/national_fees.py). Every line of the run, any
        # tech, as a RES-only run pays the charges on consumption too. A proxy
        # run asks for none and keeps the assumptions' `grid` fees.
        charges=collect(
            "resources/electricity_charges/{item.area}_{item.start_date}_{item.end_date}.parquet",
            item=lookup(
                query="scenario == '{scenario}' and run == '{run}' and electricity_charges == 'national'",
                within=scenarios_df,
            ),
        ),
        # Every input series of the run, in the order its rows list them.
        timeseries=collect(
            "resources/timeseries/{item.area}_{item.tech}_{item.variant}_{item.start_date}_{item.end_date}.parquet",
            item=lookup(
                query="scenario == '{scenario}' and run == '{run}'",
                within=scenarios_df,
            ),
        ),
    output:
        network="results/{scenario}/.runs/{scenario}_{run}/outputs/{scenario}_{run}.nc",
    log:
        "logs/solve_network/{scenario}/{run}.log",
    # HiGHS's threads; a machine's profile sets its own with `set-threads`.
    threads: 4
    resources:
        # Peak seen ~5 GB with HiPO (see the memory note in res_cf.smk).
        mem_mb=5000,
    script:
        "../scripts/solve/solve_network.py"

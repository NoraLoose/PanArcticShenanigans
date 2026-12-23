# GLORYS's sea-ice energy budget and ocean kinetic energy under the ice by region (validation/glorys.jl
# glorys_sea_ice_energetics!, diagnostics/sea_ice_energetics.jl), every day of a run (or --from up to, not including,
# --to), for analysis/sea_ice_energetics.jl to put beside the run's. Kept in
# <validation_dir>/GLORYS/sea_ice_energetics/<set>/<day>.jld2, shared by all runs; days already there are skipped.
#
#   julia --project=. analysis/glorys_sea_ice_energetics.jl --run config.toml
#   julia --project=. analysis/glorys_sea_ice_energetics.jl --from 2005-09-01 --to 2005-11-01
#
# Reads per day siconc, sithick, usi, vsi (2-D) and uo, vo (3-D) over the analyses' domain-wide box (43°N to the pole;
# downloads the days not on disk) and ERA5's 10 m winds (3-hourly, downloaded beforehand by
# panarctic-tools/sandbox/download_era5_winds.jl, as for analysis/wind_stress_over_ice.jl). Ice–ocean drag 5e-3 against
# its 0.5 m level (LIM2, as the drift split), air–ice drag 1.63e-3. No GPU.

include("../validation_config.jl")

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/sea_ice_energetics.jl")
include("../diagnostics/reanalysis_winds.jl")
include("../validation/glorys.jl")

glorys_energetics_run = command_line_option("run")
glorys_energetics_days = if !isnothing(glorys_energetics_run)
    run_toml = TOML.parsefile(glorys_energetics_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

glorys_sea_ice_energetics!(glorys_energetics_days; settings = sea_ice_settings(validation),
                           set_names = region_set_names(validation))

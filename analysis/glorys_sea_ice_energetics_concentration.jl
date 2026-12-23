# GLORYS's sea-ice energy budget by ice-concentration class (validation/glorys.jl
# glorys_sea_ice_energetics_by_concentration!, diagnostics/sea_ice_energetics.jl), every day of a run (or --from up to,
# not including, --to), for analysis/sea_ice_energetics_concentration.jl to put beside the run's. Kept in
# <validation_dir>/GLORYS/sea_ice_energetics_concentration/conc/<day>.jld2, shared by all runs.
#
#   julia --project=. analysis/glorys_sea_ice_energetics_concentration.jl --run config.toml
#
# Same inputs as analysis/glorys_sea_ice_energetics.jl (siconc, sithick, usi, vsi, uo and vo of the top level; ERA5
# winds), so about as long. No GPU.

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

glorys_concentration_run = command_line_option("run")
glorys_concentration_days = if !isnothing(glorys_concentration_run)
    run_toml = TOML.parsefile(glorys_concentration_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

glorys_sea_ice_energetics_by_concentration!(glorys_concentration_days; settings = sea_ice_settings(validation))

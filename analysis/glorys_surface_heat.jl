# GLORYS's heat to lose before freezing and near-surface T and S by region (diagnostics/surface_heat.jl,
# validation/glorys.jl glorys_surface_heat!), every day of a run (or --from up to, not including, --to), from its daily
# 3-D T and S over the analyses' domain-wide box. Kept in <validation_dir>/GLORYS/surface_heat/<set>/<day>.jld2, shared
# by all runs; days already there are skipped. plotting/surface_heat.jl draws it with the runs' (analysis/surface_heat.jl).
#
#   julia --project=. analysis/glorys_surface_heat.jl --run config.toml
#   julia --project=. analysis/glorys_surface_heat.jl --from 2005-09-01 --to 2005-11-01
#
# Downloads the days of thetao and so not on disk (large). No GPU.

include("../validation_config.jl")

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/surface_heat.jl")
include("../validation/glorys.jl")

glorys_heat_run = command_line_option("run")
glorys_heat_days = if !isnothing(glorys_heat_run)
    run_toml = TOML.parsefile(glorys_heat_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

glorys_surface_heat!(glorys_heat_days; set_names = region_set_names(validation))

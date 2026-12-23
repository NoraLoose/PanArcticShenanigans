# GLORYS's ice drift split by region (validation/glorys.jl glorys_sea_ice_drift_split!, diagnostics/sea_ice_drift_split.jl),
# every day of a run (or --from up to, not including, --to): ice speed = current along the drift + slip along the drift,
# with the current of its top level (0.5 m, what its ice drags against) and, in the fields ending `_top_cell`, the current
# averaged over the top --top-depth metres (the thickness of the model's top cell), so the two models' currents compare
# over the same depth. Kept in <validation_dir>/GLORYS/sea_ice_drift_split/<set>/<day>.jld2, shared by all runs; days
# already there are skipped (all are computed again if --top-depth changes). plotting/sea_ice_drift_split.jl draws it
# with the runs' (analysis/sea_ice_drift_split.jl).
#
#   julia --project=. analysis/glorys_sea_ice_drift_split.jl --run config.toml --top-depth 8.5
#   julia --project=. analysis/glorys_sea_ice_drift_split.jl --from 2005-09-01 --to 2005-11-01 --top-depth 8.5
#
# Reads per day siconc, usi, vsi (2-D) and uo, vo (3-D) over the analyses' domain-wide box (43°N to the pole); downloads
# the days not on disk (the 3-D files are large). Needs the GLORYS 3-D file of the first day for its grid. No GPU.

include("../validation_config.jl")

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../validation/glorys.jl")

glorys_drift_top_depth = command_line_option("top-depth")
isnothing(glorys_drift_top_depth) && error("--top-depth: the thickness (m) of the model's top cell, e.g. 8.5")
glorys_drift_top_depth = parse(Float64, glorys_drift_top_depth)

glorys_drift_run = command_line_option("run")
glorys_drift_days = if !isnothing(glorys_drift_run)
    run_toml = TOML.parsefile(glorys_drift_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

glorys_sea_ice_drift_split!(glorys_drift_days; settings = sea_ice_settings(validation),
                            set_names = region_set_names(validation), top_depth = glorys_drift_top_depth)

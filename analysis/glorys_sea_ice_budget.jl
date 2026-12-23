# GLORYS's ice volume budget by region, every day of a run (or --from up to, not including, --to): its volume and the
# ice carried across each region's edges, from its daily means of siconc, sithick, usi, vsi, with the same code as the
# model's (validation/glorys.jl glorys_sea_ice_budget!, diagnostics/sea_ice_transport.jl). Kept in
# <validation_dir>/GLORYS/sea_ice_budget/<set>/<day>.jld2, shared by all runs; days already there are skipped.
# plotting/sea_ice_budget.jl draws it with the runs' budgets (analysis/sea_ice_regional_budget.jl).
#
#   julia --project=. analysis/glorys_sea_ice_budget.jl --run config.toml
#   julia --project=. analysis/glorys_sea_ice_budget.jl --from 2005-09-01 --to 2005-11-01
#
# Downloads what is missing: four 2-D daily files per day over the analyses' domain-wide box (43°N to the pole), small.
# Needs the GLORYS 3-D file of the first day for its grid (there after analysis/validation_diagnostics.jl GLORYS --run).
# No GPU.

include("../validation_config.jl")

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../validation/glorys.jl")

glorys_budget_run = command_line_option("run")
glorys_budget_days = if !isnothing(glorys_budget_run)
    run_toml = TOML.parsefile(glorys_budget_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

glorys_sea_ice_budget!(glorys_budget_days; set_names = region_set_names(validation))

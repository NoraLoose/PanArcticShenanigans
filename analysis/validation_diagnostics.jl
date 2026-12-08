# Diagnostics of a validation dataset (validation.toml [datasets]), computed with the same code and settings as a run's,
# each on the dataset's own grid: content and T, S profiles (diagnostics/, validation.toml [ocean_content]) over the
# columns inside the model domain (domain.jl), kept in <validation_dir>/<dataset>/<family>/<set>/; for GLORYS also its
# sea ice (diagnostics/sea_ice.jl, validation.toml [sea_ice]) on the days of [sea_ice] every_days, and with --run the
# transports through the run's sections (transports.jl, the config's [transports]), kept in
# <validation_dir>/GLORYS/transports/. The NOAA/NSIDC CDR is compared with each run on the run's own columns
# (analysis/sea_ice_diagnostics.jl), not here. Both are shared by all runs; what is already there is skipped (the contents
# are computed again if the settings changed).
#
#   julia +1.13 --project=. analysis/validation_diagnostics.jl WOA23
#   julia +1.13 --project=. analysis/validation_diagnostics.jl TSAR
#   julia +1.13 --project=. analysis/validation_diagnostics.jl UDASH [--run config.toml]   (all years, or the run's within them)
#   julia +1.13 --project=. analysis/validation_diagnostics.jl GLORYS --run config.toml
#   julia +1.13 --project=. analysis/validation_diagnostics.jl GLORYS --from 1993-01-01 --to 1993-03-01
#   julia +1.13 --project=. analysis/validation_diagnostics.jl Kartverket --run config.toml   (the download only)
#
# GLORYS: the days of a run (--run: its config's start_date to end_date), with the transports through its sections; or
# the contents and profiles only, from --from up to, not including, --to. The contents and profiles are of GLORYS's
# daily means, or of its monthly means of the months those days are in (validation.toml [datasets.GLORYS] means);
# the transports always of its daily means.
# Needs no GPU and no model run; downloads what is missing (validation/<dataset>.jl).

include("../validation_config.jl")   # validation, validation_dir, the paths and settings

dataset = isempty(ARGS) || startswith(first(ARGS), "--") ?
          error("Which dataset? One of $(join(dataset_names, ", ")): analysis/validation_diagnostics.jl <dataset>") :
          first(ARGS)
options = dataset_options(dataset)

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../validation/glorys.jl")
include("../validation/woa23.jl")
include("../validation/tsar.jl")
include("../validation/udash.jl")

settings  = content_settings(validation)
set_names = region_set_names(validation)

# The run's config (--run), if any
run_file   = command_line_option("run")
run_config = isnothing(run_file) ? nothing : TOML.parsefile(run_file)

# The days of GLORYS's daily means: those of the run, or --from up to --to
function glorys_days()
    if !isnothing(run_config)
        from, to = DateTime(run_config["time"]["start_date"]), DateTime(run_config["time"]["end_date"])
    else
        from, to = command_line_option("from"), command_line_option("to")
        (isnothing(from) || isnothing(to)) && error("GLORYS needs --run config.toml, or --from and --to")
        from, to = DateTime(from), DateTime(to)
    end
    return collect(Date(from):Day(1):Date(to - Millisecond(1)))
end

if dataset == "GLORYS"
    days = glorys_days()
    glorys_ocean_diagnostics!(days; settings, set_names)
    glorys_sea_ice_diagnostics!(sea_ice_days(days); settings = sea_ice_settings(validation), set_names,
                                grid_date = first(days))
    isnothing(run_config) ? @info("No --run config: no transports (they are through a run's sections)") :
                            glorys_transports!(days, run_config)
elseif dataset == "WOA23"
    woa23_ocean_diagnostics!(options["decades"]; settings, set_names)
elseif dataset == "UDASH"
    udash_years = first(options["years"]):last(options["years"])   # validation.toml's, within UDASH's 1980–2015
    years = isnothing(run_config) ? udash_years : filter(in(udash_years), unique(year.(glorys_days())))
    isempty(years) ? @info("UDASH: none of the run's years in $(first(udash_years))–$(last(udash_years)), nothing to do") :
                     udash_ts_profiles!(options, years; set_names)
elseif dataset == "TSAR"
    tsar_ts_profiles!(options; set_names)
elseif dataset == "Kartverket"
    # Only the download: the comparison is with each run's hourly free surface (analysis/tide_gauges.jl). For a cluster
    # whose compute nodes have no internet: run this on a login node first.
    isnothing(run_config) && error("Kartverket needs --run config.toml: the stations' observations of the run's years")
    include("../validation/kartverket.jl")
    for s in kartverket_stations(String.(options["stations"])), y in unique(year.(glorys_days()))
        kartverket_year_file(s.code, y)
    end
elseif dataset == "NOAA_CDR"
    @info "The NOAA/NSIDC CDR is compared with each run on its own columns: analysis/sea_ice_diagnostics.jl <config>"
else
    error("No diagnostics for dataset $dataset yet: add validation/$(lowercase(dataset)).jl and a branch here")
end

# Everything needed to compare a run with the validation datasets, in one command (see validation/README.md):
#
#   julia +1.13 --project=. analysis/compare_with_validation.jl [config.toml]
#   julia +1.13 --project=. analysis/compare_with_validation.jl config_a.toml config_b.toml ...   (several runs)
#   julia +1.13 --project=. analysis/compare_with_validation.jl config_a.toml config_b.toml --colors red,royalblue
#   julia +1.13 --project=. analysis/compare_with_validation.jl config.toml --from 1993-01-01 --to 1993-02-01
#       (the period of the mean profiles; by default all of the runs' days)
#
# Runs only the steps whose results are missing or out of date, each with its own script (which can also be run alone):
#   1. the validation datasets' contents and profiles, if not there yet (analysis/validation_diagnostics.jl WOA23, TSAR,
#      and UDASH for the run's years within validation.toml's)
#   2. GLORYS on the run's days: contents and profiles (of its daily or monthly means, validation.toml), sea ice (on the
#      days of [sea_ice] every_days) and transports (analysis/validation_diagnostics.jl GLORYS --run)
#   3. the run's contents and profiles, if missing or older than its output (analysis/ocean_diagnostics.jl), and its sea
#      ice, with the NOAA/NSIDC CDR's on the same columns (analysis/sea_ice_diagnostics.jl)
#   4. the figures (in figure_dir): plotting/ocean_content.jl, plotting/ts_profiles.jl, plotting/sea_ice.jl,
#      plotting/gateway_transports.jl, and analysis/tsubouchi_comparison.jl if the run overlaps Tsubouchi et al.'s
#      Sep 2005 - Aug 2006
# With several runs, all four steps are done for each run (its own figures), and then the regional figures show them all
# together (in a folder compare_<experiment>_<experiment>... in the figure folder). Needs no GPU. Each step is a separate Julia process, so a
# step that fails leaves the results of the others. With PANARCTIC_IN_PROCESS=true (the tests, test/runtests.jl), the
# steps run in this Julia process instead, each in a module of its own, so that the packages load and compile only once.

include("../config.jl")
include("../transports.jl")
include("../validation_config.jl")

using Dates

repo = joinpath(@__DIR__, "..")
config_files = filter(endswith(".toml"), ARGS)
figures_wanted = !("--no-figures" in ARGS)
period_options = [x for name in ("from", "to") if !isnothing(command_line_option(name))   # of the mean profiles
                  for x in ("--$name", command_line_option(name))]

in_process = get(ENV, "PANARCTIC_IN_PROCESS", "false") == "true"

# Run `script` (relative to the repository) with the command-line arguments `args`: in a Julia process of its own, or
# with PANARCTIC_IN_PROCESS=true in a new module of this process, with ARGS set to `args` while it runs
function run_script(script, args...)
    path = joinpath(repo, script)
    in_process || return run(`$(Base.julia_cmd()) --project=$repo $path $args`)
    arguments = copy(ARGS)
    empty!(ARGS); append!(ARGS, args)
    try
        mod = Module(Symbol(splitext(basename(script))[1]))
        Core.eval(mod, :(include(path) = Base.include($mod, path)))
        Base.include(mod, path)
    finally
        empty!(ARGS); append!(ARGS, arguments)
    end
    return nothing
end

function step(description, script, args...)
    @info "$description: $script $(join(args, " "))"
    run_script(script, args...)
end

set_names = region_set_names(validation)
has(dataset, set, period; families = ("ocean_content", "ts_profiles")) =
    all(isfile(period_file(dataset, family, set, period)) for family in families)

if length(config_files) > 1
    # Several runs: everything for each (this script, one run at a time), then the content, profile and sea-ice figures
    # of all
    for file in config_files
        run_script("analysis/compare_with_validation.jl", file, (figures_wanted ? String[] : ["--no-figures"])...,
                   period_options...)
    end
    colors = command_line_option("colors")
    # The sea-ice figure only if every run has its sea ice (a run without sea ice would stop plotting/sea_ice.jl);
    # each run's file as read_run (plotting/runs.jl) finds it
    run_sea_ice_files = [joinpath(isempty(get(paths, "diagnostics_dir", "")) ? paths["output_dir"] : paths["diagnostics_dir"],
                                  get(TOML.parsefile(file), "experiment", ""), "sea_ice_$(lowercase(set)).jld2")
                         for file in config_files, set in set_names]
    with_sea_ice = all(isfile, run_sea_ice_files)
    with_sea_ice || @info "Not every run has its sea ice ($(join(filter(!isfile, run_sea_ice_files), ", "))): no combined sea-ice figure"
    for script in ("ocean_content.jl", "ts_profiles.jl", "sea_ice.jl")
        script == "sea_ice.jl" && !with_sea_ice && continue
        run_script(joinpath("plotting", script), config_files..., (isnothing(colors) ? String[] : ["--colors", colors])...,
                   (script == "ts_profiles.jl" ? period_options : String[])...)
    end
    @info "Each run's figures in its figure folder; those of all $(length(config_files)) runs in the compare_... folder"
else
    run_days = Date(config["time"]["start_date"]):Day(1):Date(DateTime(config["time"]["end_date"]) - Millisecond(1))

    # Sea ice: files computed with another extent threshold (validation.toml [sea_ice]) are out of date, the run's as
    # well as GLORYS's (whose day files are then deleted and computed again by save_dataset_regions)
    ice_extent_threshold = sea_ice_settings(validation).extent_threshold
    stored_extent_threshold(path) = isfile(path) ? jldopen(f -> haskey(f, "extent_threshold") ? f["extent_threshold"] : nothing, path) :
                                                   nothing

    # 1. Datasets that do not depend on the run
    haskey(validation["datasets"], "WOA23") &&
        !all(has("WOA23", set, decade) for set in set_names, decade in keys(dataset_options("WOA23")["decades"])) &&
        step("WOA23 climatologies", "analysis/validation_diagnostics.jl", "WOA23")
    haskey(validation["datasets"], "TSAR") && "TSAR" in set_names && isempty(period_files("TSAR", "ts_profiles", "TSAR")) &&
        step("TSAR observed profiles", "analysis/validation_diagnostics.jl", "TSAR")

    # UDASH: the run's years within validation.toml's (UDASH ends in 2015)
    udash_years = haskey(validation["datasets"], "UDASH") ?
                  filter(in(first(dataset_options("UDASH")["years"]):last(dataset_options("UDASH")["years"])),
                         unique(year.(run_days))) : Int[]
    !isempty(udash_years) && !all(has("UDASH", set, y; families = ("ts_profiles",)) for set in set_names, y in udash_years) &&
        step("UDASH profiles of the run's years", "analysis/validation_diagnostics.jl", "UDASH", "--run", config_file)

    # 2. GLORYS on the run's days
    glorys_done = all(has(glorys_folder(), set, glorys_period_name(p))
                      for set in set_names, p in glorys_periods(run_days)) &&
                  all(isfile(period_file("GLORYS", "sea_ice", set, string(day))) for set in set_names, day in sea_ice_days(run_days)) &&
                  (isempty(sea_ice_days(run_days)) ||
                   all(stored_extent_threshold(regions_file("GLORYS", "sea_ice", set)) == ice_extent_threshold for set in set_names)) &&
                  all(isfile(joinpath(glorys_transport_dir(config), "$day.jld2")) for day in run_days)
    haskey(validation["datasets"], "GLORYS") && !glorys_done &&
        step("GLORYS on the run's days", "analysis/validation_diagnostics.jl", "GLORYS", "--run", config_file)

    # 3. The run's contents and profiles
    outdated(file) = !isfile(file) || mtime(file) < mtime(ocean_output_file)
    isfile(ocean_output_file) || error("No model output $ocean_output_file: run panarctic.jl $config_file first")
    any(outdated(file(set)) for set in set_names, file in (ocean_content_file, ts_profiles_file)) &&
        step("The run's contents and profiles", "analysis/ocean_diagnostics.jl", config_file)
    # analysis/sea_ice_diagnostics.jl writes the run's sea_ice_<set>.jld2 last, after its comparison with the NOAA/NSIDC
    # CDR, so a comparison that failed (e.g. a download) leaves them missing and the step is done again
    ice_outdated(file) = !isfile(file) || mtime(file) < mtime(sea_ice_output_file) ||
                         stored_extent_threshold(file) != ice_extent_threshold
    isfile(sea_ice_output_file) && any(ice_outdated(sea_ice_file(set)) for set in set_names) &&
        step("The run's sea ice", "analysis/sea_ice_diagnostics.jl", config_file)

    # The run's hourly free surface against the tide gauges, if the run wrote it ([output] free_surface_hours)
    tide_gauge_file = joinpath(run_diagnostics_dir, "tide_gauges.jld2")
    haskey(validation["datasets"], "Kartverket") && isfile(free_surface_output_file) &&
        (!isfile(tide_gauge_file) || mtime(tide_gauge_file) < mtime(free_surface_output_file)) &&
        step("The run's free surface against the tide gauges", "analysis/tide_gauges.jl", config_file)

    # 4. Figures
    if figures_wanted
        step("Content figures", "plotting/ocean_content.jl", config_file)
        step("Profile figures", "plotting/ts_profiles.jl", config_file, period_options...)
        isfile(sea_ice_output_file) ? step("Sea-ice figures", "plotting/sea_ice.jl", config_file) :
                                      @info "No sea-ice output ($sea_ice_output_file): no sea-ice figures"
        isfile(transport_output_file) ? step("Gateway transports", "plotting/gateway_transports.jl", config_file) :
                                        @info "No online transports ($transport_output_file): no gateway figure"
        isfile(tide_gauge_file) ? step("Tide gauges", "plotting/tide_gauges.jl", config_file) :
                                  @info "No tide-gauge comparison ($tide_gauge_file): no tide-gauge figure"
        first(run_days) < Date(2006, 9, 1) && last(run_days) ≥ Date(2005, 9, 5) && isfile(transport_output_file) &&
            step("Against Tsubouchi et al. (2018)", "analysis/tsubouchi_comparison.jl", config_file)
        @info "Figures in $figure_dir"
    end
end

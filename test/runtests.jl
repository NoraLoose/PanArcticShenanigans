# The tests: the model (panarctic.jl) on the CPU, the analysis, the validation and the figures, all on small synthetic
# data (test/synthetic_data.jl), so they need no GPU, no downloads and no accounts.
#
#   julia --project=. test/runtests.jl                               every group, one after the other (about an hour)
#   PANARCTIC_TESTS=unit,model julia --project=. test/runtests.jl    some groups only
#
# The groups, each a job of its own on GitHub (.github/workflows/CI.yml), so that they run in parallel:
#
#   unit             unit tests (test/unit.jl), and the validation datasets' diagnostics that need no run
#   model            the main run (test/configs/ci.toml), the offline transports
#   variant          the other options of panarctic.jl (test/configs/ci_variant.toml), the offline transports
#   validation       compare_with_validation.jl for the main run
#   validation_runs  compare_with_validation.jl for the main run and the variant together (two runs)
#   figures          the plotting scripts, on the main run
#   restart          the main run's restart from its day-2 checkpoint (ci_restart.toml)
#   restart_variant  the variant's restart from its day-2 checkpoint (ci_variant_restart.toml)
#
# The restarts come last, as they append to the runs' output, which the other groups expect as the runs left it. Each
# runs the model once (one Julia process): a job that ran it twice compiled it twice and took up to 50 minutes.
#
# Nearly all of a group's time is compiling, about 15 minutes for the model: model time costs little. So each model run
# is made once (model_run): on GitHub by the jobs of the groups model and variant, whose output the other jobs download
# (PANARCTIC_KEEP_OUTPUT), and locally by the first group that needs it. compare_with_validation.jl runs its steps in its
# own process (PANARCTIC_IN_PROCESS), so that they compile once.
#
# Each script runs as its own Julia process, with the command line a user would type, so this also checks the scripts
# end to end. With `julia --code-coverage=@<repo>` the scripts' coverage is recorded too (the processes inherit it).
# Everything goes to PANARCTIC_TEST_DIR (default test/work): the synthetic data (kept between runs), the output, figures
# and validation diagnostics (cleared at the start; the output not with PANARCTIC_KEEP_OUTPUT=true).

include("common.jl")   # repo, work, julia(), the folders of the run outputs
const all_groups = ["unit", "model", "variant", "validation", "validation_runs", "figures", "restart", "restart_variant"]
const groups = split(get(ENV, "PANARCTIC_TESTS", join(all_groups, ",")), ",")
issubset(groups, all_groups) || error("PANARCTIC_TESTS = $(join(groups, ",")): some of $(join(all_groups, ", "))")
const keep_output = get(ENV, "PANARCTIC_KEEP_OUTPUT", "false") == "true"
setup_test_folders!(get(ENV, "PANARCTIC_TEST_DIR", joinpath(@__DIR__, "work")); synthetic = "true", keep_output)

# The model runs that the other groups analyse, ci (the main run) and ci_variant, each made once: true if it succeeded.
# With PANARCTIC_KEEP_OUTPUT=true (the analysis jobs on GitHub, which download the output of the model jobs) a run whose
# output is already there is not made again.
const model_runs = Dict{String, Bool}()
model_run(name) = get!(model_runs, name) do
    if keep_output && isfile(joinpath(output(name), "arctic_ocean.jld2"))
        @info "The output of $name is already there ($(output(name))): not run again"
        return true
    end
    return julia("panarctic.jl", config(name))
end

@testset "PanArcticShenanigans" begin

"unit" in groups && @testset "Unit tests" begin
    @test julia("test/unit.jl", config("ci"))

    @testset "Validation datasets without a run" begin
        # GLORYS's monthly means, from --from to --to (no run, so no transports)
        monthly = joinpath(work, "validation_monthly.toml")
        write(monthly, replace(read(joinpath(repo, "validation.toml"), String), r"means = \"daily\"" => "means = \"monthly\""))
        env = ("PANARCTIC_VALIDATION" => monthly,)
        @test julia("analysis/validation_diagnostics.jl", "GLORYS", "--from", "2005-09-05", "--to", "2005-09-07"; env)
        @test isfile(joinpath(work, "validation", "GLORYSMonthly", "ocean_content", "pan", "2005-09.jld2"))
        @test isfile(joinpath(work, "validation", "GLORYSMonthly", "ts_profiles", "tsar", "2005-09.jld2"))
        @test !julia("analysis/validation_diagnostics.jl", "GLORYS")      # needs --run, or --from and --to
        @test !julia("analysis/validation_diagnostics.jl", "NOWHERE")     # not in validation.toml
        @test !julia("analysis/validation_diagnostics.jl")                # which dataset?
    end
end

"model" in groups && @testset "Model" begin
    @testset "Run (panarctic.jl)" begin
        @test model_run("ci")
        for file in ("arctic_ocean.jld2", "arctic_sea_ice.jld2", "arctic_transports.jld2", "monitor.csv",
                     "config.toml", "paths.toml", "sections.toml")
            @test isfile(joinpath(output("ci"), file))
        end
        @test isfile(joinpath(output("ci"), "arctic_checkpoint_iteration144.jld2"))   # day 2
        ocean = joinpath(output("ci"), "arctic_ocean.jld2")
        @test saved_times(ocean) == 5                        # the initial state and four 12-hour averages
        @test all_finite(ocean, "T") && all_finite(ocean, "S") && all_finite(ocean, "u")
        T, S = last_saved(ocean, "T"), last_saved(ocean, "S")
        @test -3 < minimum(T) && maximum(T) < 25
        @test 0 ≤ minimum(S) && maximum(S) < 40
        @test all_finite(joinpath(output("ci"), "arctic_sea_ice.jld2"), "h")
        h = last_saved(joinpath(output("ci"), "arctic_sea_ice.jld2"), "h")
        @test 0 ≤ minimum(h) && maximum(h) < 10
        free_surface = joinpath(output("ci"), "arctic_free_surface.jld2")   # [output] free_surface_hours = 3
        @test isfile(free_surface) && saved_times(free_surface) == 17            # the initial state and 16 3-hour means
        @test all_finite(free_surface, "η")
        jldopen(joinpath(output("ci"), "arctic_transports.jld2")) do transports
            @test transports["metadata/units"]["volume"] == "Sv"
            @test haskey(transports, "sections/fram_strait/u_faces")
        end
    end

    @testset "Offline transports" begin
        @test julia("analysis/transports.jl", config("ci"))
        @test isfile(joinpath(output("ci"), "arctic_transports_offline.jld2"))
        @test julia("analysis/compare_transports.jl", output("ci"), output("ci"))
        @test !julia("analysis/compare_transports.jl", output("ci"))      # needs two folders
    end
end

"variant" in groups && @testset "Other options of panarctic.jl" begin
    ocean = joinpath(output("ci_variant"), "arctic_ocean.jld2")
    @testset "Run" begin
        @test model_run("ci_variant")
        @test isfile(ocean) && saved_times(ocean) == 3                            # the initial state and two daily averages
        @test all_finite(ocean, "T") && all_finite(ocean, "S")
        @test isfile(joinpath(output("ci_variant"), "arctic_checkpoint_iteration36.jld2"))    # 12 hours
        @test isfile(joinpath(output("ci_variant"), "arctic_checkpoint_iteration144.jld2"))   # day 2, where the restart starts
        @test !isfile(joinpath(output("ci_variant"), "arctic_transports.jld2"))   # online = false
        @test !isfile(joinpath(output("ci_variant"), "monitor.csv"))              # monitor_hours = 0
    end

    @testset "Offline transports" begin
        @test julia("analysis/transports.jl", config("ci_variant"))               # the three chosen sections
        @test isfile(joinpath(output("ci_variant"), "arctic_transports_offline.jld2"))
    end
end

in_process = ("PANARCTIC_IN_PROCESS" => "true",)   # compare_with_validation.jl: its steps in its own process

"validation" in groups && @testset "Validation of one run" begin
    @test model_run("ci")
    @testset "compare_with_validation.jl" begin
        @test julia("analysis/compare_with_validation.jl", config("ci"); env = in_process)
        validation = joinpath(work, "validation")
        @test isfile(joinpath(validation, "WOA23", "ocean_content", "pan", "A5B4.jld2"))
        @test isfile(joinpath(validation, "WOA23", "ts_profiles", "tsar", "8594.jld2"))   # a decade without monthly ones
        @test isfile(joinpath(validation, "GLORYS", "ts_profiles", "tsar", "2005-09-05.jld2"))
        @test isfile(joinpath(validation, "GLORYS", "sea_ice", "pan", "2005-09-06.jld2"))        # a day of every_days
        @test length(readdir(joinpath(validation, "GLORYS", "transports"))) == 1
        @test isfile(joinpath(validation, "TSAR", "ts_profiles", "tsar", "1970-2017.jld2"))
        @test isfile(joinpath(validation, "UDASH", "ts_profiles", "pan", "2005.jld2"))           # the run's year
        @test isfile(joinpath(output("ci"), "ocean_content_pan.jld2"))
        @test isfile(joinpath(output("ci"), "ts_profiles_tsar.jld2"))
        @test isfile(joinpath(output("ci"), "sea_ice_pan.jld2"))
        @test !isfile(joinpath(output("ci"), "sea_ice_cdr_pan.jld2"))   # 12-hour averages: no comparison with the CDR
        @test isfile(joinpath(output("ci"), "tsubouchi_comparison.md"))
        # The tide gauges (synthetic Kartverket), against the run's 3-hour free surface, without pressure on the ocean
        jldopen(joinpath(output("ci"), "tide_gauges.jld2")) do file
            @test length(file["codes"]) == 12 && file["window_hours"] == 3 && file["inverse_barometer_removed"]
            @test size(file["η_model"]) == (16, 12) && all(isfinite, file["η_model"]) && all(isfinite, file["inverse_barometer"])
            @test isnan(file["residual"][11, 1]) && count(isnan, file["residual"]) == 2   # Vardø's gap, 6–12 on the 6th
            @test all(h -> h.n ≥ 14 && isfinite(h.r), file["hourly"])
        end
        for figure in ("heat_content_pan.png", "freshwater_content_tsar.png", "temperature_profiles_pan.png",
                       "salinity_profiles_tsar.png", "sea_ice_extent_pan.png", "sea_ice_speed_tsar.png",
                       "gateway_transports.png", "tsubouchi_comparison.png", "tide_gauges.png")
            @test isfile(joinpath(figures("ci"), figure))
        end
        @test julia("plotting/tide_gauges.jl", config("ci"), "--from", "2005-09-06", "--to", "2005-09-07")   # a storm
        @test isfile(joinpath(figures("ci"), "tide_gauges_2005-09-06_2005-09-07.png"))
        @test !julia("plotting/tide_gauges.jl", config("ci"), "--from", "2006-01-01")                    # outside the run
        # Everything is there now: a second call computes nothing, and without figures stops there
        @test julia("analysis/compare_with_validation.jl", config("ci"), "--no-figures"; env = in_process)
    end
    @testset "--output-dir" begin
        # A run read from its own folder: the reports and figures go there too
        @test julia("plotting/sea_ice.jl", config("ci"), "--output-dir", output("ci"))
        @test isfile(joinpath(output("ci"), "sea_ice_extent_pan.png")) && isfile(joinpath(output("ci"), "sea_ice_pan.md"))
        @test !julia("plotting/sea_ice.jl", config("ci"), "--output-dir")                               # no folder
        @test !julia("plotting/sea_ice.jl", config("ci"), "--output-dir", joinpath(work, "no_such_run"))
        # With diagnostics_dir set, --output-dir still reads the run's diagnostics from its own folder (no file is in
        # diagnostics_dir/ci, so reading from there would fail)
        paths_with_diagnostics = joinpath(work, "paths_with_diagnostics.toml")
        open(paths_with_diagnostics, "w") do io
            paths = TOML.parsefile(ENV["PANARCTIC_PATHS"])
            paths["paths"]["diagnostics_dir"] = joinpath(work, "diagnostics_elsewhere")
            TOML.print(io, paths)
        end
        rm(joinpath(output("ci"), "sea_ice_pan.md"); force = true)
        @test julia("plotting/sea_ice.jl", config("ci"), "--output-dir", output("ci");
                    env = ("PANARCTIC_PATHS" => paths_with_diagnostics,))
        @test isfile(joinpath(output("ci"), "sea_ice_pan.md"))
    end
    @testset "GLORYS over the domain" begin
        # The domain-wide files (synthetic here), one per variable and day; a second call finds them all
        @test julia("analysis/download_glorys.jl", "--from", "2005-09-05", "--to", "2005-09-06",
                    "--variables", "temperature,free_surface")
        @test julia("analysis/download_glorys.jl", "--from", "2005-09-05", "--to", "2005-09-06",
                    "--variables", "temperature,free_surface", "--dry-run")
    end
    @testset "Mean circulation in layers" begin
        # GLORYS's u, v files of the days (the GLORYS transports of compare_with_validation.jl may already have read
        # them from the domain-wide files: no test that the script stops without them)
        @test julia("analysis/download_glorys.jl", "--from", "2005-09-05", "--to", "2005-09-06",
                    "--variables", "u_velocity,v_velocity")
        @test julia("analysis/circulation_maps.jl", config("ci"))
        name = "circulation_2005-09-05_2005-09-06"
        @test isfile(joinpath(output("ci"), "$name.md"))
        jldopen(joinpath(output("ci"), "$name.jld2")) do file
            for layer in ("surface", "pacific", "atlantic", "deep"), source in ("model", "glorys")
                u = file["layers/$layer/$source/u"]
                @test any(isfinite, u)
            end
        end
        for layer in ("surface", "pacific", "atlantic", "deep")
            @test isfile(joinpath(figures("ci"), "$(name)_$(layer).png"))
        end
        # Only the Pacific side (Bering Strait to Baffin Bay), its own files
        @test julia("analysis/circulation_maps.jl", config("ci"), "--zoom", "pacific")
        @test isfile(joinpath(figures("ci"), "$(name)_pacific_surface.png"))
    end
    @testset "Gateways: Bering, Fram, the Arctic's budget" begin
        # After compare_with_validation.jl (GLORYS's gateway transports) and the domain-wide free surface above
        days = "2005-09-05_2005-09-06"
        @test julia("analysis/bering_head.jl", config("ci"))
        @test isfile(joinpath(output("ci"), "bering_head_$days.md")) && isfile(joinpath(figures("ci"), "bering_head_$days.png"))
        @test julia("analysis/bering_geometry.jl", config("ci"))
        @test isfile(joinpath(output("ci"), "bering_geometry.md")) && isfile(joinpath(figures("ci"), "bering_geometry.png"))
        @test julia("analysis/fram_section.jl", config("ci"), "--every", "1")
        @test isfile(joinpath(output("ci"), "fram_section_$days.md")) && isfile(joinpath(figures("ci"), "fram_section_$days.png"))
        # Channels narrower than the 100 km grid (the Archipelago's) are taken as closed, not an error
        @test julia("analysis/arctic_budget.jl", config("ci"), "--every", "1")
        jldopen(joinpath(output("ci"), "arctic_budget_$days.jld2")) do file
            @test all(isfinite, file["model/fram_strait/total"])
        end
        @test isfile(joinpath(figures("ci"), "arctic_budget_$days.png"))
    end
    @testset "Archipelago, Atlantic inflow, sea-floor gridding" begin
        @test julia("analysis/archipelago.jl", config("ci"))
        @test isfile(joinpath(output("ci"), "archipelago.md")) && isfile(joinpath(figures("ci"), "archipelago.png"))
        @test julia("analysis/atlantic_inflow.jl", config("ci"))
        @test isfile(joinpath(output("ci"), "atlantic_inflow.md")) && isfile(joinpath(figures("ci"), "atlantic_inflow.png"))
        # One coarse grid and GLORYS's sea floor only (the synthetic data have no GEBCO)
        @test julia("analysis/bathymetry_gridding.jl", config("ci"), "--grids", "100:10", "--sources", "GLORYS")
        @test isfile(joinpath(output("ci"), "bathymetry_gridding.md"))
        @test isfile(joinpath(figures("ci"), "bathymetry_gridding_maps.png"))
        # channel_ice.jl needs the channels open on the grid (Nares, Lancaster: ≲ 15 km); not run at 100 km
    end
end

"validation_runs" in groups && @testset "Validation of two runs together" begin
    @test model_run("ci") && model_run("ci_variant")
    @testset "compare_with_validation.jl" begin
        # The variant: other options, daily averages, no online transports
        @test julia("analysis/compare_with_validation.jl", config("ci"), config("ci_variant"),
                    "--colors", "red,royalblue", "--from", "2005-09-05", "--to", "2005-09-06"; env = in_process)
        @test isfile(joinpath(figures("ci"), "tsubouchi_comparison.png"))
        compare = figures("compare_ci_ci_variant")
        for figure in ("heat_content_pan.png", "temperature_profiles_tsar.png", "sea_ice_extent_pan.png")
            @test isfile(joinpath(compare, figure))
        end
        @test isfile(joinpath(figures("ci_variant"), "heat_content_pan.png"))
        @test !isfile(joinpath(figures("ci_variant"), "gateway_transports.png"))       # no online transports
        @test !isfile(joinpath(figures("ci_variant"), "tsubouchi_comparison.png"))
        # Daily averages: its sea ice against the NOAA/NSIDC CDR, on 6 September
        jldopen(joinpath(output("ci_variant"), "sea_ice_cdr_pan.jld2")) do file
            @test length(file["dates"]) == 1
        end
        # The tide gauges of both: the variant's ocean feels the pressure, so the inverse barometer stays in the observations
        @test julia("analysis/tide_gauges.jl", config("ci_variant"))
        jldopen(joinpath(output("ci_variant"), "tide_gauges.jld2")) do file
            @test !file["inverse_barometer_removed"]
            @test isequal(file["η_observed"], file["residual"])
        end
        @test julia("plotting/tide_gauges.jl", config("ci"), config("ci_variant"))   # over the windows both have
        @test isfile(joinpath(compare, "tide_gauges.png")) && isfile(joinpath(compare, "tide_gauges.md"))
        @test !julia("plotting/ocean_content.jl", config("ci"), config("ci_variant"), "--colors", "red")   # one colour, two runs
        @test julia("analysis/ocean_diagnostics.jl", config("ci"), "--only", "content")
        @test !julia("analysis/ocean_diagnostics.jl", config("ci"), "--only", "everything")
    end
end

"figures" in groups && @testset "Figures" begin
    @test model_run("ci")
    for (script, files) in (("plotting/bathymetry.jl",          ["bathymetry.png"]),
                            ("plotting/grid_spacing.jl",        ["grid_spacing.png"]),
                            ("plotting/regions.jl",             ["regions_pan.png", "regions_tsar.png"]),
                            ("plotting/transport_sections.jl",  ["transport_sections.png", "transport_section_faces.png"]),
                            ("plotting/volume_budget.jl",       ["volume_budget.png"]),
                            ("plotting/max_speed.jl",           ["max_speed.png"]),
                            ("plotting/surface_movie.jl",       ["arctic_sea.mp4"]),
                            ("plotting/glorys_free_surface.jl", ["arctic_free_surface.mp4"]))
        @testset "$script" begin
            @test julia(script, config("ci"))
            for file in files
                @test isfile(joinpath(figures("ci"), file))
            end
        end
    end
end

# Last, the restarts: they append to the runs' output, which the groups above expect as the runs left it
"restart" in groups && @testset "Restart of the main run (panarctic.jl)" begin
    @test model_run("ci")
    # From the latest checkpoint (day 2) to 2.5 days, the net inflow following GLORYS's tendency too
    @test julia("panarctic.jl", config("ci_restart"))
    ocean = joinpath(output("ci"), "arctic_ocean.jld2")
    @test saved_times(ocean) == 6                        # the initial state, four 12-hour averages and the restart's
    @test all_finite(ocean, "T") && all_finite(ocean, "S") && all_finite(ocean, "u")
    @test all_finite(joinpath(output("ci"), "arctic_sea_ice.jld2"), "h")
    @test TOML.parsefile(joinpath(output("ci"), "config.toml"))["output"]["restart"]   # the latest run's config
end

"restart_variant" in groups && @testset "Restart of the variant (panarctic.jl)" begin
    @test model_run("ci_variant")
    # From the latest checkpoint (day 2) to day 3, with the variant's options
    @test julia("panarctic.jl", config("ci_variant_restart"))
    ocean = joinpath(output("ci_variant"), "arctic_ocean.jld2")
    @test saved_times(ocean) == 4                        # the initial state, two daily averages and the restart's
    @test all_finite(ocean, "T") && all_finite(ocean, "S")
    @test TOML.parsefile(joinpath(output("ci_variant"), "config.toml"))["output"]["restart"]   # the latest run's config
end

end

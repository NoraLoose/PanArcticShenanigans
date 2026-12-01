# The tests: the model (panarctic.jl) on the CPU, the analysis, the validation and the figures, all on small synthetic
# data (test/synthetic_data.jl), so they need no GPU, no downloads and no accounts.
#
#   julia --project=. test/runtests.jl                               every group, one after the other (about an hour)
#   PANARCTIC_TESTS=unit,model julia --project=. test/runtests.jl    some groups only
#
# The groups, each a job of its own on GitHub (.github/workflows/CI.yml), so that they run in parallel:
#
#   unit             unit tests (test/unit.jl), and the validation datasets' diagnostics that need no run
#   model            the main run (test/configs/ci.toml) and its restart, the offline transports
#   variant          the other options of panarctic.jl (test/configs/ci_variant.toml), and a restart
#   validation       the main run, then compare_with_validation.jl for it
#   validation_runs  the main run, then compare_with_validation.jl for it and a copy of it together (two runs)
#   figures          the main run, then the plotting scripts
#
# Nearly all of a group's time is compiling, about 15 minutes for the model: model time costs little. Groups that need
# the main run's output make it themselves (once, if several are run together), rather than waiting for another job, and
# compare_with_validation.jl runs its steps in its own process (PANARCTIC_IN_PROCESS), so that they compile once.
#
# Each script runs as its own Julia process, with the command line a user would type, so this also checks the scripts
# end to end. With `julia --code-coverage=@<repo>` the scripts' coverage is recorded too (the processes inherit it).
# Everything goes to PANARCTIC_TEST_DIR (default test/work): the synthetic data (kept between runs), the output, figures
# and validation diagnostics (cleared at the start).

include("common.jl")   # repo, work, julia(), the folders of the run outputs
const all_groups = ["unit", "model", "variant", "validation", "validation_runs", "figures"]
const groups = split(get(ENV, "PANARCTIC_TESTS", join(all_groups, ",")), ",")
issubset(groups, all_groups) || error("PANARCTIC_TESTS = $(join(groups, ",")): some of $(join(all_groups, ", "))")
setup_test_folders!(get(ENV, "PANARCTIC_TEST_DIR", joinpath(@__DIR__, "work")); synthetic = "true")

# The main run's output, made once: tested in group model, needed by validation and figures
main_run_ok = Ref{Union{Nothing, Bool}}(nothing)
function main_run()
    isnothing(main_run_ok[]) && (main_run_ok[] = julia("panarctic.jl", config("ci")))
    return main_run_ok[]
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
    @testset "Run and restart (panarctic.jl)" begin
        # The run, then its restart from the latest checkpoint (day 2) to 2.5 days, in one process: compiled once
        @test julia("test/run_in_process.jl", "panarctic.jl", config("ci"), "--", "panarctic.jl", config("ci_restart"))
        for file in ("arctic_ocean.jld2", "arctic_sea_ice.jld2", "arctic_transports.jld2", "monitor.csv",
                     "config.toml", "paths.toml", "sections.toml")
            @test isfile(joinpath(output("ci"), file))
        end
        @test isfile(joinpath(output("ci"), "arctic_checkpoint_iteration144.jld2"))   # day 2, where the restart starts
        ocean = joinpath(output("ci"), "arctic_ocean.jld2")
        @test saved_times(ocean) == 6                        # the initial state, four 12-hour averages and the restart's
        @test all_finite(ocean, "T") && all_finite(ocean, "S") && all_finite(ocean, "u")
        @test TOML.parsefile(joinpath(output("ci"), "config.toml"))["output"]["restart"]   # the latest run's config
        T, S = last_saved(ocean, "T"), last_saved(ocean, "S")
        @test -3 < minimum(T) && maximum(T) < 25
        @test 0 ≤ minimum(S) && maximum(S) < 40
        @test all_finite(joinpath(output("ci"), "arctic_sea_ice.jld2"), "h")
        h = last_saved(joinpath(output("ci"), "arctic_sea_ice.jld2"), "h")
        @test 0 ≤ minimum(h) && maximum(h) < 10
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
        @test julia("panarctic.jl", config("ci_variant"))
        @test isfile(ocean) && saved_times(ocean) == 3                            # the initial state and two 12-hour averages
        @test all(isfinite, last_saved(ocean, "T"))
        @test isfile(joinpath(output("ci_variant"), "arctic_checkpoint_iteration72.jld2"))   # day 1
        @test !isfile(joinpath(output("ci_variant"), "arctic_transports.jld2"))   # online = false
        @test !isfile(joinpath(output("ci_variant"), "monitor.csv"))              # monitor_hours = 0
    end

    @testset "Offline transports" begin
        @test julia("analysis/transports.jl", config("ci_variant"))               # the three chosen sections
        @test isfile(joinpath(output("ci_variant"), "arctic_transports_offline.jld2"))
    end

    @testset "Restart from the latest checkpoint" begin
        @test julia("panarctic.jl", config("ci_variant_restart"))
        @test saved_times(ocean) == 4                        # 12 more hours, appended
        @test all_finite(ocean, "T")
        @test TOML.parsefile(joinpath(output("ci_variant"), "config.toml"))["output"]["restart"]   # the latest run's config
    end
end

in_process = ("PANARCTIC_IN_PROCESS" => "true",)   # compare_with_validation.jl: its steps in its own process

"validation" in groups && @testset "Validation of one run" begin
    @test main_run()
    @testset "compare_with_validation.jl" begin
        @test julia("analysis/compare_with_validation.jl", config("ci"); env = in_process)
        validation = joinpath(work, "validation")
        @test isfile(joinpath(validation, "WOA23", "ocean_content", "pan", "A5B4.jld2"))
        @test isfile(joinpath(validation, "WOA23", "ts_profiles", "tsar", "8594.jld2"))   # a decade without monthly ones
        @test isfile(joinpath(validation, "GLORYS", "ts_profiles", "tsar", "2005-09-05.jld2"))
        @test length(readdir(joinpath(validation, "GLORYS", "transports"))) == 1
        @test isfile(joinpath(output("ci"), "ocean_content_pan.jld2"))
        @test isfile(joinpath(output("ci"), "ts_profiles_tsar.jld2"))
        @test isfile(joinpath(output("ci"), "tsubouchi_comparison.md"))
        for figure in ("heat_content_pan.png", "freshwater_content_tsar.png", "temperature_profiles_pan.png",
                       "salinity_profiles_tsar.png", "gateway_transports.png", "tsubouchi_comparison.png")
            @test isfile(joinpath(figures("ci"), figure))
        end
        # Everything is there now: a second call computes nothing, and without figures stops there
        @test julia("analysis/compare_with_validation.jl", config("ci"), "--no-figures"; env = in_process)
    end
end

"validation_runs" in groups && @testset "Validation of two runs together" begin
    @test main_run()
    @testset "compare_with_validation.jl" begin
        # The second run: a copy of the main run's output under another name, without online transports
        mkpath(output("ci_twin"))
        for file in ("arctic_ocean.jld2", "arctic_sea_ice.jld2")
            cp(joinpath(output("ci"), file), joinpath(output("ci_twin"), file); force = true)
        end
        @test julia("analysis/compare_with_validation.jl", config("ci"), config("ci_twin"),
                    "--colors", "red,royalblue", "--from", "2005-09-05", "--to", "2005-09-06"; env = in_process)
        @test isfile(joinpath(figures("ci"), "tsubouchi_comparison.png"))
        compare = figures("compare_ci_ci_twin")
        @test isfile(joinpath(compare, "heat_content_pan.png"))
        @test isfile(joinpath(compare, "temperature_profiles_tsar.png"))
        @test isfile(joinpath(figures("ci_twin"), "heat_content_pan.png"))
        @test !isfile(joinpath(figures("ci_twin"), "gateway_transports.png"))       # no online transports
        @test !isfile(joinpath(figures("ci_twin"), "tsubouchi_comparison.png"))
        @test !julia("plotting/ocean_content.jl", config("ci"), config("ci_twin"), "--colors", "red")   # one colour, two runs
        @test julia("analysis/ocean_diagnostics.jl", config("ci"), "--only", "content")
        @test !julia("analysis/ocean_diagnostics.jl", config("ci"), "--only", "everything")
    end
end

"figures" in groups && @testset "Figures" begin
    @test main_run()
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

end

# The model and its comparison with GLORYS on the real GLORYS, downloaded from Copernicus Marine (with
# COPERNICUSMARINE_SERVICE_USERNAME and _PASSWORD, if set). Catches what the synthetic data cannot: changes in
# Copernicus Marine's service and files, and the model on GLORYS's full 1/12° fields. TSAR's observations are real too
# (3 MB). JRA55 and WOA23 stay synthetic (their real files are tens of GB), and UDASH (its yearly files come from
# PANGAEA's tape, minutes each). The run's 12-hour averages need no NOAA/NSIDC CDR. Run weekly and by hand on GitHub (.github/workflows/real-data.yml), or locally:
#
#   julia --project=. test/real_data.jl
#
# Downloads about 2 GB into PANARCTIC_TEST_DIR (default test/work_real_data)/data, kept for the next run.

include("common.jl")
setup_test_folders!(get(ENV, "PANARCTIC_TEST_DIR", joinpath(@__DIR__, "work_real_data")); synthetic = "jra55,woa23,udash")

@testset "Real GLORYS" begin
    @testset "Model (panarctic.jl)" begin
        @test julia("panarctic.jl", config("real_data"))
        ocean = joinpath(output("real_data"), "arctic_ocean.jld2")
        @test saved_times(ocean) == 3                       # the initial state and two 12-hour averages
        T, S = last_saved(ocean, "T"), last_saved(ocean, "S")
        @test all(isfinite, T) && all(isfinite, S)
        @test -3 < minimum(T) && maximum(T) < 30
        @test 0 ≤ minimum(S) && maximum(S) < 40
        @test isfile(joinpath(output("real_data"), "arctic_transports.jld2"))
    end

    @testset "Validation (compare_with_validation.jl)" begin
        @test julia("analysis/compare_with_validation.jl", config("real_data"))
        @test isfile(joinpath(work, "validation", "GLORYS", "ocean_content", "pan", "2005-09-05.jld2"))
        @test isfile(joinpath(figures("real_data"), "heat_content_pan.png"))
        @test isfile(joinpath(figures("real_data"), "gateway_transports.png"))
    end
end

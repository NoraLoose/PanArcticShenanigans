# Makes glorys_deptho_0.5deg.jld2, the sea floor of the synthetic GLORYS (test/synthetic_data.jl): GLORYS12's own sea
# floor (deptho, from the static file cmems_mod_glo_phy_my_0.083deg_static, E.U. Copernicus Marine Service
# Information) averaged onto 1/2° cells north of 43°N, so that the tests have the real coasts, gateways and basins.
# A cell is ocean if at least half of its 6 × 6 GLORYS cells are; its depth is the mean over those. The rows south of
# 43°N, down to 40°N, repeat the 43°N row (the model's data reach a little south of 43°N).
#
#   julia --project=. test/data/make_bathymetry.jl <deptho_GLORYSStatic_..._-180.0_180.0_43.0_90.0.nc>
#
# Already done; needed again only to change the fixture.

using NumericalEarth
using NumericalEarth.DataWrangling.NCDatasets: Dataset
using JLD2, Statistics

ds = Dataset(ARGS[1])
lon = Float64.(ds["longitude"][:])
lat = Float64.(ds["latitude"][:])
deptho = Float64.(coalesce.(ds["deptho"][:, :], NaN))
close(ds)

n = 6                                                     # GLORYS cells (1/12°) per 1/2° cell
i = round.(Int, (lon .+ 180) .* 12) .+ 1                  # global GLORYS indices (its cells are centred on k/12°)
j = round.(Int, (lat .+ 80) .* 12) .+ 1
i == 1:4320 || error("expected all 4320 longitudes in $(ARGS[1])")

J = (43 + 80) * 2 + 1 : 340                               # 1/2° rows from 43°N to 90°N (rows of the global 1/2° grid)
coarse = fill(NaN32, 720, length(J))
for (b, Jb) in enumerate(J), I in 1:720
    rows = findall(in((Jb - 1) * n + 1 : Jb * n), j)
    isempty(rows) && continue
    block = deptho[(I - 1) * n + 1 : I * n, rows]
    wet = filter(isfinite, block)
    length(wet) ≥ length(block) / 2 && (coarse[I, b] = mean(wet))
end

south = 6                                                 # rows from 40°N to 43°N
deptho = hcat(repeat(coarse[:, 1:1], 1, south), coarse)
lon = [-180 + (I - 0.5) / 2 for I in 1:720]
lat = [-80 + (Jb - 0.5) / 2 for Jb in first(J) - south : last(J)]
file = joinpath(@__DIR__, "glorys_deptho_0.5deg.jld2")
jldsave(file; lon, lat, deptho)
@info "$file: $(size(deptho)), $(count(isfinite, deptho)) ocean cells"

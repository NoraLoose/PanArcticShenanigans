# The Ekman check of the stress under the ice (diagnostics/ekman_stress.jl, patch 318): how much of the wind's push
# reaches each model's ocean, measured from the ocean's ageostrophic transport, the run beside GLORYS. Decides whether
# GLORYS's ice–ocean coupling is the assumed one (C_w 5e-3 against its 0.5 m level, no turning) or ~1.4× stronger, as
# its energy budget implies (314), without Mercator's namelist. Prediction: claude/sea-ice-investigation-plan.md, 20 Dec.
#
#   empty!(Base.ARGS); push!(Base.ARGS, "config_sep2005_15km_nz50_ice_ref_heatflux_lim2g_era5winds.toml")
#   @eval module EkmanCheck1; include("analysis/ekman_stress_check.jl"); end
#
# GLORYS first (analysis/glorys_ekman_stress.jl --run, same config): days without its file are left out of GLORYS's
# columns. Reads arctic_sea_ice.jld2 (ℵ, uᵢ, vᵢ) and arctic_ocean.jld2 (3-D u, v) from `output_dir`, the run's winds
# (JRA55-do, or its wind_dir: use the ERA5-wind twin, whose winds are GLORYS's stand-in) as 309. τ_s: the run's C_w
# (ice_ocean_drag_coefficient, 5.5e-3) against its top cell, as the model's ocean is driven.
# Writes ekman_stress.jld2 (diagnostics folder) and ekman_stress.md (figure folder): per group (EUBA, AMBA, BASINS,
# SHELVES, CAA) and depth H, total and anomaly versions, the ratios τ_est/τₐ (the wind's push reaching the ocean) and
# τ_est/τ_s (the estimate against each model's assumed stress), angles, cell-days. CPU, ~the time of 309.

include("../config.jl")
include("../ice_ocean_drag.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_energetics.jl")
include("../diagnostics/reanalysis_winds.jl")
include("../diagnostics/ekman_stress.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode, inactive_node
using Oceananigans.Operators: Δzᶜᶜᶜ
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")
isfile(ocean_output_file)   || error("No ocean output $ocean_output_file: run panarctic.jl $config_file first")
config["output"]["average_hours"] == 24 || error("ekman_stress_check.jl expects daily averages")

ekman_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
ekman_Nx, ekman_Ny = size(ekman_grid)[1:2]
ekman_Nz   = Int(config["grid"]["Nz"])
ekman_area = cell_areas(ekman_grid)
ekman_pan  = region_masks(ekman_grid; set = "PAN")
ekman_selection = ekman_stress_cells(ekman_pan)
ekman_ice_config = get(config, "sea_ice", Dict{String, Any}())
ekman_drag = ice_ocean_drag(config)   # the run's C_w (ice_ocean_drag.jl: constant, or from z₀)
ekman_air_drag = 1.63e-3   # the same Cₐ as GLORYS's column, so τₐ is the same quantity in both
ekman_wind_dir = atmosphere_wind_dir()
ekman_wind = isempty(ekman_wind_dir) ? "JRA55-do" : "ERA5 in JRA55-do files ($ekman_wind_dir)"
isempty(ekman_wind_dir) && @warn "The run's winds are JRA55-do, GLORYS's column uses ERA5: τ_est/τₐ compares across " *
                                 "models only with the ERA5-wind twin"
ekman_ccc = (Center(), Center(), Center())
ekman_λ = [λnode(i, j, 1, ekman_grid, ekman_ccc...) for i in 1:ekman_Nx, j in 1:ekman_Ny]
ekman_φ = [φnode(i, j, 1, ekman_grid, ekman_ccc...) for i in 1:ekman_Nx, j in 1:ekman_Ny]
ekman_Δz = [Float64(Δzᶜᶜᶜ(i, j, k, ekman_grid)) for i in 1:ekman_Nx, j in 1:ekman_Ny, k in 1:ekman_Nz]
ekman_maps = Dict{Any, Any}()

function ekman_saved_times(path)
    jldopen(path) do file
        keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
        keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
    end
end
ekman_ice_keys, ekman_ice_times = ekman_saved_times(sea_ice_output_file)
ekman_ocean_keys, ekman_ocean_times = ekman_saved_times(ocean_output_file)
ekman_ocean_key = Dict(zip(ekman_ocean_times, ekman_ocean_keys))
ekman_averages = [n for n in eachindex(ekman_ice_times) if ekman_ice_times[n] > 0 && haskey(ekman_ocean_key, ekman_ice_times[n])]
isempty(ekman_averages) && error("No sea-ice average with an ocean average at the same time")
ekman_start = DateTime(config["time"]["start_date"])
ekman_dates = [Date(ekman_start + Millisecond(round(Int, 1000 * ekman_ice_times[n])) - Day(1)) for n in ekman_averages]

# A saved 3-D face field at the cell centres, all levels: (Nx, Ny, Nz), level Nz at the top (as 309)
function ekman_levels_at_centres(a, dim)
    hz = (size(a, 3) - ekman_Nz) ÷ 2
    out = zeros(ekman_Nx, ekman_Ny, ekman_Nz)
    for k in 1:ekman_Nz
        out[:, :, k] .= saved_faces_at_centres(a[:, :, hz + k], ekman_Nx, ekman_Ny, dim)
    end
    return out
end

# ## The run's days

ekman_run_days = Any[]
jldopen(sea_ice_output_file) do ice_file
    jldopen(ocean_output_file) do ocean_file
        for (t, n) in enumerate(ekman_averages)
            ice(name)   = ice_file["timeseries/$name/$(ekman_ice_keys[n])"]
            ocean(name) = ocean_file["timeseries/$name/$(ekman_ocean_key[ekman_ice_times[n]])"]
            Nx, Ny, Nz = ekman_Nx, ekman_Ny, ekman_Nz
            ℵ  = saved_centres(ice("ℵ"), Nx, Ny)
            uᵢ = saved_faces_at_centres(ice("uᵢ"), Nx, Ny, 1)
            vᵢ = saved_faces_at_centres(ice("vᵢ"), Nx, Ny, 2)
            u3 = ekman_levels_at_centres(ocean("u"), 1)
            v3 = ekman_levels_at_centres(ocean("v"), 2)
            wind_kw = isempty(ekman_wind_dir) ? dir_kw : (; dir = ekman_wind_dir)
            τe, τn, _ = reanalysis_daily_wind_stress(MultiYearJRA55(), ekman_dates[t], ekman_λ, ekman_φ;
                                                     maps = ekman_maps, drag = ekman_air_drag,
                                                     air_density = sea_ice_energetics_settings.air_density, wind_kw...)
            τx, τy = reanalysis_to_grid_axes(τe, τn, ekman_grid)   # the cell axes of the saved velocities
            function model_column(i, j)
                column = Tuple{Float64, Float64, Float64}[]
                for k in Nz:-1:1
                    (inactive_node(i, j, k, ekman_grid, ekman_ccc...) || !isfinite(u3[i, j, k]) || !isfinite(v3[i, j, k])) && break
                    push!(column, (ekman_Δz[i, j, k], u3[i, j, k], v3[i, j, k]))
                end
                return column
            end
            push!(ekman_run_days, ekman_stress_day(ekman_selection.cells, ekman_area, ekman_φ, ℵ, uᵢ, vᵢ,
                                                   u3[:, :, Nz], v3[:, :, Nz], τx, τy, model_column; drag = ekman_drag))
            @info "Ekman stress: $(ekman_dates[t])"
        end
    end
end

# ## GLORYS's days (analysis/glorys_ekman_stress.jl), the same dates

ekman_glorys_paths = [period_file("GLORYS", "ekman_stress", "cells", string(d)) for d in ekman_dates]
ekman_glorys_days = Any[]
ekman_glorys_member, ekman_glorys_names = nothing, nothing
for path in filter(isfile, ekman_glorys_paths)
    jldopen(path) do f
        f["ice_ocean_drag"] == 5e-3 && f["depths"] == Float64.(ekman_stress_settings.depths) ||
            error("$path: other settings; run analysis/glorys_ekman_stress.jl --run $config_file again")
        push!(ekman_glorys_days, (; area = f["area"], ℵ = f["ℵ"], τa = f["τa"], τs = f["τs"], τe = f["τe"]))
        global ekman_glorys_member = BitMatrix(f["member"])
        global ekman_glorys_names  = f["names"]
    end
end
@info "GLORYS: $(length(ekman_glorys_days)) of the run's $(length(ekman_dates)) days" *
      (length(ekman_glorys_days) < length(ekman_dates) ? " (analysis/glorys_ekman_stress.jl --run $config_file)" : "")

ekman_run = ekman_stress_regressions(ekman_run_days, ekman_selection.member; names = ekman_selection.names)
ekman_glorys = isempty(ekman_glorys_days) ? nothing :
               ekman_stress_regressions(ekman_glorys_days, ekman_glorys_member; names = ekman_glorys_names)

jldopen(joinpath(run_diagnostics_dir, "ekman_stress.jld2"), "w") do f
    f["run"] = Dict(string(k) => v for (k, v) in pairs(ekman_run))
    isnothing(ekman_glorys) || (f["glorys"] = Dict(string(k) => v for (k, v) in pairs(ekman_glorys)))
    f["dates"] = string.(ekman_dates)
    f["glorys_days"] = length(ekman_glorys_days)
    f["settings"] = Dict(string(k) => v for (k, v) in pairs(ekman_stress_settings))
end

# ## Table

ekman_io = IOBuffer()
println(ekman_io, "# Ekman check of the stress under the ice: $experiment\n")
println(ekman_io, "τ_est = ρₒ f ẑ × M_E (M_E = ∫ (u − u(−H)) dz over the top H m) against the wind's stress τₐ ",
        "(Cₐ $ekman_air_drag, run: $ekman_wind; GLORYS: ERA5) and each model's own surface stress τ_s = ℵ τ_io + (1 − ℵ) τₐ ",
        "(run: C_w $ekman_drag against its top cell; GLORYS: C_w 5e-3 against its 0.5 m level, as 309–314). ",
        "Compact ice (ℵ ≥ $(ekman_stress_settings.minimum_concentration)), daily means $(first(ekman_dates)) to ",
        "$(last(ekman_dates)); GLORYS $(length(ekman_glorys_days)) days. r = Σ A τ_est·τ_ref / Σ A |τ_ref|²; angle from ",
        "τ_ref to τ_est, degrees anticlockwise. Anomaly: each cell's own mean over its days removed (removes steady ",
        "geostrophic shear). Read the run's τ_est/τ_s first: the estimator's calibration (1 if perfect). GLORYS's ",
        "τ_est/τ_s over the run's: its real coupling over the assumed one.\n")
for version in ("anomaly", "total")
    println(ekman_io, "## $(uppercasefirst(version))\n")
    println(ekman_io, "| Group | H (m) | Model | cell-days | mean τₐ (mN/m²) | τ_est/τₐ | angle | τ_est/τ_s | angle | GLORYS/run (τ_est/τ_s) |")
    println(ekman_io, "|---|---|---|---|---|---|---|---|---|---|")
    for (g, name) in enumerate(ekman_run.names), (d, H) in enumerate(ekman_run.depths)
        rows = [("run", ekman_run, g)]
        gg = isnothing(ekman_glorys) ? nothing : findfirst(==(name), ekman_glorys.names)
        isnothing(gg) || push!(rows, ("GLORYS", ekman_glorys, gg))
        for (label, r, k) in rows
            r[Symbol("cell_days_", version)][k, d] > 0 || continue
            ratio = label == "GLORYS" ?
                @sprintf("%.2f", ekman_glorys[Symbol("r_own_", version)][gg, d] / ekman_run[Symbol("r_own_", version)][g, d]) : ""
            @printf(ekman_io, "| %s | %.0f | %s | %d | %.0f | %.2f | %.0f° | %.2f | %.0f° | %s |\n", name, H, label,
                    r[Symbol("cell_days_", version)][k, d], 1e3 * r.mean_wind_stress[k, d],
                    r[Symbol("r_wind_", version)][k, d], r[Symbol("angle_wind_", version)][k, d],
                    r[Symbol("r_own_", version)][k, d], r[Symbol("angle_own_", version)][k, d], ratio)
        end
    end
    println(ekman_io)
end
ekman_table = String(take!(ekman_io))
print(ekman_table)
write(joinpath(figure_dir, "ekman_stress.md"), ekman_table)
@info "Wrote $(joinpath(figure_dir, "ekman_stress.md")) and $(joinpath(run_diagnostics_dir, "ekman_stress.jld2"))"

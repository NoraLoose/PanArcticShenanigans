# A run's sea-ice energy budget and the ocean's kinetic energy under the ice, by region, every daily mean
# (diagnostics/sea_ice_energetics.jl), side by side with GLORYS's on the same days when
# analysis/glorys_sea_ice_energetics.jl has computed them. Says where the wind's energy goes in each model: into the
# ocean, into the ice–ocean boundary layer, or into the rest (internal stresses) — claude/sea-ice-investigation-plan.md,
# 19 Dec.
#
#   julia --project=. analysis/sea_ice_energetics.jl config.toml
#
# Reads arctic_sea_ice.jld2 (ℵ, h, uᵢ, vᵢ) and arctic_ocean.jld2 (3-D u, v; the grid) from `output_dir`, matched by
# time, and the 10 m winds the run used at 00, 03, …, 21 UTC: JRA55-do, or the run's [atmosphere] wind_dir (the ERA5-wind
# twin). The wind is rotated onto the model's cell axes (the velocities are saved on them). Coefficients: the run's
# air–ice drag (air_ice_momentum_transfer_coefficient, else air_ice_transfer_coefficient, else 1.63e-3; the wind not
# relative to the ice) and ice_ocean_drag_coefficient (5.5e-3, as panarctic.jl) against its top cell.
# Writes, for each region set of validation.toml:
#   sea_ice_energetics_<set>.jld2 (diagnostics folder): (region, average) of every term, (bin, region, average) ocean_kinetic_energy
#   sea_ice_energetics_<set>.md (figure folder): by month and over the run, run and GLORYS, mW/m², J/m², ratios
# CPU, after the run; reads the whole 3-D u and v of each day.

include("../config.jl")
include("../ice_ocean_drag.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/sea_ice_energetics.jl")
include("../diagnostics/reanalysis_winds.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode, inactive_node
using Oceananigans.Operators: Δzᶜᶜᶜ
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")
isfile(ocean_output_file)   || error("No ocean output $ocean_output_file: run panarctic.jl $config_file first")
config["output"]["average_hours"] == 24 || error("sea_ice_energetics.jl expects daily averages")

energetics_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
energetics_Nx, energetics_Ny = size(energetics_grid)[1:2]
energetics_Nz   = Int(config["grid"]["Nz"])
energetics_area = cell_areas(energetics_grid)
energetics_sets = [region_masks(energetics_grid; set) for set in region_set_names(validation)]
energetics_settings = sea_ice_settings(validation)
energetics_ice_config = get(config, "sea_ice", Dict{String, Any}())
energetics_drag = ice_ocean_drag(config)   # the run's C_w (ice_ocean_drag.jl: constant, or from z₀)
energetics_air_drag = Float64(get(energetics_ice_config, "air_ice_momentum_transfer_coefficient",
                                  get(energetics_ice_config, "air_ice_transfer_coefficient", 1.63e-3)))
get(energetics_ice_config, "air_ice_fluxes", "similarity") == "core" ||
    @warn "[sea_ice] air_ice_fluxes is not \"core\": the run's air–ice drag is not constant; the wind work uses $energetics_air_drag"
energetics_wind_dir = atmosphere_wind_dir()
energetics_wind = isempty(energetics_wind_dir) ? "JRA55-do" : "ERA5 in JRA55-do files ($energetics_wind_dir)"
@info "Wind: $energetics_wind; air–ice drag $energetics_air_drag, ice–ocean drag $energetics_drag (top cell)"

energetics_ccc = (Center(), Center(), Center())
energetics_λ = [λnode(i, j, 1, energetics_grid, energetics_ccc...) for i in 1:energetics_Nx, j in 1:energetics_Ny]
energetics_φ = [φnode(i, j, 1, energetics_grid, energetics_ccc...) for i in 1:energetics_Nx, j in 1:energetics_Ny]
energetics_maps = Dict{Any, Any}()

# The saved averages of a file: their iterations (keys) and times (s, the end of each window)
function energetics_saved_times(path)
    jldopen(path) do file
        keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
        keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
    end
end
energetics_ice_keys, energetics_ice_times = energetics_saved_times(sea_ice_output_file)
energetics_ocean_keys, energetics_ocean_times = energetics_saved_times(ocean_output_file)
energetics_ocean_key = Dict(zip(energetics_ocean_times, energetics_ocean_keys))
energetics_averages = [n for n in eachindex(energetics_ice_times)
                       if energetics_ice_times[n] > 0 && haskey(energetics_ocean_key, energetics_ice_times[n])]
isempty(energetics_averages) && error("No sea-ice average with an ocean average at the same time")
energetics_start = DateTime(config["time"]["start_date"])
energetics_dates = [energetics_start + Millisecond(round(Int, 1000 * energetics_ice_times[n])) - Day(1)
                    for n in energetics_averages]

# A saved 3-D face field at the cell centres, all levels: (Nx, Ny, Nz), level Nz at the top
function energetics_levels_at_centres(a, dim)
    hz = (size(a, 3) - energetics_Nz) ÷ 2
    out = zeros(energetics_Nx, energetics_Ny, energetics_Nz)
    for k in 1:energetics_Nz
        out[:, :, k] .= saved_faces_at_centres(a[:, :, hz + k], energetics_Nx, energetics_Ny, dim)
    end
    return out
end

# ## Every average

energetics_results = [Any[] for _ in energetics_sets]
jldopen(sea_ice_output_file) do ice_file
    jldopen(ocean_output_file) do ocean_file
        for (t, n) in enumerate(energetics_averages)
            ice(name)   = ice_file["timeseries/$name/$(energetics_ice_keys[n])"]
            ocean(name) = ocean_file["timeseries/$name/$(energetics_ocean_key[energetics_ice_times[n]])"]
            Nx, Ny, Nz = energetics_Nx, energetics_Ny, energetics_Nz
            ℵ  = saved_centres(ice("ℵ"), Nx, Ny)
            h  = saved_centres(ice("h"), Nx, Ny)
            uᵢ = saved_faces_at_centres(ice("uᵢ"), Nx, Ny, 1)
            vᵢ = saved_faces_at_centres(ice("vᵢ"), Nx, Ny, 2)
            u3 = energetics_levels_at_centres(ocean("u"), 1)
            v3 = energetics_levels_at_centres(ocean("v"), 2)
            uₒ, vₒ = u3[:, :, Nz], v3[:, :, Nz]
            wind_kw = isempty(energetics_wind_dir) ? dir_kw : (; dir = energetics_wind_dir)
            τe, τn, _ = reanalysis_daily_wind_stress(MultiYearJRA55(), energetics_dates[t], energetics_λ, energetics_φ;
                                                     maps = energetics_maps, drag = energetics_air_drag,
                                                     air_density = sea_ice_energetics_settings.air_density, wind_kw...)
            τx, τy = reanalysis_to_grid_axes(τe, τn, energetics_grid)
            with_ice = map(x -> isfinite(x) && x > energetics_settings.extent_threshold, ℵ)
            # The k-th cell from the surface of column (i, j): (Δz, u² + v²), nothing below the sea floor
            cell(i, j, m) = (k = Nz - m + 1;
                             (k < 1 || inactive_node(i, j, k, energetics_grid, energetics_ccc...) ||
                              !isfinite(u3[i, j, k]) || !isfinite(v3[i, j, k])) ? nothing :
                             (Float64(Δzᶜᶜᶜ(i, j, k, energetics_grid)), u3[i, j, k]^2 + v3[i, j, k]^2))
            for (s, regions) in enumerate(energetics_sets)
                terms = sea_ice_energetics(energetics_area, ℵ, h, uᵢ, vᵢ, uₒ, vₒ, τx, τy, regions;
                                           energetics_settings..., drag = energetics_drag)
                ke = ocean_kinetic_energy(energetics_area, with_ice, regions, Nz, cell)
                push!(energetics_results[s], (; terms..., ocean_kinetic_energy = ke))
            end
            @info "Sea-ice energetics: $(Date(energetics_dates[t]))"
        end
    end
end

# ## Files and tables

sea_ice_energetics_file(set) = joinpath(run_diagnostics_dir, "sea_ice_energetics_$(lowercase(set)).jld2")

# GLORYS's days (analysis/glorys_sea_ice_energetics.jl), as a Dict date => entries; empty if not computed
function energetics_glorys_days(set, dates)
    days = Dict{Date, Any}()
    for d in Date.(dates)
        path = period_file("GLORYS", "sea_ice_energetics", set, string(d))
        isfile(path) || continue
        days[d] = jldopen(f -> Dict(k => f[k] for k in keys(f) if k != "dates"), path)
    end
    return days
end

energetics_month(d) = Date(year(d), month(d))
energetics_bins = sea_ice_energetics_settings.depth_bins

for (s, regions) in enumerate(energetics_sets)
    results = [r for r in energetics_results[s]]
    save_diagnostics(sea_ice_energetics_file(regions.set), results, regions, energetics_grid;
                     dates = energetics_dates, times = energetics_ice_times[energetics_averages], average_hours = 24,
                     settings = sea_ice_energetics_file_settings(energetics_settings; drag = energetics_drag,
                                                                 air_drag = energetics_air_drag))
    glorys = energetics_glorys_days(regions.set, energetics_dates)
    with_glorys = length(glorys) == length(energetics_dates)
    with_glorys || @info "GLORYS's energetics ($(regions.set)) cover $(length(glorys)) of the run's " *
                         "$(length(energetics_dates)) days: GLORYS left out. analysis/glorys_sea_ice_energetics.jl --run $config_file"

    T = length(results)
    months = unique(energetics_month.(energetics_dates))
    spans  = [(Dates.format(m, "yyyy-mm"), findall(d -> energetics_month(d) == m, energetics_dates)) for m in months]
    length(spans) > 1 && push!(spans, ("Whole run", collect(1:T)))

    # Means over a span of the daily values, leaving out days without ice in the region (NaN)
    energetics_finite_mean(x) = (x = filter(isfinite, x); isempty(x) ? NaN : sum(x) / length(x))
    energetics_run_mean(q, r, span) = energetics_finite_mean([getfield(results[t], q)[r] for t in span])
    energetics_run_ke(b, r, span)   = energetics_finite_mean([results[t].ocean_kinetic_energy[b, r] for t in span])
    energetics_glorys_mean(q, r, span) = energetics_finite_mean([glorys[Date(energetics_dates[t])][string(q)][r, 1] for t in span])
    energetics_glorys_ke(b, r, span)   = energetics_finite_mean([glorys[Date(energetics_dates[t])]["ocean_kinetic_energy"][b, r, 1] for t in span])

    io = IOBuffer()
    println(io, "# Sea-ice energy budget and ocean kinetic energy under the ice: $experiment, $(regions.set) regions\n")
    println(io, "Means of the daily values over each region's cells with ice (ℵ > $(energetics_settings.extent_threshold)), ",
            "per m² of those cells (diagnostics/sea_ice_energetics.jl). Pₐ = ℵ τₐ·uᵢ (wind work), P_io = ℵ τ_io·uᵢ ",
            "(work against the ocean) = P_o (reaches the ocean, ℵ τ_io·uₒ) + D_bl (ice–ocean boundary layer, ℵ ρₒ C_w |slip|³); ",
            "R = Pₐ − P_io (internal stresses, tilt, d/dt K_ice, daily-mean error). Ratios are of the means. Turning: ",
            "wind stress to ice drift, degrees clockwise (free drift ~20–40°).\n")
    println(io, "Run: wind $energetics_wind, Cₐ $energetics_air_drag, C_w $energetics_drag against its top cell. ",
            with_glorys ? "GLORYS: ERA5 winds (for its ERA-Interim), Cₐ and C_w as in analysis/glorys_sea_ice_energetics.jl, " *
                          "against its 0.5 m level.\n" : "GLORYS: not computed for these days.\n")
    println(io, "From daily means: Pₐ is mean(τₐ)·mean(uᵢ), and the cubic terms are smaller than the mean of the ",
            "instantaneous ones; read differences larger than that bias only.\n")
    for (label, span) in spans
        @printf(io, "## %s (%s to %s)\n\n", label, Date(energetics_dates[first(span)]), Date(energetics_dates[last(span)]) + Day(1))
        println(io, "### Ice energy budget (mW/m²; K_ice J/m²; τₐ mN/m²)\n")
        println(io, "| Region | Model | K_ice | ℵτₐ | Turning | Pₐ | P_io | P_o | D_bl | R | P_io/Pₐ | P_o/Pₐ | R/Pₐ |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            rows = Tuple{String, Function}[("run", q -> energetics_run_mean(q, r, span))]
            with_glorys && push!(rows, ("GLORYS", q -> energetics_glorys_mean(q, r, span)))
            isfinite(energetics_run_mean(:wind_work, r, span)) || continue
            for (name, m) in rows
                Pa = m(:wind_work)
                @printf(io, "| %s %s | %s | %.1f | %.0f | %.0f° | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n",
                        code, regions.names[r], name, m(:ice_kinetic_energy), 1e3 * m(:wind_stress), m(:ice_turning),
                        1e3 * Pa, 1e3 * m(:ocean_work_ice), 1e3 * m(:ocean_work), 1e3 * m(:interface_loss),
                        1e3 * m(:residual), m(:ocean_work_ice) / Pa, m(:ocean_work) / Pa, m(:residual) / Pa)
            end
        end
        println(io, "\n### Ocean kinetic energy under the ice, ½ρₒ∫|u|²dz by depth (J/m²)\n")
        bin_names = ["$(Int(energetics_bins[b]))–$(Int(energetics_bins[b+1])) m" for b in 1:length(energetics_bins)-1]
        println(io, "| Region | Model | ", join(bin_names, " | "), " |")
        println(io, "|---|---|", repeat("---|", length(bin_names)))
        for (r, code) in enumerate(regions.codes)
            isfinite(energetics_run_ke(1, r, span)) || continue
            run_row = [energetics_run_ke(b, r, span) for b in eachindex(bin_names)]
            println(io, "| $code $(regions.names[r]) | run | ", join((@sprintf("%.2f", x) for x in run_row), " | "), " |")
            if with_glorys
                glorys_row = [energetics_glorys_ke(b, r, span) for b in eachindex(bin_names)]
                println(io, "| | GLORYS | ", join((@sprintf("%.2f", x) for x in glorys_row), " | "), " |")
                println(io, "| | run/GLORYS | ", join((@sprintf("%.2f", x / y) for (x, y) in zip(run_row, glorys_row)), " | "), " |")
            end
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "sea_ice_energetics_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end

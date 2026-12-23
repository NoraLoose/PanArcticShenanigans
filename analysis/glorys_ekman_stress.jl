# GLORYS's daily values for the Ekman check of the stress under the ice (diagnostics/ekman_stress.jl, patch 318), every
# day of a run (or --from up to, not including, --to), for analysis/ekman_stress_check.jl to put beside the run's. Kept
# in <validation_dir>/GLORYS/ekman_stress/cells/<day>.jld2 (per cell of the EUBA, AMBA, shelf and Archipelago regions,
# within the model domain: ℵ, τₐ, τ_s, τ_est at each depth; ~15–20 MB a day), shared by all runs; days already there
# with the same depths and drag are skipped.
#
#   empty!(Base.ARGS); append!(Base.ARGS, ["--run", "config_sep2005_15km_nz50_ice_ref_heatflux_lim2g_era5winds.toml"])
#   @eval module GlorysEkman1; include("analysis/glorys_ekman_stress.jl"); end
#
# Reads per day siconc, usi, vsi and the 3-D uo, vo over the analyses' domain-wide box (on disk for Sep–Oct 2005 since
# 309) and ERA5's 10 m winds (as 309). τ_s: ice–ocean drag 5e-3 against the 0.5 m level, no turning angle (LIM2's
# reference, as 309–314), air–ice drag 1.63e-3. No GPU.

include("../validation_config.jl")

using Dates

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/sea_ice_energetics.jl")
include("../diagnostics/reanalysis_winds.jl")
include("../diagnostics/ekman_stress.jl")
include("../validation/glorys.jl")

glorys_ekman_run = command_line_option("run")
glorys_ekman_days = if !isnothing(glorys_ekman_run)
    run_toml = TOML.parsefile(glorys_ekman_run)
    from, to = DateTime(run_toml["time"]["start_date"]), DateTime(run_toml["time"]["end_date"])
    collect(Date(from):Day(1):Date(to - Millisecond(1)))
else
    from, to = command_line_option("from"), command_line_option("to")
    (isnothing(from) || isnothing(to)) && error("Which days? --run config.toml, or --from and --to")
    collect(Date(from):Day(1):Date(to) - Day(1))
end

function glorys_ekman_stress!(days; drag = 5e-3, air_drag = 1.63e-3, grid_date = first(days))
    stored = (; depths = Float64.(ekman_stress_settings.depths), ice_ocean_drag = Float64(drag),
                air_ice_drag = Float64(air_drag))
    up_to_date(path) = isfile(path) &&
        jldopen(f -> all(haskey(f, string(k)) && f[string(k)] == v for (k, v) in pairs(stored)), path)
    todo = [d for d in Date.(days) if !up_to_date(period_file("GLORYS", "ekman_stress", "cells", string(d)))]
    isempty(todo) && return @info "GLORYS Ekman stress: all $(length(days)) days already there"

    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([grid_date])); dataset = GLORYSDaily())
    pan  = region_masks(grid; set = "PAN", within = within_model_domain(grid))
    selection = ekman_stress_cells(pan)
    area = cell_areas(grid)
    Nx, Ny = size(grid)[1:2]
    ccc = (Center(), Center(), Center())
    λ = [λnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    maps = Dict{Any, Any}()
    @info "GLORYS Ekman stress: $(length(selection.cells)) cells, $(length(todo)) days to do"

    for date in todo
        read_on_grid(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                              size(v.data)[1:2] == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                              v)
        ℵ  = read_on_grid(:sea_ice_concentration).data
        uᵢ = read_on_grid(:sea_ice_u_velocity).data
        vᵢ = read_on_grid(:sea_ice_v_velocity).data
        u3 = read_on_grid(:u_velocity)
        v3 = read_on_grid(:v_velocity)
        zf = glorys_level_interfaces(u3.depth)
        Nk = size(u3.data, 3)
        τx, τy, _ = reanalysis_daily_wind_stress(ERA5HourlySingleLevel(), date, λ, φ; maps, region = reanalysis_era5_region,
                                                 air_density = sea_ice_energetics_settings.air_density, drag = air_drag)
        function glorys_column(i, j)
            column = Tuple{Float64, Float64, Float64}[]
            for n in 1:Nk
                u, v = u3.data[i, j, n], v3.data[i, j, n]
                (isfinite(u) && isfinite(v)) || break
                push!(column, (zf[n+1] - zf[n], u, v))
            end
            return column
        end
        day = ekman_stress_day(selection.cells, area, φ, ℵ, uᵢ, vᵢ, u3.data[:, :, 1], v3.data[:, :, 1], τx, τy,
                               glorys_column; drag)
        jldopen(period_file("GLORYS", "ekman_stress", "cells", string(date)), "w") do file
            foreach(((k, v),) -> file[string(k)] = v, pairs(day))
            file["member"] = Matrix(selection.member)
            file["names"]  = selection.names
            file["date"]   = string(date)
            foreach(((k, v),) -> file[string(k)] = v, pairs(stored))
        end
        @info "GLORYS Ekman stress: $date"
    end
end

glorys_ekman_stress!(glorys_ekman_days)

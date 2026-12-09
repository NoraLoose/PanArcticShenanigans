# Upper-ocean mixing, model against GLORYS: mixed-layer depth, upper-ocean stratification and surface salinity, each
# computed from the model's and from GLORYS's own temperature and salinity in the same way, on the model grid. Too much
# vertical mixing shows as deeper mixed layers, weaker stratification and a saltier surface in the same places.
#
#   julia --project=. analysis/surface_mixing.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--every 1]
#                     [--output-dir run folder]
#
# Days: the model's daily averages from --from to --to (default: the run's first day to the end of that month), every
# --every days, and GLORYS's daily means of the same days, read from its domain-wide files (validation/glorys.jl,
# analysis/download_glorys.jl). The script stops before reading if any of those GLORYS T or S files is missing.
#
# In every column, every day:
#   σ₀ = ρ(T, S, Z = 0) − 1000 kg/m³: density at the surface pressure, with the model's equation of state (TEOS-10,
#        the 55-term polynomial of SeawaterPolynomials) for both. GLORYS's thetao and so are used as the model uses
#        them (its initial state and open boundaries), so the two are treated alike.
#   mixed-layer depth: where σ₀ first exceeds σ₀(10 m) + 0.03 kg/m³, interpolated linearly between level centres; the
#        deepest wet level centre if it never does. Same threshold as CMIP6/OMIP's mlotst (Griffies et al. 2016,
#        "sigma_t", i.e. at the surface pressure); different reference: 10 m, as the observational climatologies
#        (de Boyer Montégut et al. 2004) and CMIP7's proposal (Treguier et al. 2023), instead of the first model level.
#        GLORYS's own mlotst (0.01 kg/m³) is not used: the point is the same definition for both.
#   stratification: σ₀(100 m) − σ₀(5 m), interpolated linearly; NaN where the column is shallower than 100 m.
#   surface salinity: the top level's (model: top cell; GLORYS: 0.49 m).
# Model depths are the reference levels (z-star motion of a few cm to a metre ignored); a partial bottom cell's centre
# is halfway between its top and the sea floor. GLORYS at its point nearest each model cell centre (as
# circulation_maps.jl). Means over the days; a column counts only if it has a value on every day.
#
# Writes surface_mixing_<from>_<to>.md (per PAN region and the Nordic Seas box: mixed-layer depth, stratification and
# surface salinity, model and GLORYS, and the share of the area where all three point to too much mixing) and .jld2
# to `output_dir`; figures surface_mixing_<from>_<to>_<diagnostic>.png (whole domain) and ..._nordic_<diagnostic>.png
# (Nordic Seas, Fram Strait, Barents opening) to `figure_dir`: model and GLORYS on one colour scale, and their
# difference. CPU.

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../domain.jl")              # φ_south
include("../diagnostics/regions.jl")
include("../validation/glorys.jl")   # read_glorys, glorys_domain_region, glorys_dir

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: rnodes, λnode, φnode   # λnode, φnode are not exported
using Oceananigans.Operators: Azᶜᶜᶜ
using Oceananigans.BuoyancyFormulations: SeawaterPolynomials
using CairoMakie, Dates, JLD2, Printf

const smx_eos = SeawaterPolynomials.TEOS10.TEOS10EquationOfState()
smx_σ₀(T, S) = SeawaterPolynomials.ρ(T, S, 0.0, smx_eos) - 1000

const smx_threshold = 0.03       # kg/m³
const smx_reference_depth = 10.0 # m
const smx_upper, smx_lower = 5.0, 100.0   # m, the stratification's two depths
const smx_nordic_box = (λ = (-30.0, 25.0), φ = (62.0, 82.0))   # Nordic Seas, Fram Strait, Barents Sea opening

smx_every = parse(Int, command_line_option("every", "1"))
smx_start = DateTime(config["time"]["start_date"])
smx_from  = Date(command_line_option("from", string(Date(smx_start))))
smx_to    = Date(command_line_option("to", string(lastdayofmonth(smx_from))))

smx_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("T", "S"))
smx_grid  = smx_saved["T"].grid
smx_times = smx_saved["T"].times
smx_Nx, smx_Ny, smx_Nz = size(smx_grid)

smx_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
smx_date(t) = Date(smx_start + Millisecond(round(Int, 1000 * t)) - smx_window)
smx_days = [(n, smx_date(smx_times[n])) for n in findall(>(0), smx_times) if smx_from ≤ smx_date(smx_times[n]) ≤ smx_to]
smx_days = smx_days[1:smx_every:end]
isempty(smx_days) && error("No daily average of $experiment between $smx_from and $smx_to")
smx_from, smx_to = first(smx_days)[2], last(smx_days)[2]

# GLORYS's files for these days must be on disk (no download from here)
smx_glorys_file(name, day) = metadata_path(Metadatum(name; dataset = GLORYSDaily(), date = DateTime(day),
                                                     region = glorys_domain_region(), dir = glorys_dir))
smx_missing = [(day, name) for (_, day) in smx_days for name in (:temperature, :salinity) if !isfile(smx_glorys_file(name, day))]
isempty(smx_missing) || error("$(length(smx_missing)) GLORYS T/S files missing for $smx_from to $smx_to (first: " *
                              "$(first(smx_missing))): run analysis/download_glorys.jl --from $smx_from --to $smx_to " *
                              "--variables temperature,salinity first")

#####
##### Geometry: cell centres, sea floor, the depths of the wet level centres in each column (from the surface down)
#####

smx_underlying = smx_grid.underlying_grid
smx_λ = [λnode(i, j, 1, smx_underlying, Center(), Center(), Center()) for i in 1:smx_Nx, j in 1:smx_Ny]
smx_φ = [φnode(i, j, 1, smx_underlying, Center(), Center(), Center()) for i in 1:smx_Nx, j in 1:smx_Ny]
smx_λ = mod.(smx_λ .+ 180, 360) .- 180
smx_H = max.(-Array(smx_grid.immersed_boundary.bottom_height[1:smx_Nx, 1:smx_Ny, 1]), 0.0)
smx_A = [Azᶜᶜᶜ(i, j, 1, smx_underlying) for i in 1:smx_Nx, j in 1:smx_Ny]
smx_zf = Float64.(collect(rnodes(smx_underlying, Face())))   # Nz + 1 interfaces, bottom first
length(smx_zf) == smx_Nz + 1 || error("Expected $(smx_Nz + 1) interfaces, found $(length(smx_zf))")
smx_land = smx_H .≤ 0

# Levels k (bottom first) wet in column (i, j), and their centre depths (m, positive down), surface first
function smx_model_column(i, j)
    H = smx_H[i, j]
    ks, depths = Int[], Float64[]
    for k in smx_Nz:-1:1
        top, bottom = -smx_zf[k+1], -smx_zf[k]   # depths of the cell's top and bottom
        top < H || break
        push!(ks, k); push!(depths, (top + min(bottom, H)) / 2)
    end
    return ks, depths
end
smx_columns = [smx_model_column(i, j) for i in 1:smx_Nx, j in 1:smx_Ny]

#####
##### One column: σ₀ at a depth, the mixed-layer depth, the stratification
#####

# σ₀ at depth d from the level centres (depths increasing): the top value above the first centre, NaN below the last
function smx_at(depths, σ, d)
    d ≤ depths[1] && return σ[1]
    for m in 2:length(depths)
        if d ≤ depths[m]
            w = (d - depths[m-1]) / (depths[m] - depths[m-1])
            return (1 - w) * σ[m-1] + w * σ[m]
        end
    end
    return NaN
end

function smx_mixed_layer_depth(depths, σ)
    isempty(depths) && return NaN
    σ_reference = smx_at(depths, σ, smx_reference_depth)
    isfinite(σ_reference) || return depths[end]   # column shallower than the reference depth: mixed to the bottom
    target = σ_reference + smx_threshold
    d_previous, σ_previous = smx_reference_depth, σ_reference
    for m in eachindex(depths)
        depths[m] ≤ smx_reference_depth && continue
        if σ[m] ≥ target
            return d_previous + (target - σ_previous) / (σ[m] - σ_previous) * (depths[m] - d_previous)
        end
        d_previous, σ_previous = depths[m], σ[m]
    end
    return depths[end]
end

smx_stratification(depths, σ) = isempty(depths) ? NaN : smx_at(depths, σ, smx_lower) - smx_at(depths, σ, smx_upper)

# Sums over the days of the three diagnostics, and how many days had a value
smx_sums() = (; mld = zeros(smx_Nx, smx_Ny), strat = zeros(smx_Nx, smx_Ny), sss = zeros(smx_Nx, smx_Ny),
                n_mld = zeros(Int, smx_Nx, smx_Ny), n_strat = zeros(Int, smx_Nx, smx_Ny), n_sss = zeros(Int, smx_Nx, smx_Ny))

function smx_add!(sums, i, j, depths, σ, surface_salinity)
    mld, strat = smx_mixed_layer_depth(depths, σ), smx_stratification(depths, σ)
    isfinite(mld) && (sums.mld[i, j] += mld; sums.n_mld[i, j] += 1)
    isfinite(strat) && (sums.strat[i, j] += strat; sums.n_strat[i, j] += 1)
    isfinite(surface_salinity) && (sums.sss[i, j] += surface_salinity; sums.n_sss[i, j] += 1)
    return nothing
end

# Means over the days; NaN on land and wherever a day had no value
function smx_means(sums, ndays)
    mean(x, n) = [n[I] == ndays && !smx_land[I] ? x[I] / ndays : NaN for I in CartesianIndices(x)]
    return (; mld = mean(sums.mld, sums.n_mld), strat = mean(sums.strat, sums.n_strat), sss = mean(sums.sss, sums.n_sss))
end

#####
##### The model
#####

smx_model_sums = smx_sums()
for (d, (n, date)) in enumerate(smx_days)
    model_T = Array{Float64}(interior(smx_saved["T"][n]))
    model_S = Array{Float64}(interior(smx_saved["S"][n]))
    Threads.@threads for j in 1:smx_Ny
        for i in 1:smx_Nx
            smx_land[i, j] && continue
            ks, depths = smx_columns[i, j]
            isempty(ks) && continue
            σ = [smx_σ₀(model_T[i, j, k], model_S[i, j, k]) for k in ks]
            smx_add!(smx_model_sums, i, j, depths, σ, model_S[i, j, ks[1]])
        end
    end
    @info @sprintf("Model: %d / %d days (%s)", d, length(smx_days), date)
end
smx_model = smx_means(smx_model_sums, length(smx_days))

#####
##### GLORYS, at the point nearest each model cell centre
#####

smx_φmin = max(φ_south, floor(minimum(smx_φ)) - 1)
smx_region = BoundingBox(longitude = (-180, 180), latitude = (smx_φmin, 90))
smx_nearest = nothing   # (i, j) of the GLORYS point nearest each model cell centre, set on the first day
smx_glorys_sums = smx_sums()
for (d, (_, date)) in enumerate(smx_days)
    glorys_T = read_glorys(:temperature, GLORYSDaily(), smx_region; date = DateTime(date))
    glorys_S = read_glorys(:salinity,    GLORYSDaily(), smx_region; date = DateTime(date))
    if isnothing(smx_nearest)
        Δλ, Δφ = glorys_T.lon[2] - glorys_T.lon[1], glorys_T.lat[2] - glorys_T.lat[1]
        global smx_nearest = [(clamp(round(Int, (smx_λ[i, j] - glorys_T.lon[1]) / Δλ) + 1, 1, length(glorys_T.lon)),
                               clamp(round(Int, (smx_φ[i, j] - glorys_T.lat[1]) / Δφ) + 1, 1, length(glorys_T.lat)))
                              for i in 1:smx_Nx, j in 1:smx_Ny]
    end
    Threads.@threads for j in 1:smx_Ny
        for i in 1:smx_Nx
            smx_land[i, j] && continue
            gi, gj = smx_nearest[i, j]
            depths, σ = Float64[], Float64[]
            for k in eachindex(glorys_T.depth)   # surface first; GLORYS is NaN below its sea floor
                t, s = glorys_T.data[gi, gj, k], glorys_S.data[gi, gj, k]
                (isfinite(t) && isfinite(s)) || break
                push!(depths, glorys_T.depth[k]); push!(σ, smx_σ₀(t, s))
            end
            isempty(depths) && continue   # land in GLORYS here
            smx_add!(smx_glorys_sums, i, j, depths, σ, glorys_S.data[gi, gj, 1])
        end
    end
    @info @sprintf("GLORYS: %d / %d days (%s)", d, length(smx_days), date)
end
smx_glorys = smx_means(smx_glorys_sums, length(smx_days))

#####
##### Per PAN region and the Nordic Seas box
#####

smx_in_box(λ, φ, box) = box.λ[1] ≤ λ ≤ box.λ[2] && box.φ[1] ≤ φ ≤ box.φ[2]
smx_nordic = smx_in_box.(smx_λ, smx_φ, Ref(smx_nordic_box))
smx_regions = region_masks(smx_grid; set = "PAN")
smx_names = Dict(zip(smx_regions.codes, smx_regions.names))

# Area-weighted means over the cells with values in both; for the stratification only the columns deeper than 100 m.
# Overmixing: the share of the area (cells with all three in both) where the model's mixed layer is deeper, its
# stratification weaker and its surface saltier than GLORYS's
function smx_region_numbers(mask)
    numbers = Dict{Symbol, Any}()
    for name in (:mld, :strat, :sss)
        m, g = getproperty(smx_model, name), getproperty(smx_glorys, name)
        cells = mask .& isfinite.(m) .& isfinite.(g)
        a = smx_A[cells]
        numbers[name] = any(cells) ? (sum(m[cells] .* a) / sum(a), sum(g[cells] .* a) / sum(a)) : (NaN, NaN)
    end
    all3 = mask .& isfinite.(smx_model.mld) .& isfinite.(smx_glorys.mld) .& isfinite.(smx_model.strat) .&
           isfinite.(smx_glorys.strat) .& isfinite.(smx_model.sss) .& isfinite.(smx_glorys.sss)
    over = all3 .& (smx_model.mld .> smx_glorys.mld) .& (smx_model.strat .< smx_glorys.strat) .& (smx_model.sss .> smx_glorys.sss)
    numbers[:overmixing] = any(all3) ? sum(smx_A[over]) / sum(smx_A[all3]) : NaN
    numbers[:area] = sum(smx_A[mask .& .!smx_land]) / 1e12   # 10⁶ km²
    return numbers
end

smx_rows = [(code, "$code $(smx_names[code])", smx_regions.masks[code]) for code in smx_regions.codes
            if any(smx_regions.masks[code] .& .!smx_land)]
push!(smx_rows, ("NORDIC", "Nordic Seas box ($(smx_nordic_box.λ[1])–$(smx_nordic_box.λ[2])°E, " *
                 "$(smx_nordic_box.φ[1])–$(smx_nordic_box.φ[2])°N)", smx_nordic))
smx_table = Dict(code => smx_region_numbers(mask) for (code, _, mask) in smx_rows)

smx_name = "surface_mixing_$(smx_from)_$(smx_to)"
smx_report = IOBuffer()
println(smx_report, "# Upper-ocean mixing: $experiment against GLORYS\n")
println(smx_report, "Means over $(length(smx_days)) days, $smx_from to $smx_to (every $smx_every), of the model's daily ",
        "averages and GLORYS's daily means, both from their own T and S with TEOS-10 at the surface pressure (σ₀). ",
        "Mixed-layer depth (MLD): σ₀ > σ₀(10 m) + $smx_threshold kg/m³. Stratification: σ₀(100 m) − σ₀(5 m), columns ",
        "deeper than 100 m only. SSS: top level. Area-weighted over the region's cells with values in both. ",
        "Overmixing: share of the area where the model's MLD is deeper, its stratification weaker and its SSS saltier ",
        "than GLORYS's, all three.\n")
println(smx_report, "| Region | area (10⁶ km²) | MLD model / GLORYS (m) | Δσ₀ model / GLORYS (kg/m³) | SSS model / GLORYS | SSS model − GLORYS | overmixing (% of area) |")
println(smx_report, "|---|---|---|---|---|---|---|")
for (code, label, _) in smx_rows
    r = smx_table[code]
    (mld_m, mld_g), (strat_m, strat_g), (sss_m, sss_g) = r[:mld], r[:strat], r[:sss]
    println(smx_report, @sprintf("| %s | %.2f | %.1f / %.1f | %.2f / %.2f | %.2f / %.2f | %+.2f | %.0f |", label, r[:area],
                                 mld_m, mld_g, strat_m, strat_g, sss_m, sss_g, sss_m - sss_g, 100 * r[:overmixing]))
end
smx_report_file = joinpath(output_dir, "$smx_name.md")
write(smx_report_file, take!(smx_report))
print(read(smx_report_file, String))

jldopen(joinpath(output_dir, "$smx_name.jld2"), "w") do file
    file["experiment"] = experiment
    file["from"], file["to"], file["days"] = string(smx_from), string(smx_to), length(smx_days)
    file["lon"], file["lat"] = Float32.(smx_λ), Float32.(smx_φ)
    file["bottom_depth"] = Float32.(smx_H)
    file["criteria"] = (threshold = smx_threshold, reference_depth = smx_reference_depth,
                        stratification_depths = (smx_upper, smx_lower))
    for (source, x) in (("model", smx_model), ("glorys", smx_glorys)), name in (:mld, :strat, :sss)
        file["$source/$name"] = Float32.(getproperty(x, name))
    end
end
@info "Wrote $smx_report_file and $(joinpath(output_dir, "$smx_name.jld2"))"

#####
##### Figures: model and GLORYS on one colour scale, and model − GLORYS; whole domain and the Nordic Seas box
#####

const smx_specs = [(name = :mld,   label = "mixed-layer depth (m)",       colormap = :viridis),
                   (name = :strat, label = "σ₀(100 m) − σ₀(5 m) (kg/m³)", colormap = :cividis),
                   (name = :sss,   label = "surface salinity",            colormap = :haline)]

# Colour range from GLORYS's values in the window (2nd to 98th percentile), so model and GLORYS share it
function smx_range(values)
    v = sort(filter(isfinite, vec(values)))
    isempty(v) && return (0.0, 1.0)
    low, high = v[max(1, round(Int, 0.02length(v)))], v[max(1, round(Int, 0.98length(v)))]
    return low < high ? (low, high) : (low - 1, high + 1)
end
function smx_symmetric(values)
    v = sort(abs.(filter(isfinite, vec(values))))
    isempty(v) && return 1.0
    return max(v[max(1, round(Int, 0.95length(v)))], eps())
end

function smx_index_window(selection)
    cells = findall(selection .& .!smx_land)
    is = minimum(I[1] for I in cells):maximum(I[1] for I in cells)
    js = minimum(I[2] for I in cells):maximum(I[2] for I in cells)
    return is, js
end

function smx_figures(suffix, is, js)
    for spec in smx_specs
        m = getproperty(smx_model, spec.name)[is, js]
        g = getproperty(smx_glorys, spec.name)[is, js]
        nx, ny = length(is), length(js)
        crange = smx_range(g)
        Δ = m .- g
        Δmax = smx_symmetric(Δ)
        figure = Figure(size = (1800, round(Int, 600 * ny / nx) + 200))
        Label(figure[0, 1:3], "$experiment: $(spec.label), $smx_from to $smx_to ($(length(smx_days)) days); grey: land or no value";
              fontsize = 18)
        local hm
        for (c, (title, x)) in enumerate((("model", m), ("GLORYS", g)))
            ax = Axis(figure[1, c]; title, aspect = DataAspect())
            hidedecorations!(ax)
            hm = heatmap!(ax, 1:nx, 1:ny, x; colormap = spec.colormap, colorrange = crange, nan_color = :grey80,
                          lowclip = :black, highclip = :yellow)
            contour!(ax, 1:nx, 1:ny, smx_H[is, js]; levels = [500.0], color = :black, linewidth = 0.4)
        end
        Colorbar(figure[2, 1:2], hm; vertical = false, label = spec.label, flipaxis = false)
        ax = Axis(figure[1, 3]; title = "model − GLORYS", aspect = DataAspect())
        hidedecorations!(ax)
        hd = heatmap!(ax, 1:nx, 1:ny, Δ; colormap = :balance, colorrange = (-Δmax, Δmax), nan_color = :grey80,
                      lowclip = :black, highclip = :yellow)
        contour!(ax, 1:nx, 1:ny, smx_H[is, js]; levels = [500.0], color = :black, linewidth = 0.4)
        Colorbar(figure[2, 3], hd; vertical = false, label = "model − GLORYS", flipaxis = false)
        file = joinpath(figure_dir, "$(smx_name)$(suffix)_$(spec.name).png")
        save(file, figure)
        @info "Wrote $file"
    end
end

smx_figures("", smx_index_window(trues(smx_Nx, smx_Ny))...)
smx_figures("_nordic", smx_index_window(smx_nordic)...)

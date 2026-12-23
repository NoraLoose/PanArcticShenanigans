# How much of the wind's push reaches the ocean under the ice, measured from the ocean itself (patch 318;
# claude/sea-ice-investigation-plan.md, 20 Dec). The surface stress τ that reaches the ocean sets the ageostrophic
# (Ekman) transport of the layer above the depth H it reaches:
#
#     f ẑ × M_E = τ / ρₒ   →   τ_est = ρₒ f (−M_Ey, M_Ex),     M_E = ∫_{−H}^{0} (u − u(−H)) dz
#
# u(−H) stands for the flow below the Ekman layer (geostrophic, assumed the same at −H as above it). The same estimator
# for both models, from their daily means: the model (its stress known exactly, so it calibrates the estimator) and
# GLORYS (its stress not published: C_w, turning angle and reference velocity unknown). Two references:
#
#   τₐ    the wind's stress on the cell (ρₐ Cₐ |U| U, same Cₐ over ice and water): what each model's ocean would get
#         with no ice. ρₒ f M_E · τₐ / |τₐ|² is the fraction of the wind's push reaching the ocean; with the same winds,
#         the two models' fractions compare directly.
#   τ_s   each model's own surface stress as the analyses compute it, ℵ τ_io + (1 − ℵ) τₐ, τ_io = ρₒ C_w |uᵢ − uₒ| (uᵢ − uₒ)
#         against its reference level (the model's top cell, C_w from the config; GLORYS's 0.5 m level, C_w 5e-3).
#         The model's ratio to it says how good the estimator is; GLORYS's ratio to it says whether its real coupling
#         is the assumed one (≈ the model's ratio) or stronger (≈ 1.4× it: patch 314's inference).
#
# Regression coefficients over a group of cells and days, area-weighted: r = Σ A τ_est·τ_ref / Σ A |τ_ref|², and the
# angle from τ_ref to τ_est (degrees, anticlockwise; ~0 if the estimate is a stress). Only compact ice (ℵ ≥
# minimum_concentration), so the open-water part (with Cₐ for the water too) is ≤ 10 %. Two versions:
#   total      the daily values themselves
#   anomaly    each cell's departure from its own mean over the days it is used, for M_E and τ alike: removes the
#              persistent geostrophic shear of the upper ocean (the Beaufort Gyre's halocline), which the total version
#              takes for Ekman transport where it lines up with the mean wind. The response to the day-to-day winds.
# Three depths H (ekman_stress_settings.depths): a ratio that holds across them is the Ekman layer's; one that grows
# with H picks up geostrophic shear. Columns shallower than H (no level centre below it) are left out at that H.
# Daily means: the inertial oscillation (12.4–13 h) is not removed by a 24 h mean; it averages out over the days. The
# tendency ∂M/∂t is neglected (small over a day against f M).

const ekman_stress_settings = (; depths = [30.0, 50.0, 80.0], minimum_concentration = 0.9, minimum_days = 10,
                                 ocean_density = 1026.0, Ω = 7.2921e-5)

const ekman_stress_groups = ("EUBA" => ("EUBA",), "AMBA" => ("AMBA",), "BASINS" => ("EUBA", "AMBA"),
                             "SHELVES" => ("BRTS", "KARA", "LPES", "CHSH"), "CAA" => ("CACH",))

coriolis_parameter(φ) = 2 * ekman_stress_settings.Ω * sind(φ)

# The cells of each group in a PAN region set: (cells = CartesianIndex list of the union, member = Bool (cell, group))
function ekman_stress_cells(pan; groups = ekman_stress_groups)
    in_group = map(groups) do (_, members)
        present = [pan.masks[c] for c in members if haskey(pan.masks, c)]
        isempty(present) ? falses(size(first(values(pan.masks)))) : reduce(.|, present)
    end
    cells = findall(reduce(.|, collect(in_group)))
    member = BitMatrix([g[c] for c in cells, g in in_group])
    return (; cells, member, names = [first(g) for g in groups])
end

"""
    ekman_transport(column, H)

(M_Ex, M_Ey) = ∫_{−H}^{0} (u − u(−H)) dz (m²/s) of one water column, `column` = [(Δz, u, v), …] from the surface down;
u(−H) linear between the level centres around −H. (NaN, NaN) if no level centre lies below −H.
"""
function ekman_transport(column, H)
    tops = cumsum([0.0; [c[1] for c in column]])
    centres = [tops[n] + column[n][1] / 2 for n in eachindex(column)]
    below = findfirst(≥(H), centres)
    (isnothing(below) || below == 1) && return (NaN, NaN)
    w = (H - centres[below-1]) / (centres[below] - centres[below-1])
    uH = (1 - w) * column[below-1][2] + w * column[below][2]
    vH = (1 - w) * column[below-1][3] + w * column[below][3]
    Mx = My = 0.0
    for n in eachindex(column)
        overlap = min(tops[n+1], H) - tops[n]
        overlap > 0 || break
        Mx += overlap * (column[n][2] - uH)
        My += overlap * (column[n][3] - vH)
    end
    return (Mx, My)
end

"""
    ekman_stress_day(cells, area, φ, ℵ, uᵢ, vᵢ, uₒ, vₒ, τx, τy, column; drag)

One day's values at `cells` (Float32): ℵ, the wind stress τₐ (N, 2), the model's own surface stress τ_s (N, 2), and
the Ekman estimate τ_est (N, H, 2) at each depth of ekman_stress_settings; `column(i, j)` gives the water column from the
surface down as [(Δz, u, v), …]. Velocities and stresses in the same axes (the model's cell axes, or east–north).
"""
function ekman_stress_day(cells, area, φ, ℵ, uᵢ, vᵢ, uₒ, vₒ, τx, τy, column; drag,
                          ρₒ = ekman_stress_settings.ocean_density, depths = ekman_stress_settings.depths)
    N, D = length(cells), length(depths)
    out = (; area = Float32[area[c] for c in cells], ℵ = fill(NaN32, N), τa = fill(NaN32, N, 2), τs = fill(NaN32, N, 2),
             τe = fill(NaN32, N, D, 2))
    for (n, c) in enumerate(cells)
        a = ℵ[c]
        isfinite(a) || continue
        out.ℵ[n] = a
        tx, ty = τx[c], τy[c]
        out.τa[n, 1], out.τa[n, 2] = tx, ty
        su, sv = uᵢ[c] - uₒ[c], vᵢ[c] - vₒ[c]
        if isfinite(su) && isfinite(sv)
            s = hypot(su, sv)
            out.τs[n, 1] = a * ρₒ * drag * s * su + (1 - a) * tx
            out.τs[n, 2] = a * ρₒ * drag * s * sv + (1 - a) * ty
        end
        col = column(c[1], c[2])
        f = coriolis_parameter(φ[c])
        for (d, H) in enumerate(depths)
            Mx, My = ekman_transport(col, H)
            out.τe[n, d, 1] = -ρₒ * f * My
            out.τe[n, d, 2] =  ρₒ * f * Mx
        end
    end
    return out
end

"""
    ekman_stress_regressions(days, member; names)

From a list of `ekman_stress_day` results over the same cells: per group (columns of `member`) and depth, for the
total and anomaly versions, the regression coefficients of τ_est on τₐ and on τ_s, the angles, the mean |τₐ| and the
number of cell-days. A NamedTuple of arrays (group, depth).
"""
function ekman_stress_regressions(days, member; names, settings = ekman_stress_settings)
    N, D = size(first(days).τe)[1:2]
    G, T = size(member, 2), length(days)
    stack3(f) = cat((f(d) for d in days)...; dims = ndims(f(first(days))) + 1)   # time last
    A  = Float64.(first(days).area)
    ℵ  = stack3(d -> d.ℵ)                 # (N, T)
    τa = stack3(d -> d.τa)                # (N, 2, T)
    τs = stack3(d -> d.τs)
    τe = stack3(d -> d.τe)                # (N, D, 2, T)

    result(f) = [f(g, d) for g in 1:G, d in 1:D]
    function sums(g, d, anomaly)
        used = falses(N, T)
        for t in 1:T, n in 1:N
            used[n, t] = member[n, g] && ℵ[n, t] ≥ settings.minimum_concentration &&
                         all(isfinite, (τa[n, 1, t], τa[n, 2, t], τs[n, 1, t], τs[n, 2, t], τe[n, d, 1, t], τe[n, d, 2, t]))
        end
        mean_of(x, n) = (ts = findall(view(used, n, :)); isempty(ts) ? 0.0 : sum(Float64(x[t]) for t in ts) / length(ts))
        S = zeros(9)   # e·a, a·a, e×a, e·s, s·s, e×s, A|a|, count, A
        for n in 1:N
            ts = findall(view(used, n, :))
            (isempty(ts) || (anomaly && length(ts) < settings.minimum_days)) && continue
            m = anomaly ? (mean_of(view(τe, n, d, 1, :), n), mean_of(view(τe, n, d, 2, :), n),
                           mean_of(view(τa, n, 1, :), n), mean_of(view(τa, n, 2, :), n),
                           mean_of(view(τs, n, 1, :), n), mean_of(view(τs, n, 2, :), n)) : ntuple(_ -> 0.0, 6)
            for t in ts
                ex, ey = τe[n, d, 1, t] - m[1], τe[n, d, 2, t] - m[2]
                ax, ay = τa[n, 1, t] - m[3], τa[n, 2, t] - m[4]
                sx, sy = τs[n, 1, t] - m[5], τs[n, 2, t] - m[6]
                S[1] += A[n] * (ex * ax + ey * ay); S[2] += A[n] * (ax^2 + ay^2); S[3] += A[n] * (ax * ey - ay * ex)
                S[4] += A[n] * (ex * sx + ey * sy); S[5] += A[n] * (sx^2 + sy^2); S[6] += A[n] * (sx * ey - sy * ex)
                S[7] += A[n] * hypot(τa[n, 1, t], τa[n, 2, t]); S[8] += 1; S[9] += A[n]
            end
        end
        return S
    end
    out = Dict{Symbol, Any}()
    for (label, anomaly) in (("total", false), ("anomaly", true))
        S = result((g, d) -> sums(g, d, anomaly))
        out[Symbol("r_wind_", label)]     = map(s -> s[1] / s[2], S)
        out[Symbol("angle_wind_", label)] = map(s -> rad2deg(atan(s[3], s[1])), S)
        out[Symbol("r_own_", label)]      = map(s -> s[4] / s[5], S)
        out[Symbol("angle_own_", label)]  = map(s -> rad2deg(atan(s[6], s[4])), S)
        out[Symbol("cell_days_", label)]  = map(s -> s[8], S)
        label == "total" && (out[:mean_wind_stress] = map(s -> s[7] / s[9], S))   # area-weighted mean |τₐ|, N/m²
    end
    ks = Tuple(sort(collect(keys(out))))
    return merge((; names, depths = settings.depths), NamedTuple{ks}(Tuple(out[k] for k in ks)))
end

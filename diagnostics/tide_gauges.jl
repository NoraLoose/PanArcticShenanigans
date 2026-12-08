# The run's free surface at tide gauges (analysis/tide_gauges.jl): the nearest wet cell of each station, and the
# statistics of a model series against an observed one.

using Dates, Statistics

great_circle_km(λ₁, φ₁, λ₂, φ₂) =
    2 * 6371 * asin(sqrt(sind((φ₂ - φ₁) / 2)^2 + cosd(φ₁) * cosd(φ₂) * sind((λ₂ - λ₁) / 2)^2))

# The nearest wet cell (bottom < 0) of each station (with lon, lat) on cells at longitudes λ and latitudes φ (matrices,
# like `bottom`): its indices, position, depth and distance (km). Inside a fjord the model can't resolve, the nearest
# wet cell is out on the coast, kilometres away.
function nearest_wet_cells(stations, λ, φ, bottom)
    map(stations) do s
        distance = [bottom[k] < 0 ? great_circle_km(s.lon, s.lat, λ[k], φ[k]) : Inf for k in CartesianIndices(bottom)]
        k = argmin(distance)
        isfinite(distance[k]) || error("No wet cell at all")
        (; i = k[1], j = k[2], lon = λ[k], lat = φ[k], depth = -bottom[k], distance_km = distance[k])
    end
end

# Correlation, standard deviations and rms difference of `model` against `observed`, each without its mean, over the
# values both have (finite); NaN with fewer than 3
function tide_gauge_statistics(model, observed)
    both = isfinite.(model) .& isfinite.(observed)
    count(both) < 3 && return (; n = count(both), r = NaN, σ_model = NaN, σ_observed = NaN, rms = NaN)
    m, o = model[both] .- mean(model[both]), observed[both] .- mean(observed[both])
    return (; n = count(both), r = cor(m, o), σ_model = std(m), σ_observed = std(o), rms = sqrt(mean((m .- o) .^ 2)))
end

# Daily means (by the day each window starts) of the windows of length `window` ending at `ends` that have both, for
# days with at least 3/4 of their windows: the days, and the model's and the observed means (NaN on other days)
function daily_means(model, observed, ends, window)
    days = Date.(ends .- window)
    unique_days = unique(days)
    per_day = round(Int, Day(1) / window)
    means = map(unique_days) do d
        k = (days .== d) .& isfinite.(model) .& isfinite.(observed)
        count(k) ≥ 0.75 * per_day ? (mean(model[k]), mean(observed[k])) : (NaN, NaN)
    end
    return unique_days, first.(means), last.(means)
end

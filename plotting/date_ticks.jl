# Absolute dates on a time axis drawn in days since `start` (a Date or DateTime): ticks on the first of the month,
# labelled "Sep 2005", every 1, 2, 3, 4, 6 or 12 months (aligned on January) or every few years, whichever first gives
# at most `max_ticks` ticks between `first_day` and `last_day` (days since `start`). Spans too short for two month
# starts get the 1st, 11th and 21st of each month ("11 Sep 2005"), then ticks every 5, 2 or 1 days, then every 12 or 6
# hours ("11 Sep 06:00"); spans too short for any of those keep the plain axis in days. Returns the Axis keywords
# (; xticks, xlabel). A tick can fall on the run's last day, at the panel's right edge: figures give the right side
# room for its label (date_figure_padding).
#
#   Axis(fig[1, 1]; date_axis(start, first_day, last_day)..., ylabel = "…")

using CairoMakie, Dates

const date_figure_padding = (16, 40, 16, 16)   # Figure's (left, right, bottom, top): room for a date at the right edge

function date_axis(start, first_day, last_day; max_ticks = 4)
    start = DateTime(start)
    moment(days) = start + Millisecond(round(Int64, days * 86_400_000))
    days_since_start(t) = Dates.value(t - start) / 86_400_000
    t₁, t₂ = moment(first_day), moment(last_day)

    first_month = DateTime(year(t₁), month(t₁))
    first_month < t₁ && (first_month += Month(1))
    month_starts = collect(first_month:Month(1):t₂)

    for step in (1, 2, 3, 4, 6, 12, 24, 36, 60, 120)
        chosen = step ≤ 12 ? filter(t -> (month(t) - 1) % step == 0, month_starts) :
                             filter(t -> month(t) == 1 && year(t) % (step ÷ 12) == 0, month_starts)
        if 2 ≤ length(chosen) ≤ max_ticks
            return (; xticks = (days_since_start.(chosen), Dates.format.(chosen, "u yyyy")), xlabel = "")
        end
        length(chosen) < 2 && break   # fewer than two month starts in the span: short run
    end

    tenths = filter(t -> day(t) in (1, 11, 21), collect(floor(t₁, Day):Day(1):t₂))
    tenths = filter(≥(t₁), tenths)
    length(tenths) > max_ticks && (tenths = filter(t -> day(t) == 1, tenths))
    2 ≤ length(tenths) ≤ max_ticks &&
        return (; xticks = (days_since_start.(tenths), Dates.format.(tenths, "d u yyyy")), xlabel = "")

    # Shorter spans (storm windows, test runs): every 5, 2 or 1 days (evenly spaced across month ends), then every
    # 12 or 6 hours, whichever first gives at most `max_ticks` ticks
    days_in_span = filter(≥(t₁), collect(floor(t₁, Day):Day(1):t₂))
    for step in (5, 2, 1)
        chosen = filter(t -> Dates.value(Date(t)) % step == 0, days_in_span)
        2 ≤ length(chosen) ≤ max_ticks &&
            return (; xticks = (days_since_start.(chosen), Dates.format.(chosen, "d u yyyy")), xlabel = "")
    end
    for step in (12, 6)
        chosen = filter(≥(t₁), collect(floor(t₁, Hour(step)):Hour(step):t₂))
        2 ≤ length(chosen) ≤ max_ticks &&
            return (; xticks = (days_since_start.(chosen), Dates.format.(chosen, "d u HH:MM")), xlabel = "")
    end

    # Spans shorter than two 6-hour ticks, or too long for any of the above: the plain axis in days. Makie's
    # `automatic`, qualified: CairoMakie does not export it
    return (; xticks = Makie.automatic, xlabel = "days since $(Date(start))")
end

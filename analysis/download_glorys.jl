# Download GLORYS over the whole domain (all longitudes, φ_south to 90°N, all depths), one file per variable and day,
# into data_dir (paths.toml or your paths_local.toml), so that analyses never wait for downloads: validation/glorys.jl
# cuts every region out of these files. Files already on disk are skipped; the days go in order, all variables of a day
# before the next day, so an interrupted download leaves whole days. Serial (one request at a time to Copernicus Marine).
#
#   julia +1.13 --project=. analysis/download_glorys.jl --from 2004-09-01 --to 2006-09-01
#
# or in a REPL (a new module name per run):
#
#   empty!(Base.ARGS); append!(Base.ARGS, ["--from", "2004-09-01", "--to", "2006-09-01"])
#   @eval module GlorysDownload1; include("analysis/download_glorys.jl"); end
#
# Options: --from, --to (first and last day, both included), --variables (comma-separated, default: all nine below),
# --dry-run (count what is missing and stop). One 3-D variable is ~0.23 GB per day; check the free space first.

include("../validation_config.jl")   # data_dir, command_line_option
include("../domain.jl")              # φ_south
include("../validation/glorys.jl")

using Dates

download_glorys_variables = [:temperature, :salinity, :u_velocity, :v_velocity, :free_surface,
                             :sea_ice_concentration, :sea_ice_thickness, :sea_ice_u_velocity, :sea_ice_v_velocity]

download_glorys_first_day = Date(command_line_option("from", "2004-09-01"))
download_glorys_last_day  = Date(command_line_option("to", "2006-09-01"))
download_glorys_names     = Symbol.(split(command_line_option("variables", join(download_glorys_variables, ",")), ","))
download_glorys_dry_run   = "--dry-run" in ARGS

download_glorys_metadatum(name, day) =
    Metadatum(name; dataset = GLORYSDaily(), date = DateTime(day), region = glorys_domain_region(), dir = glorys_dir)

function download_glorys_missing(days, names)
    return [(day, name) for day in days for name in names
            if !isfile(metadata_path(download_glorys_metadatum(name, day)))]
end

# One file, a few tries 30 s apart; a file left by a failed try is removed first
function download_glorys_file(name, day; tries = 3)
    metadatum = download_glorys_metadatum(name, day)
    for attempt in 1:tries
        try
            return Downloads.download(metadatum)
        catch error
            path = metadata_path(metadatum)
            isfile(path) && rm(path)
            attempt == tries && rethrow()
            @warn "GLORYS $name $day: try $attempt failed ($(sprint(showerror, error)[1:min(end, 200)])); again in 30 s"
            sleep(30)
        end
    end
end

function download_glorys(days, names; dry_run = false)
    static = Metadatum(:depth; dataset = GLORYSStatic(), region = glorys_domain_region(), dir = glorys_dir)
    isfile(metadata_path(static)) || dry_run || Downloads.download(static)

    missing_files = download_glorys_missing(days, names)
    @info "GLORYS over the domain, $(first(days)) to $(last(days)), $(join(names, ", ")): " *
          "$(length(missing_files)) of $(length(days) * length(names)) files to download, into $glorys_dir"
    dry_run && return nothing

    started = time()
    for (n, (day, name)) in enumerate(missing_files)
        download_glorys_file(name, day)
        elapsed = (time() - started) / 3600
        remaining = elapsed / n * (length(missing_files) - n)
        @info @sprintf("GLORYS %s %s: %d of %d done, %.1f h so far, ~%.1f h to go", name, day, n,
                       length(missing_files), elapsed, remaining)
    end
    @info "GLORYS download done"
    return nothing
end

download_glorys(download_glorys_first_day:Day(1):download_glorys_last_day, download_glorys_names;
                dry_run = download_glorys_dry_run)

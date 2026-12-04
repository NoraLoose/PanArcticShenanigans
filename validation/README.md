# Validation

Compare a run with observations and reanalyses: heat, salt and freshwater content and mean temperature and salinity
profiles by region, and transports through the gateways.

## Quickstart

```bash
julia +1.13 --project=. analysis/compare_with_validation.jl config_myname.toml
```

This is the only command you normally need. It computes whatever is missing (the datasets' diagnostics, the run's
own) and writes the figures to `figure_dir`; what is already there is reused. The first time, it downloads WOA23 (about 75 GB transferred, 7 GB kept) and computes GLORYS for the run's days; after
that, a new run of the same period only needs its own diagnostics. Set `validation_dir` (where datasets and their
diagnostics go) in your `paths_local.toml` (see the main [README](../README.md)).

Several runs go in the same figures, told apart by their experiment names:

```bash
julia +1.13 --project=. analysis/compare_with_validation.jl config_a.toml config_b.toml --colors red,royalblue
```

Each run gets its own figures as above, and the content and profile figures of all of them go to a folder `compare_<a>_<b>` in
the figure folder. `--colors` (optional) sets the runs' colours, in the order of the config files. `--from 1993-01-01
--to 1993-02-01` (optional) sets the period of the mean profiles; by default it is the runs' days.

## What runs when

`compare_with_validation.jl` runs these scripts, each only if its results are missing or out of date:

| Step | Script | Computes | Kept in | Shared by |
|---|---|---|---|---|
| 1 | `analysis/validation_diagnostics.jl <dataset>` | a dataset's contents and profiles on its own grid (WOA23 once; GLORYS for the run's days, with its sea ice and its transports through the sections), or its observed profiles (TSAR once, UDASH for the run's years) | `<validation_dir>/<dataset>/` | all runs |
| 2 | `analysis/ocean_diagnostics.jl config.toml` | the run's contents and profiles, from its daily averages | `diagnostics_dir` or `output_dir` | this run |
| 2 | `analysis/sea_ice_diagnostics.jl config.toml` | the run's sea ice, from its daily averages, and its concentration against the NOAA/NSIDC CDR's on the same columns | `diagnostics_dir` or `output_dir` | this run |
| 2 | `analysis/tide_gauges.jl config.toml` | the run's hourly free surface against Kartverket's tide gauges (only if the run wrote it: `[output] free_surface_hours`) | `diagnostics_dir` or `output_dir` | this run |
| 3 | `plotting/*.jl config.toml` | the figures, from the saved results (nothing is recomputed) | `figure_dir` | |

Each step is a script of its own, which can also be run alone, e.g. to compute GLORYS for a whole year ahead of a run
in a CPU job, to redo only the figures, or to debug one dataset:

```bash
julia +1.13 --project=. analysis/validation_diagnostics.jl WOA23
julia +1.13 --project=. analysis/validation_diagnostics.jl TSAR
julia +1.13 --project=. analysis/validation_diagnostics.jl UDASH --run config.toml    # or all years without --run
julia +1.13 --project=. analysis/validation_diagnostics.jl GLORYS --run config.toml   # or --from 1993-01-01 --to 1993-02-01
julia +1.13 --project=. analysis/ocean_diagnostics.jl config.toml
julia +1.13 --project=. analysis/sea_ice_diagnostics.jl config.toml
julia +1.13 --project=. analysis/validation_diagnostics.jl Kartverket --run config.toml   # the download only (login node)
julia +1.13 --project=. analysis/tide_gauges.jl config.toml
julia +1.13 --project=. plotting/tide_gauges.jl config.toml    # or --from 2005-10-01 --to 2005-11-01
julia +1.13 --project=. plotting/ocean_content.jl config.toml
julia +1.13 --project=. plotting/sea_ice.jl config.toml
julia +1.13 --project=. plotting/ts_profiles.jl config.toml
julia +1.13 --project=. plotting/gateway_transports.jl config.toml
julia +1.13 --project=. analysis/tsubouchi_comparison.jl config.toml
```

## Datasets

| Dataset | What | Period | Grid | Gives | Settings |
|---|---|---|---|---|---|
| GLORYS | Copernicus GLORYS12 reanalysis, daily means (or monthly: `means` in validation.toml) | 1993–present: the run's days | 1/12°, 50 levels | contents, profiles, transports; sea ice (daily, every `every_days` of [sea_ice]) | [validation.toml](../validation.toml) |
| WOA23 | NOAA World Ocean Atlas 2023, climatologies (Reagan et al., 2024) | 1985–94, 1995–2004, 2005–14, 2015–22 | 0.25°, 102 levels | contents, profiles | [validation.toml](../validation.toml) |
| TSAR | observed annual-mean profiles (Muilwijk et al., 2022; Polyakov et al., 2020) | 1970–2017 | regional means, 1–998 m | profiles (TSAR regions) | [validation.toml](../validation.toml) |
| UDASH | hydrographic profiles from ships, drifting stations, floats, moorings (Behrendt et al., 2018) | 1980–2015, monthly | regional means of profiles, to 2000 m | profiles, with counts | [validation.toml](../validation.toml) |
| NOAA_CDR | NOAA/NSIDC Climate Data Record of passive-microwave sea-ice concentration, v4 (Meier et al.) | 1987–present, daily: the run's days, every `every_days` | 25 km polar stereographic, mapped onto the run's columns | sea-ice area and extent | [validation.toml](../validation.toml) |
| Kartverket | Norwegian tide gauges: observed sea level and tidal prediction, every 10 minutes (© Kartverket, CC BY 4.0) | 1980s–present: the run's days | 12 stations on the open coast and Ny-Ålesund | sea level, hourly | [validation.toml](../validation.toml) |
| Tsubouchi2018 | mooring-based gateway transports (Tsubouchi et al., 2018) | Sep 2005 – Aug 2006, monthly | 4 gateways | transports | [references/](references) |

The gridded datasets (GLORYS, WOA23) go through the model's own code on their own grids, over the part inside the model
domain: their regions follow their own coasts and sea floor, so their contents differ from the model's by a small
offset as well. WOA23 at 0.25° has no monthly climatologies for 1985–94 and 1995–2004; those use the seasonal ones.

UDASH's monthly means average the profiles that happen to be in a region, so they show only where and when it was
observed: read them with their profile counts. They give no heat or freshwater content.

Every dataset is downloaded by the code from where it is published (GLORYS from Copernicus Marine with your login; WOA23
from NOAA NCEI; UDASH from PANGAEA, which keeps it on tape, so the first download of a year waits a few minutes), into
`<validation_dir>/<dataset>/raw`. A copy you already have can be linked there instead (e.g. the UDASH yearly
`ArcticOcean_phys_oce_<year>.txt`); TSAR comes from the NSF Arctic Data Center; Kartverket's tide gauges from its open
API (`vannstand.kartverket.no/tideapi.php`, no registration), a file per station and year.

The tide gauges need the run's free surface every hour, not daily: set `[output] free_surface_hours = 1` in the run's
config (`arctic_free_surface.jld2`, about 20–40 MB a day at 15 km). The model has no tides, so it is compared with the
residual, observation − Kartverket's tidal prediction (the astronomical tide only), from which the inverse barometer is
subtracted, as the run's ocean feels no air pressure (`[atmosphere] pressure = false`); the inverse barometer comes from
the pressure of the atmosphere forcing the run (JRA55). Each station is compared with the model's nearest wet cell; the
stations are on the open coast, where the 15 km grid has open water within about 30 km, not in the fjords it cannot
resolve (`validation.toml`).

## Regions

| Region set | Regions | Covers |
|---|---|---|
| PAN | 15 sub-basins, adapted from hycom-validation | the whole domain, without overlaps |
| TSAR | 4 boxes: Western and Eastern Eurasian Basin, Chukchi Sea, Beaufort Gyre | where the TSAR profiles are |

Defined by longitude, latitude and bottom depth only (`diagnostics/regions.jl`), so they work for any grid spacing and on each
dataset's grid. `julia +1.13 --project=. plotting/regions.jl config.toml` draws them on a run's grid.

## Figures

| File (in `figure_dir`) | Shows |
|---|---|
| `{heat,freshwater,salt}_content_<set>.png` | content by region over the run: the run(s), GLORYS, each WOA23 decade |
| `{temperature,salinity}_profiles_<set>.png` | mean profiles by region over a period (`--from`, `--to`; by default the runs' days): the run(s), GLORYS, WOA23's months of that period from the overlapping decade(s), TSAR for the period's years, UDASH for its months |
| `gateway_transports.png` | volume, heat and freshwater through each section: model and GLORYS |
| `sea_ice_{extent,area,volume,thickness,speed}_<set>.png` | sea ice by region over the run: the run(s), GLORYS, and for extent and area the NOAA/NSIDC CDR (with the run on the CDR's columns, dashed: the pole hole and coasts left out of both) |
| `sea_ice_<set>.md` (one run) | the same, as means over the run by region and by month |
| `tide_gauges.png`, `tide_gauges.md` (in `diagnostics_dir`) | sea level at each tide gauge, observed (without tide and inverse barometer) and the run's, hourly, with correlation and rms difference |
| `tsubouchi_comparison.png`, `tsubouchi_comparison.md` (in `output_dir`) | monthly gateway transports against Tsubouchi et al. (2018), for runs in Sep 2005 – Aug 2006 |

## Settings and files

- [`validation.toml`](../validation.toml): the settings, the same for every run so that all are computed alike: region
  sets, reference temperature and salinity, depth bounds, and the datasets with their options. The sections are in
  [`sections.toml`](../sections.toml), and the transports' reference values stay in each run's `[transports]`, as the
  model uses them online too.
- [`references/`](references): small reference tables that exist nowhere else in usable form (e.g. values read from a
  paper's figures), kept in the repo with their source and uncertainty in the header. Anything large or downloadable
  goes in `validation_dir` instead.
- `<validation_dir>/<dataset>/raw/`: downloads and copies of the dataset.
- `<validation_dir>/<dataset>/<family>/<set>/`: its diagnostics of one family (`ocean_content`, `ts_profiles`,
  `sea_ice`; see `diagnostics/`), `regions.jld2` and one file per period (a day for GLORYS, a month for GLORYSMonthly,
  a decade for WOA23; GLORYS's sea ice always a day, in `GLORYS/sea_ice`), shared by all runs.
  The contents are computed again when their settings change.
- `<validation_dir>/GLORYS/transports/<key>/`: GLORYS's transports, a file per day, for one set of sections and reference
  values (described in its `sections.toml`).
- `<validation_dir>/NOAA_CDR/raw/`: the observed daily concentration files. The CDR has no sea floor to define the
  regions with, and its pole hole and coasts must be left out of the model too, so it is compared with each run on the
  run's columns (`sea_ice_cdr_<set>.jld2` with the run's diagnostics) rather than on a grid of its own.

## Adding a dataset or a diagnostic

A new dataset or family of diagnostics has to be added to the scripts that run it; otherwise it is silently not
computed or not drawn.

For a new dataset:

1. A reader in `validation/<dataset>.jl`. For a gridded dataset, a function that builds an Oceananigans grid of its
   cells and sets T and S for each period, then passes them to each family of `diagnostics/` (see `woa23.jl`). For
   profiles that are already regional means, one that stores them as `ts_profiles` (see `tsar.jl`).
2. A `[datasets.<dataset>]` section in `validation.toml`, with its options.
3. A line for it in `analysis/validation_diagnostics.jl` (and in `analysis/compare_with_validation.jl`), and a row in
   the table above.
4. Its lines in `plotting/ocean_content.jl` and/or `plotting/ts_profiles.jl`, read like GLORYS's or WOA23's (contents
   and profiles) or TSAR's (profiles only).

For a new family of diagnostics: its computing file in `diagnostics/`, used for the run and for the datasets alike;
its `analysis/` script for a run and its `plotting/` script; the readers of the datasets that give it; and the steps
for it in `analysis/compare_with_validation.jl`. Sea ice is the first such family: `diagnostics/sea_ice.jl`,
`analysis/sea_ice_diagnostics.jl`, `plotting/sea_ice.jl`, `validation/noaa_cdr.jl`, and `glorys_sea_ice_diagnostics!`
in `validation/glorys.jl`. (A single list of the families, read by `compare_with_validation.jl` and
`validation_diagnostics.jl`, is still to do.)

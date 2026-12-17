# PanArcticShenanigans

[![CI](https://github.com/NoraLoose/PanArcticShenanigans/actions/workflows/CI.yml/badge.svg)](https://github.com/NoraLoose/PanArcticShenanigans/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/NoraLoose/PanArcticShenanigans/graph/badge.svg)](https://codecov.io/gh/NoraLoose/PanArcticShenanigans)

Panarctic configuration, adapted from the Barents Sea regional example [here](https://github.com/NumericalEarth/BjerknesWorkshop/blob/main/tutorials/day2/notebooks/02_barents_sea_regional.ipynb).

https://github.com/user-attachments/assets/6f6c94c5-4a65-4a45-ad01-e083ba5aa039


## Requirements

- **Julia 1.13.** `Manifest.toml` is written by Julia 1.13 and does not work with 1.12 (`Zstd_jll` is part of Julia from 1.13 on, so 1.12 reports it as not installed). With [juliaup](https://github.com/JuliaLang/juliaup): `juliaup add 1.13`, then run with `julia +1.13`.
- **Data credentials** for the downloads, as environment variables (kept out of the config file so passwords are never committed):
  - GLORYS12 (ocean initial and boundary data): a [Copernicus Marine](https://marine.copernicus.eu) account, set as `COPERNICUSMARINE_SERVICE_USERNAME` and `COPERNICUSMARINE_SERVICE_PASSWORD`.
  - ECCO4 (initial sea ice): NASA Earthdata WebDAV credentials, set as `ECCO_USERNAME` and `ECCO_WEBDAV_PASSWORD`. See NumericalEarth's [ECCO README](https://github.com/NumericalEarth/NumericalEarth.jl/blob/main/src/DataWrangling/ECCO/README.md) for where to find them (they are not your Earthdata login password).
  - JRA55 (atmosphere, rivers) and GEBCO (bathymetry, ~7.5 GB) need no account. Regridding GEBCO onto a new grid needs ~55 GB of memory (e.g. `--mem=80G`); the result is cached.

## Running

```bash
julia +1.13 --project=. -e 'using Pkg; Pkg.instantiate()'   # once
julia +1.13 --project=. panarctic.jl
```

Settings (grid, dates, time step, output) are in [`config.toml`](config.toml). To use your own, copy it and pass it as an argument:

```bash
cp config.toml config_myname.toml   # edit as needed
julia +1.13 --project=. panarctic.jl config_myname.toml
```

The data, output and figure folders are in [`paths.toml`](paths.toml), the same for every config file. To use your own, copy it to `paths_local.toml` (not in the repo) and edit that; it is then used instead of `paths.toml`:

```bash
cp paths.toml paths_local.toml   # edit as needed
```

The first run downloads tens of GB (GLORYS, JRA55), so set `data_dir` to a disk with space. For a quick check, set `end_date = 1993-01-01T03:00` (3 hours).

The first run is slow: it downloads the data and fills gaps in GLORYS (cached afterwards). Later runs start in a few minutes.

The ocean and sea ice are nested in GLORYS with NumericalEarth's `nested_ocean_simulation` and `nested_sea_ice_simulation` ([NumericalEarth.jl#676](https://github.com/NumericalEarth/NumericalEarth.jl/pull/676), not yet released; `Project.toml` pins its branch). They read GLORYS along the open Atlantic and Pacific edges, set the open boundary conditions, and start the run from GLORYS on `start_date`.

Vertical mixing is CATKE by default. `[ocean] vertical_mixing_closure = "NEMO"` uses NEMO's TKE scheme instead, as GLORYS12 runs it (`nemo_parameters = "glorys12"`): [`nemo_tke_vertical_diffusivity.jl`](nemo_tke_vertical_diffusivity.jl), loaded into Oceananigans at run time until [Oceananigans.jl#6619](https://github.com/CliMA/Oceananigans.jl/pull/6619), which proposes the same closure under the same names (`GradientLimitedMixingLength`, `CriticalRichardsonStabilityFunction`, `FixedSurfaceTKEEquation`), is released, with its parameter sets in [`nemo_tke_presets.jl`](nemo_tke_presets.jl). `config_smoke_test_nemo.toml` is the smoke test with it.

The turbulent air–sea and air–ice fluxes are NumericalEarth's (Monin–Obukhov similarity) by default; `[ocean] air_sea_fluxes = "core"` and `[sea_ice] air_ice_fluxes = "core"` use the CORE bulk formulae of Large & Yeager instead, as GLORYS12 and OMIP-2 do (see `panarctic.jl`).

The sea ice's salinity, ice–ocean drag, compressive strength, EVP settings, conductivities and albedo can be set in `[sea_ice]`; the defaults are NumericalEarth's and ClimaSeaIce's, and `panarctic.jl` lists GLORYS12's LIM2 values next to them. Two options from LIM2 that need code of their own are in [`sea_ice_lim2.jl`](sea_ice_lim2.jl): `lead_closing_thickness` and `ice_ocean_heat_flux = "lim2"`.

Three more settings serve sensitivity tests, and their defaults leave the model unchanged: `[ocean] bottom_drag_coefficient` (NumericalEarth's 0.003 by default; NEMO's is 1e-3), `[ocean] momentum_minimum_buffer_upwind_order` (what momentum advection falls back to next to walls: 1, first-order upwind, by default, or 3, centred second order as in NEMO) and `[sea_ice] air_ice_momentum_transfer_coefficient` (with `air_ice_fluxes = "core"`, the air–ice drag alone, without the heat and vapour coefficients). `config_hindcast_2004_2006_7p5km_nz50_albedo_ib_cd1e-3.toml` is the reference hindcast: two years at 7.5 km with these GLORYS12-like settings and a bottom drag of 1e-3.

Each run has an experiment name (`experiment` in the config). Its output goes to `output_dir/<experiment>/` (default `output/test/`, relative to where you run), together with copies of the config file that ran it and of its folders (`config.toml`, `paths.toml`, replaced by each run of the experiment): time averages (daily by default) of the 3D ocean (T, S, u, v), the free surface and the sea ice (`arctic_ocean.jld2`, `arctic_sea_ice.jld2`), and checkpoints of the full model state (`arctic_checkpoint*.jld2`). The averaging and checkpoint intervals are set in `[output]` in the config.

To continue a run from its latest checkpoint, set `restart = true` and run again with the same experiment name. The run still ends at `end_date`.

## Transports

Volume, heat, salt and freshwater transports through Fram Strait, the Barents Sea Opening, Bering Strait and Davis Strait (positive into the Arctic), through the Greenland-Scotland Ridge west of Iceland (`denmark_strait`), east of it (`iceland_scotland`) and from Scotland to Norway (`north_sea`) (positive north into the Nordic Seas), in Sv, TW, kg/s and Sv, and through the two open boundaries (`atlantic_boundary`, `pacific_boundary`; positive into the domain). The sections are defined in `sections.toml` as longitude/latitude waypoints, the same for every run; `sections = [...]` in `[transports]` picks some of them. They also bound the PAN regions (Fram Strait and the Greenland-Scotland Ridge). They don't depend on the grid: the faces they cross are found on whatever grid the run uses. Both ends of a section should be on land; a warning says when one isn't. Heat and freshwater are relative to `reference_temperature` and `reference_salinity`.

- **Online** (`online = true`, the default): computed every time step and averaged like the rest of the output, written to `arctic_transports.jld2` in `output_dir/<experiment>/`. These include the covariance of velocity and T, S within each average.
- **Offline**, from the time-averaged output of a run, on the CPU:

  ```bash
  julia +1.13 --project=. analysis/transports.jl [config.toml]   # arctic_transports_offline.jld2
  ```

  Uses the grid saved with the output. Being computed from averaged u, v, T, S, these miss the covariance within each average.

To check the sections on the grid (e.g. after changing the grid or a section), plot their faces on the bathymetry with `plotting/transport_sections.jl`.

## Validation

Comparisons with GLORYS, the World Ocean Atlas 2023, observed profiles (TSAR) and gateway transports (Tsubouchi et al., 2018): heat, salt and freshwater content and temperature and salinity profiles by region, and transports. One command computes what is missing and makes the figures:

```bash
julia +1.13 --project=. analysis/compare_with_validation.jl [config.toml]
```

See [validation/README.md](validation/README.md) for the datasets, regions and figures. The datasets go to `validation_dir` (in `paths.toml`); the shared settings are in [`validation.toml`](validation.toml).

The mean circulation in four layers (0–50, 50–200, 200–500 m and below), model against GLORYS over a period, shows the pathways rather than only the gateway transports: maps per layer and a report per region (speeds, and how well the directions agree). It needs GLORYS's daily u, v (`analysis/download_glorys.jl --variables u_velocity,v_velocity`):

```bash
julia +1.13 --project=. analysis/circulation_maps.jl [config.toml] [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--zoom pacific]
```

Four analyses look at the gateways more closely, each model against GLORYS (`--from`, `--to` for the period; `--output-dir` to read a run's own folder):

```bash
julia +1.13 --project=. analysis/bering_head.jl     [config.toml]   # the sea-level difference across Bering Strait, which drives its inflow
julia +1.13 --project=. analysis/bering_geometry.jl [config.toml]   # the sea floor in and around the strait: width, area, depth
julia +1.13 --project=. analysis/fram_section.jl    [config.toml]   # T, S and velocity across Fram Strait, and where the freshwater transport differs
julia +1.13 --project=. analysis/arctic_budget.jl   [config.toml]   # the Arctic's volume budget through its gateways and the Archipelago's channels
```

Four more follow the Archipelago and the Atlantic Water:

```bash
julia +1.13 --project=. analysis/archipelago.jl         [config.toml]   # the Archipelago's channels and the sea-level head across them
julia +1.13 --project=. analysis/channel_ice.jl         [config.toml]   # sea ice and ice–ocean stress in Nares, Lancaster and Davis (needs a grid that resolves the channels)
julia +1.13 --project=. analysis/atlantic_inflow.jl     [config.toml]   # inflow and outflow temperature and salinity along the Atlantic Water path
julia +1.13 --project=. analysis/bathymetry_gridding.jl [config.toml]   # the sea floor around Bering Strait on several model grids, from GEBCO and GLORYS (--grids, --sources)
```

## Figures and movies

Plotting is separate from the model run. There is one script per figure or movie; each takes the same config file as `panarctic.jl` and writes to `figure_dir/<experiment>/` (default `figures/test/`), separate from the model output:

```bash
julia +1.13 --project=. plotting/bathymetry.jl          [config.toml]   # bathymetry.png
julia +1.13 --project=. plotting/grid_spacing.jl        [config.toml]   # grid_spacing.png
julia +1.13 --project=. plotting/glorys_free_surface.jl [config.toml]   # arctic_free_surface.mp4 (GLORYS boundary data)
julia +1.13 --project=. plotting/surface_movie.jl       [config.toml]   # arctic_sea.mp4 (SST, SSS, surface speed, ice volume) from the time-averaged output
julia +1.13 --project=. plotting/transport_sections.jl  [config.toml]   # transport_sections.png, transport_section_faces.png (the transport sections on the bathymetry)
```

`surface_movie.jl` only reads the output files and doesn't need a GPU. The others build the grid (and `glorys_free_surface.jl` reads the GLORYS data), so run them where `panarctic.jl` runs.

## Tests

The tests run the model on the CPU, the analysis, the validation and the figures on small synthetic data (no GPU, no
downloads, no accounts), on every pull request ([CI](.github/workflows/CI.yml), eight jobs in two stages, with coverage on
[Codecov](https://codecov.io/gh/NoraLoose/PanArcticShenanigans)):

```bash
julia +1.13 --project=. test/runtests.jl                          # all groups, about an hour
PANARCTIC_TESTS=unit julia +1.13 --project=. test/runtests.jl     # one group: see test/runtests.jl
```

Output goes to `test/work/` (`PANARCTIC_TEST_DIR` to change it). The synthetic data are in
[`test/synthetic_data.jl`](test/synthetic_data.jl), the test configs in [`test/configs/`](test/configs). Once a week (and
by hand), [Real data](.github/workflows/real-data.yml) runs the model and its comparison with GLORYS on the real GLORYS
([`test/real_data.jl`](test/real_data.jl); needs the Copernicus Marine secrets).

What the tests cover and where to add one: [`test/README.md`](test/README.md).

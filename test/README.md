# Tests: for developers

The tests run the model, the analysis, the validation and the figures on the CPU, on small synthetic data: no GPU, no
downloads, no accounts. On GitHub ([`CI.yml`](../.github/workflows/CI.yml), [`test-groups.yml`](../.github/workflows/test-groups.yml))
each group is a job of its own, with line coverage for Codecov, in two stages: `unit`, `model` and `variant` in
parallel; then the groups that analyse the model runs, in parallel, on the output of `model` and `variant` (an
artifact), so that they do not compile and run the model again. Locally, each run is made once, by the first group
that needs it.

```
julia +1.13 --project=. test/runtests.jl                              # all groups, one after the other
PANARCTIC_TESTS=unit,model julia +1.13 --project=. test/runtests.jl   # some groups
```

## What is where

| File | What |
|---|---|
| [`runtests.jl`](runtests.jl) | the groups (below); each script runs as its own Julia process, as a user would run it |
| [`unit.jl`](unit.jl) | functions on small hand-made inputs, with known answers (one process, seconds) |
| [`configs/`](configs) | the model configs: `ci` (main run), `ci_variant` (the other option values), their restarts |
| [`synthetic_data.jl`](synthetic_data.jl) | fakes of the datasets (GLORYS, JRA55, WOA23, TSAR, UDASH, NOAA CDR, Kartverket's tide gauges), written where the real ones would go |
| [`common.jl`](common.jl) | test folders, `julia(script, args...)`, readers of the model output |
| [`real_data.jl`](real_data.jl) | the model and validation on the real GLORYS: weekly, not for coverage |

| Group | Runs |
|---|---|
| `unit` | `unit.jl`, and the validation datasets' diagnostics that need no run |
| `model` | the main run (`ci`: 2 days, 12-hour averages), offline transports |
| `variant` | `ci_variant` (the same 2 days, daily averages, the other options), offline transports |
| `validation` | `compare_with_validation.jl` for `ci`; `--output-dir`; GLORYS's domain-wide files (`download_glorys.jl`); the gateway analyses (`bering_head.jl`, `bering_geometry.jl`, `fram_section.jl`, `arctic_budget.jl`); `circulation_maps.jl`; `archipelago.jl`, `atlantic_inflow.jl`, `bathymetry_gridding.jl` |
| `validation_runs` | `compare_with_validation.jl` for `ci` and `ci_variant` together |
| `figures` | the plotting scripts, on `ci` |
| `restart` | `ci`'s restart (`ci_restart`); last, as it appends to `ci`'s output |
| `restart_variant` | `ci_variant`'s restart (`ci_variant_restart`, a 3rd day); last, as it appends to `ci_variant`'s output |

## Where to add a test

What has worked well so far:

| When you add… | Test it like this |
|---|---|
| a model option (a new setting in the config) | Give each of its values to `configs/ci.toml` or `configs/ci_variant.toml` (or a restart config), and check its effect in the `model` or `variant` group. The analysis groups then run on it too. A new config, and group, is only needed for a value that can't share a run with the others. |
| a new diagnostic (a quantity computed from the model output or a dataset, like the Atlantic Water layer) | Put the computation in a function in [`diagnostics/`](../diagnostics), and keep the script to reading, calling it and writing. Test the function in `unit.jl` on a small hand-made example whose answer you know (a uniform field, an empty region, NaN). The script already runs in a test group; there it's enough to check that the new output exists and is finite. |
| a new script (analysis or plotting) | Run it in the group that already has what it needs (e.g. `figures` for a plot of the run), with `@test julia("path/to/script.jl", config("ci"))` and a check of what it writes. A test that bad arguments fail (`@test !julia(...)`) covers the error messages. |
| a new validation dataset (or input dataset of the model) | Add a small fake of its files to `synthetic_data.jl`: smooth, in the real files' format, written where the real download would go, so the code that reads it runs unchanged. Its diagnostics then run in the `validation` group. |
| code CI can't run (downloads, which the fakes replace) | Mark it `# COV_EXCL_LINE`, or between `# COV_EXCL_START` and `# COV_EXCL_STOP`, with a short reason, so it doesn't count against coverage. |

Codecov shows on each pull request how much of the code, and of its changed lines, the tests run
([`codecov.yml`](../codecov.yml)); the numbers are for information and do not fail the pull request.

## Keeping it quick

It would be good to keep the runtime from growing much. Nearly all of a job's time is compiling, about 15 minutes for
the model; simulated time costs little. So:

- A check added to a run that is already there is cheap; a new run, or a new Julia process, is what costs. A new
  process is worth it when it tests something of its own (a script as users run it). A new analysis of the model output
  fits in an analysis group, which doesn't compile the model.
- Tiny inputs keep it quick: the 100 km, 10-level grid, a day or two, 1/2° GLORYS.
- Jobs are aimed at under 30 minutes (the limit is 60). When a group gets close, it can be split into a new group: a
  job more in the same stage adds no wall-clock time. A new group goes in `all_groups` (`runtests.jl`), a stage of
  `CI.yml`, and `after_n_builds` in [`codecov.yml`](../codecov.yml).
- Each job runs the model at most once (one `panarctic.jl` process, 20–25 minutes on GitHub). A job that ran it twice
  took up to 50 minutes, so a second run, such as a restart, works best as a job of its own in the second stage,
  starting from the first stage's output (`restart`, `restart_variant`).
- Running scripts in one process doesn't save compiling `panarctic.jl`: it defines its functions and types anew in
  each module, so the model compiles again. `compare_with_validation.jl`'s steps do share it
  (`PANARCTIC_IN_PROCESS=true`).

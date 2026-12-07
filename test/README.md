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
| [`synthetic_data.jl`](synthetic_data.jl) | fakes of the datasets (GLORYS, JRA55, WOA23, TSAR, UDASH, NOAA CDR), written where the real ones would go |
| [`common.jl`](common.jl) | test folders, `julia(script, args...)`, readers of the model output |
| [`real_data.jl`](real_data.jl) | the model and validation on the real GLORYS: weekly, not for coverage |

| Group | Runs |
|---|---|
| `unit` | `unit.jl`, and the validation datasets' diagnostics that need no run |
| `model` | the main run (`ci`: 2 days, 12-hour averages), offline transports |
| `variant` | `ci_variant` (the same 2 days, daily averages, the other options), offline transports, its restart (a 3rd day) |
| `validation` | `compare_with_validation.jl` for `ci` |
| `validation_runs` | `compare_with_validation.jl` for `ci` and `ci_variant` together |
| `figures` | the plotting scripts, on `ci` |
| `restart` | `ci`'s restart (`ci_restart`); last, as it appends to `ci`'s output |

## Where to add a test

- **A diagnostic.** Put the computation in a function in [`diagnostics/`](../diagnostics), and keep the script to reading,
  calling it and writing. Test the function in `unit.jl` with a known answer (a uniform field, an empty region, NaN).
  The script's existing run in `runtests.jl` covers the call; there, check only that the new output exists and is
  finite.
- **A model option.** Give each of its values to one of the existing configs (`ci`, `ci_variant`, or a restart's), and
  check its effect in that group. Add a config, and a group, only for a value that cannot share a run with the others.
  The analysis groups then also run on it.
- **A dataset.** Write a fake in `synthetic_data.jl`: small, smooth, in the real files' format, where the real download
  would write it, so that the code under test is unchanged. Test its reader in the `unit` group.
- **A script.** Run it in the group that already has what it needs (a run's output: `figures`), with
  `@test julia("path/to/script.jl", config("ci"))` and checks of what it writes. Also test that bad arguments fail
  (`@test !julia(...)`).
- **A code path CI cannot reach** (downloads, which the fakes replace): mark it `# COV_EXCL_LINE`, or between
  `# COV_EXCL_START` and `# COV_EXCL_STOP`, and say why. Codecov fails a pull request whose changed lines are less than
  90 % run ([`codecov.yml`](../codecov.yml)).

## Keeping it quick

Nearly all of a job's time is compiling, about 15 minutes for the model. Simulated time costs little. So:

- Add a check to a run that is already there rather than a new run, and a new Julia process only when it tests
  something (a script as users run it). A new analysis of the model output goes in an analysis group, which costs no
  model compiling.
- Keep the inputs tiny: the 100 km, 10-level grid, a day or two, 1/2° GLORYS.
- Each job should stay under 30 minutes (the limit is 40). When a group gets close, split it into a new group: a job
  more in the same stage costs no wall-clock time. A new group goes in `all_groups` (`runtests.jl`), a stage of
  `CI.yml`, and `after_n_builds` in [`codecov.yml`](../codecov.yml).
- Running scripts in one process does not save compiling `panarctic.jl`: it defines its functions and types anew in
  each module, so the model compiles again. `compare_with_validation.jl`'s steps do share it
  (`PANARCTIC_IN_PROCESS=true`).

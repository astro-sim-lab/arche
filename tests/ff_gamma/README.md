# ff_gamma tests

Tests of the gamma-dependent collapse factor (`PRIM_FF_GAMMA`, `METAL_FF_GAMMA`,
and the choice of γ by `PRIM_FF_GAMMA_SOURCE`, `METAL_FF_GAMMA_SOURCE`; see
[`docs/parameters.md`](../../docs/parameters.md#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma)).
The code under test is `src/apps/common/collapse_dynamics.h` and its use in the
two collapse applications.

| Test | Kind | What it checks |
|---|---|---|
| `ff_gamma_estimator` | C++, data-free | The causal Theil–Sen estimate of γ_eff = dlnP/dlnρ: exact for polytropes, spikes rejected (with a backward difference as the negative control), window fill and the 5-state rule, the time-step limit; f(γ) with f ≤ 0.95 and f = 0.95 for γ ≥ 4/3; the free-fall phase until γ_eff first falls below 1; the INFO and WARNING lines |
| `ff_gamma_source` | C++, data-free | The adiabatic source (the default) gives the t_eff of earlier versions, checked against the formula written out in the test; parsing of the source name; the refusals (unknown name, `effective` without the flag) |
| `ff_gamma_app_check` | Python (h5py, numpy) | `prim_collapse` to nH = 10³ cm⁻³ with every step written: with the effective source, the γ_eff, f and t_eff rows against values computed in the script, the `ff_gamma_*` attributes and the log lines; with the adiabatic source, only `ff_collapse_mode` and `ff_gamma_source` added to the output without the flag; without the flag, no extra dataset, attribute or log line.  The refusals before the first step for `prim_collapse` and `metal_collapse`.  The time-step limit: `metal_collapse` (Z = 10⁻⁴ Z☉, `METAL_DT_FACTOR=0.05`) keeps dt ≤ 0.011513 t_eff of the same step on every step, including steps where f falls |

The C++ tests are CMake targets excluded from the default build.  Each test
exits with status 0 on success and 1 on a failure.

## Running

```bash
tools/ci/run_ff_gamma.sh                                  # g++ -march=x86-64-v3
tools/ci/run_ff_gamma.sh --build-dir build --no-build     # targets already built in build/
mypy --strict tests/ff_gamma/ff_gamma_app_check.py        # types of the Python test
```

`run_ff_gamma.sh` builds `ff_gamma_estimator`, `ff_gamma_source`,
`prim_collapse` and `metal_collapse`, runs the three tests from the repository
root, writes one log per test to `results/tests/ff_gamma_<compiler>_<march>/`
and exits with status 1 if any test fails.  The pull-request workflow
(`.github/workflows/collapse-tests.yml`) runs it on g++ `x86-64-v3`, and runs
mypy `--strict` and ruff on `ff_gamma_app_check.py` in its lint job.

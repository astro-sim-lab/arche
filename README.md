# ARCHE

ARCHE - Astrophysical Routines for CHemical Evolution

## Overview

One-zone gravitational collapse and standalone chemistry integration for
**primordial (zero-metal)** and **metal-grain** gas, implemented in C++17.

This repository provides collapse applications (`prim_collapse`, `metal_collapse`),
standalone chemistry demos (`prim_chem`, `metal_chem`), a magnetic-diffusivity
post-processor (`magnetic_reynolds`), and a unified wrapper
(`run_collapse.sh`) for build → simulate → plot → resample workflows. Both
sides also ship compact **minimal** networks for lighter-weight runs:
`Nakauchi2019_Minimal` (15 species), selectable with `--minimal`, and
`Nakauchi2021_Minimal` (44 species), selectable with `--metal-minimal`. The
chemistry network is additionally packaged as an embeddable C/C++ library
(`libarche`) for coupling to an external hydro code — see
[`integration/`](integration/README.md).

Release version: see [`VERSION`](VERSION).

For setup and full usage details, see:
- `docs/getting_started.md`
- `docs/parameters.md`
- `docs/api_reference.md`
- `docs/output_schema.md`
- `docs/physics/README.md` (physical model and its sources; Ohmic and ambipolar diffusivities in `docs/physics/09_magnetic_diffusivity.md`)
- `docs/numerics/README.md` (numerical methods and their sources: time integration, Newton iteration, linear systems, conservation)
- `integration/README.md` (using ARCHE as a library)
- `docs/release_notes.md` (changes between releases, updating from 2.0.1 and 1.x)
- `tests/collapse/README.md` (collapse tests run on pull requests that change the code, data, build or tests, and locally with `tools/ci/run_local.sh`)
- `tests/ff_gamma/README.md` (tests of the gamma-dependent collapse factor, run with the collapse tests, and locally with `tools/ci/run_ff_gamma.sh`)
- `tests/api/README.md` (tests of the public C++ and C API of libarche, run with the collapse tests, and locally with `tools/ci/run_api.sh`)

Official companion tool:
- [ResiTable](https://github.com/astro-sim-lab/resitable)

---

## Physics Coverage

### Density (default)

| Mode    | n<sub>H,init</sub> [cm⁻³] | n<sub>H,stop</sub> [cm⁻³] |
|---------|:--------------------------:|:--------------------------:|
| prim    | 0.1                        | 10²¹                       |
| metal   | 0.1                        | 10²¹                       |

n<sub>H,stop</sub> is the default density ceiling (`PRIM_XNH_STOP` / `METAL_XNH_STOP`); there is no temperature ceiling.  Set `*_XNH_STOP=1e23` to run to 10²³ cm⁻³; see the range of validity in [docs/physics/01_collapse_dynamics.md](docs/physics/01_collapse_dynamics.md#124-end-of-a-run).

### Input parameters

| Parameter      | Symbol                  | prim | metal | default / range                   |
|----------------|-------------------------|:----:|:-----:|-----------------------------------|
| Metallicity    | Z                       | —    | ✓     | 0 Z☉                             |
| CR ion. rate   | ζ<sub>CR</sub>          | ✓    | ✓     | 0 s⁻¹                            |
| Lyman–Werner   | J<sub>LW</sub>          | ✓    | ✓     | 0 J₂₁                            |
| X-ray †        | ζ<sub>X</sub>, E<sub>X</sub> | ✓ | ✓  | ζ<sub>X</sub> ≳ 10⁻²² s⁻¹; E<sub>X</sub> = 300 eV (default) |
| Redshift       | z                       | ✓    | ✓     | ≧0 (sets T<sub>CMB</sub>)   |
| ff-retardation | f<sub>ret</sub>         | ✓    | ✓     | 1                            |

† Controlled by `ARCHE_XRAY` CMake option (default: **OFF**; experimental). Enable with `-DARCHE_XRAY=ON`.

---

## Quick Start

All commands are run from the project root. Generated summary figures are stored in `docs/img/quickstart/`.

1. Primordial (H2-cooling) with `T_CMB` (at $z=20$)

```bash
bash run_collapse.sh \
  --no-metal \
  --prim-zeta0 0 \
  --prim-redshift 20 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_1 \
  --out-dir results/quickstart/case_1
```

![Case 1: Primordial H2-cooling with T_CMB](docs/img/quickstart/case1_primordial_h2_tcmb.png)

1-A. Primordial minimal network variant of Case 1 (H2-cooling with `T_CMB` at $z=20$)

```bash
bash run_collapse.sh \
  --no-metal \
  --minimal \
  --prim-zeta0 0 \
  --prim-redshift 20 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_1A \
  --out-dir results/quickstart/case_1A
```

2. Primordial (HD-cooling) with slow collapse

```bash
bash run_collapse.sh \
  --no-metal \
  --prim-zeta0 1e-17 \
  --prim-ff-ret 3.0 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_2 \
  --out-dir results/quickstart/case_2
```

![Case 2: Primordial HD-cooling with slow collapse](docs/img/quickstart/case2_primordial_hd_slow.png)

3. Primordial (H-cooling) with `CR`, `J_LW`, and `T_CMB` (at $z=20$)

```bash
bash run_collapse.sh \
  --no-metal \
  --prim-zeta0 1e-17 \
  --prim-jlw21 1e5 \
  --prim-redshift 20 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_3 \
  --out-dir results/quickstart/case_3
```

![Case 3: Primordial H-cooling with J_LW and T_CMB](docs/img/quickstart/case3_primordial_h_jlw_tcmb.png)

4. Low-metallicity with `CR`

```bash
bash run_collapse.sh \
  --no-prim \
  --metal-zeta0 1e-17 \
  --metal-z-metal 1e-3 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_4 \
  --out-dir results/quickstart/case_4
```

![Case 4: Low-metallicity with CR](docs/img/quickstart/case4_low_metallicity_cr.png)

4-A. Metal minimal network variant of Case 4 (low-metallicity with `CR`)

```bash
bash run_collapse.sh \
  --no-prim \
  --metal-minimal \
  --metal-zeta0 1e-17 \
  --metal-z-metal 1e-3 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_4A \
  --out-dir results/quickstart/case_4A
```

5. Solar metallicity

```bash
bash run_collapse.sh \
  --no-prim \
  --metal-zeta0 1e-17 \
  --metal-z-metal 1.0 \
  --fig-combo \
  --no-resample \
  --save-dir results/quickstart/case_5 \
  --out-dir results/quickstart/case_5
```

![Case 5: Solar metallicity](docs/img/quickstart/case5_solar_metallicity.png)

---

## Citation

If you use ARCHE for a scientific publication, we ask that you cite the code in the following way in the main text of your paper:

> In this study, we use publicly-available {\tt ARCHE}\footnote{https://github.com/astro-sim-lab/arche} code for solving chemical reactions, which is based on the method described in Nakauchi et al. (2019; 2021).

> Nakauchi et al. (2019) MNRAS, 488, 1846 [[ADS](https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.1846N/abstract)] ... primordial

> Nakauchi et al. (2021) MNRAS, 502, 3394 [[ADS](https://ui.adsabs.harvard.edu/abs/2021MNRAS.502.3394N/abstract)] ... metal_grain

---

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.

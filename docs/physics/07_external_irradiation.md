[← 6. Cooling and heating](06_cooling_heating.md) · [Contents](README.md) · [8. Saha equilibrium →](08_saha_equilibrium.md)

# 7. External irradiation

ARCHE takes three kinds of external irradiation: a Lyman–Werner (LW) field
of mean intensity $`J_{21}`$ [10⁻²¹ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹], cosmic rays and
radioactive elements of total ionization rate $`\zeta_\mathrm{CR}`$ [s⁻¹],
and, in builds with `ARCHE_XRAY`, monochromatic X-rays of primary ionization
rate $`\zeta_\mathrm{X}`$ [s⁻¹]. The LW field photodissociates H₂ and HD, with
self-shielding, and photodetaches H⁻. $`\zeta_\mathrm{CR}`$ scales the
cosmic-ray reactions and the cosmic-ray heating. The X-rays ionize H, He and
He⁺ and heat the gas. The cosmic-ray treatment follows Nakauchi, Omukai &
Susa (2019, hereafter N19; 2021, hereafter N21). The LW and X-ray treatments
follow Wolcott-Green & Haiman (2019, hereafter WG19), Glover & Jappsen (2007),
Verner et al. (1996) and Inayoshi & Omukai (2011, hereafter IO11).

The embeddable library takes $`\zeta_\mathrm{CR}`$, $`J_{21}`$, $`\zeta_\mathrm{X}`$,
the photon energy $`E_\mathrm{X}`$ and the column densities from the host
(`ChemShielding`). The attenuation of §7.1.2 and §7.1.4 is that of the
collapse applications. Source code: `solve/integrator.h` (`lw_rates`,
`add_lw_sinks`), `solve/chemistry.h` (`apply_photo_split`),
`cooling/xray_secondary.h`, and the time loops of
`apps/collapse_primordial/main.cc` and `apps/collapse_metal_grain/main.cc`.

Notation local to this chapter: $`f_\mathrm{sh}`$ is a self-shielding
factor; $`b_5`$ is the Doppler parameter in units of 1 km s⁻¹;
$`L_{\mathrm{sh},X}`$ [cm] is the shielding length of species $`X`$ (Chapter 6,
§6.1.2); $`\zeta_\mathrm{CR,0}`$ [s⁻¹] is the unattenuated cosmic-ray
ionization rate (`*_ZETA0`), distinct from the normalization $`\zeta_0`$ of
Chapter 3 (§3.2.4); $`\sigma_X(E)`$ [cm²] is the photoionization cross section
of $`X`$ at photon energy $`E`$ [eV]; $`\Phi`$ is a number of secondary
ionizations per primary ionization; $`y_\mathrm{e}`$ is the electron abundance
per H nucleus and $`x_\mathrm{e}`$ the electron fraction of §7.1.3; ρ is
the gas density (Chapter 1, §1.1.1).

---

## 7.1 Governing equations

### 7.1.1 Lyman–Werner photodissociation and photodetachment

The rate coefficients of

```math
\mathrm{H_2} + h\nu \rightarrow 2\mathrm{H}, \qquad
\mathrm{HD} + h\nu \rightarrow \mathrm{H} + \mathrm{D}, \qquad
\mathrm{H^-} + h\nu \rightarrow \mathrm{H} + \mathrm{e^-}
```

are

```math
k_\mathrm{H_2} = 1.38\times10^{-12} J_{21}\, f_\mathrm{sh,H_2},
\qquad
k_\mathrm{HD} = 1.5\times10^{-12} J_{21}\, f_\mathrm{sh,HD},
\qquad
k_\mathrm{H^-} = 1.1\times10^{-10} J_{21}\, F_\mathrm{H^-}
\quad [\mathrm{s^{-1}}].
```

$`J_{21}`$ is the intensity at 12.4 eV, the mean energy of the LW band:
$`J_\nu(12.4\ \mathrm{eV}) = 10^{-21}J_{21}`$ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹. The H₂ and
HD coefficients are the optically thin rates $`1.38\times10^9 J_\nu`$ and
$`1.5\times10^9 J_\nu`$ s⁻¹ of Glover & Jappsen (2007, eqs. 48 and 51), for
molecules in the (v, J) = (0, 0) level and a spectrum flat across the band.
Wolcott-Green & Haiman (2011, hereafter WG11, §2.3) find
$`1.39\times10^9`$ and $`1.55\times10^9 J_\nu`$ s⁻¹, within 3%. For other
spectra the rates are evaluated with the same coefficients at $`J_{21}`$. The
mean of $`J_\nu`$ over 11.2–13.6 eV (uniform in ν) is 1.208, 1.023 and 0.9986
times $`J_\nu(12.4\ \mathrm{eV})`$ for black bodies of 10⁴, 2×10⁴ and 10⁵ K,
so for a 10⁴ K black body $`k_\mathrm{H_2}`$ and $`k_\mathrm{HD}`$ are low by
about 20% if the rate follows the band mean (the exact factor depends on the
positions of the dissociating lines).

The H⁻ photodetachment is not shielded. Its rate

```math
k_\mathrm{H^-} = 4\pi \int_{\nu_0}^{\nu_1} \frac{J_\nu}{h\nu}\,
\sigma_\mathrm{H^-}(\nu)\, d\nu
\quad [\mathrm{s^{-1}}]
```

runs from the threshold $`h\nu_0 = 0.74`$ eV to $`h\nu_1 = 13.6`$ eV, with the
cross section $`\sigma_\mathrm{H^-} = 3.486\times10^{-16}\,(x - 1)^{3/2}
x^{-3.11}`$ cm², $`x = h\nu/0.74\ \mathrm{eV}`$, of Tegmark et al. (1997,
App. A), a fit to Wishart (1979). Most of it comes from photons of 1–3 eV,
far below the LW band, so it depends on the spectral shape at fixed
$`J_{21}`$. For $`J_\nu`$ independent of ν it is $`1.10\times10^{-10}J_{21}`$
s⁻¹; the integral changes by 1% if $`h\nu_1`$ is 11.2 eV instead.
$`F_\mathrm{H^-}`$ is the ratio of the rate for the spectrum in use to
this flat-spectrum rate, at the same $`J_{21}`$:

Table 7.1: H⁻ photodetachment rate for five spectral shapes, as
$`F_\mathrm{H^-}`$ (the rate relative to the flat spectrum at the same
intensity at 12.4 eV, as used) and, for comparison with the literature, as α
in $`k_\mathrm{H^-} = 10^{-10}\alpha J_{21}`$ with $`J_{21}`$ the intensity just
below 13.6 eV. Omukai (2001, App. A) gives α = 8 for ν⁻¹ and 2×10³ for a 10⁴ K
black body; Shang, Bryan & Haiman (2010, Appendix, reaction 25) give 2000 and
0.1 for 10⁴ and 10⁵ K black bodies.

| spectrum below 13.6 eV | $`F_\mathrm{H^-}`$ | $`\alpha`$ (with $`J_{21}`$ at 13.6 eV) |
|---|---|---|
| flat (default) | 1 | 1.10 |
| $`J_\nu \propto \nu^{-1}`$ | 6.760 | 8.18 |
| black body, $`T_\mathrm{bb} = 10^4`$ K | 594.6 | 2002 |
| black body, $`T_\mathrm{bb} = 2\times10^4`$ K | 2.609 | 4.38 |
| black body, $`T_\mathrm{bb} = 10^5`$ K | 0.1172 | 0.117 |

The H₂ self-shielding factor is the fit of WG19 (eqs. 7–8),

```math
f_\mathrm{sh,H_2} = \frac{0.965}{(1 + x/b_5)^{\alpha(n_\mathrm{H},T)}}
 + \frac{0.035}{(1 + x)^{1/2}}\, \exp\!\left[-8.5\times10^{-4}(1 + x)^{1/2}\right],
\qquad x = \frac{N_\mathrm{H_2}}{5\times10^{14}\ \mathrm{cm^{-2}}},
```

```math
\alpha = A_1(T)\, \exp\!\left(-0.2856 \log_{10} n_\mathrm{H}\right) + A_2(T),
\qquad A_1 = 0.8711\log_{10}T - 1.928,
\qquad A_2 = -0.9639\log_{10}T + 3.892,
```

with $`n_\mathrm{H}`$ in cm⁻³, $`T`$ in K and
$`b_5 = (2k_\mathrm{B}T/m_\mathrm{H_2})^{1/2}/(10^5\ \mathrm{cm\ s^{-1}})`$,
written with $`m_\mathrm{H_2} = 2m_\mathrm{p}`$. WG19 write
`dexp` in eq. 8 without defining it; read as the natural exponential it
reproduces the fit drawn in their Fig. 2 to a few per cent, read as a power of
ten it does not. The factor has the form of Draine &
Bertoldi (1996, hereafter DB96, eq. 37; WG19, eq. 6) with α in place of 2, and
follows the populations of the excited levels through its dependence on
$`n_\mathrm{H}`$ and $`T`$. WG19 (§3) fitted it for $`T \le 8000`$ K and
$`N_\mathrm{H_2} \le 10^{17}`$ cm⁻², and find it good up to
$`n_\mathrm{H} \sim 10^7`$ cm⁻³ at 8000 K. Above 8000 K α is held at its
8000 K value (§7.2.1).

The HD self-shielding factor is the fit of WG11 (eq. 8),

```math
f_\mathrm{sh,HD} = \frac{0.9379}{(1 + x/b_5)^{1.879}}
 + \frac{0.03465}{(1 + x)^{0.473}}\, \exp\!\left[-2.293\times10^{-4}(1 + x)^{1/2}\right],
\qquad x = \frac{N_\mathrm{HD}}{8.465\times10^{13}\ \mathrm{cm^{-2}}},
```

with the $`b_5`$ of HD ($`m_\mathrm{HD} = 3m_\mathrm{p}`$). WG11 fitted it to
the shielding of molecules all in the (v, J) = (0, 0) level, at 200 K (their
Fig. 1), and use the same fit for H₂ with the $`b_5`$ of H₂. It is 0.9725 at
$`N_\mathrm{HD} = 0`$, as fitted. Where collisions populate the excited
rotational levels, above the HD critical density $`n \sim 10^6`$ cm⁻³, the
molecules are spread over more levels, the column in each absorbing level is
smaller, and the lines shield less: WG11 (§4) find the shielding factor larger
by a factor of a few for LTE populations. At high density the fit therefore
overestimates the shielding and underestimates $`k_\mathrm{HD}`$. Above
10³ K it is used beyond the temperatures WG11 tested.

**Cross-shielding** (`ChemParams::lw_cross_shield = LwCrossShield::wg11`, the
default). H I shields H₂ and HD, and H₂ shields HD, by their Lorentz wings
(WG11 §2.5). WG11 write the total factors as products,

```math
f_\mathrm{HD} = f_\mathrm{sh,HD}(N_\mathrm{HD}, T)\, f_1(N_\mathrm{HI})\, f_2(N_\mathrm{H_2})
\quad \text{(WG11, eq. 11)},
\qquad
f_\mathrm{H_2} = f_\mathrm{sh,H_2}\, f_1(N_\mathrm{HI})
\quad \text{(WG11, eq. 13)},
```

```math
f_i = \frac{\exp(-\alpha_i x_i)}{(1 + x_i)^{\delta_i}},
\qquad x_i = N_i/\zeta_i
\qquad \text{(WG11, eq. 12)},
```

with (WG11, Table 1) H I: α₁ = 0.149, δ₁ = 1.62, ζ₁ = 2.85×10²³ cm⁻²; H₂:
α₂ = 0.00520, δ₂ = 0.238, ζ₂ = 2.34×10¹⁹ cm⁻². The factors do not depend on T. At $`N_\mathrm{HI}`$ =
10²², 10²³, 10²⁴ cm⁻² $`f_1`$ = 0.94, 0.58, 0.052; at $`N_\mathrm{H_2}`$ = 10¹⁹,
10²⁰, 10²¹ cm⁻² $`f_2`$ = 0.92, 0.66, 0.33. WG11 fit eq. 11 to their line-by-line
calculation within a factor of two for $`N_\mathrm{HD} \lesssim 10^{20}`$,
$`N_\mathrm{H_2} \lesssim 10^{22}`$, $`N_\mathrm{HI} \lesssim 10^{24}`$ cm⁻² and
$`T \lesssim 10^3`$ K, and find H I shielding of H₂ "nearly identical" to that
of HD; they leave out the shielding of H₂ by HD. Two departures from WG11:
$`f_1`$ multiplies the WG19 self-shielding of H₂ here, not their eq.-8 fit, so
the product is not the one WG11 fitted and their factor-of-two accuracy is not
established for it (the H I factor acts through the Lorentz wings and does not
depend on T, which makes the combination plausible); and the factors are used
outside the fitted ranges without a cap. WG11 report their largest errors, worse
than a factor of two, at $`N_\mathrm{HI} = 10^{24}`$ cm⁻², and fitted only
molecules in (v, J) = (0, 0); beyond $`N_\mathrm{HI} \sim 10^{24}`$ cm⁻²
$`f_1`$ falls as $`e^{-0.149x}`$ (1.6×10⁻⁵ at 10²⁵ cm⁻²) and drives both rates
towards zero. Zero columns give
$`f_1 = f_2 = 1`$ exactly. With `LwCrossShield::none` each factor takes the
column of its own species only. The columns
$`N_\mathrm{HI}`$ (`ChemShielding::Nc_H`, atomic H), $`N_\mathrm{H_2}`$ and
$`N_\mathrm{HD}`$ [cm⁻²] are the one-sided columns of Chapter 6 (§6.1.2), from
the centre of the core to its edge. The self- and cross-shielding factors are
fits for slabs as functions of the column from the irradiated face (WG19,
§2.1; WG11, §2.4 and §4), the one-sided column.

### 7.1.2 Cosmic rays and radioactive elements

The chemistry takes one ionization rate $`\zeta_\mathrm{CR}`$. It scales the
cosmic-ray reactions (Chapter 3, §3.2.4; Chapter 4), the cosmic-ray heating
(Chapter 6, §6.1.9), the cosmic-ray desorption from grains (Chapter 5, §5.1.2) and
the test for non-thermal ionization in the Saha regime (Chapter 8, §8.2.2).
The collapse applications compute it as follows.

**Primordial models.**

```math
\zeta_\mathrm{CR} = \zeta_\mathrm{CR,0} \exp\!\left(-\frac{\rho\lambda_\mathrm{J}/2}{\Sigma_\mathrm{CR}}\right)
\quad [\mathrm{s^{-1}}],
\qquad \Sigma_\mathrm{CR} = 96\ \mathrm{g\ cm^{-2}},
```

where `PRIM_CR_ATTEN_COL_DENS` sets $`\Sigma_\mathrm{CR}`$. This is N19 (eq. 31), $`\zeta_\mathrm{CR} = \zeta_\mathrm{CR,0} \exp(-N_\mathrm{H}/4.3\times10^{25}\ \mathrm{cm^{-2}})`$ after Nakano &
Umebayashi (1986), with the column written as a column mass,
$`(1 + 4y_\mathrm{He})\,m_\mathrm{p} N_\mathrm{H}`$ [g cm⁻²]. N19 take
$`N_\mathrm{H} = n_\mathrm{H}\lambda_\mathrm{J}`$, the depth across the core;
here it is the one-sided column $`n_\mathrm{H}\lambda_\mathrm{J}/2`$ from the
centre of the core to its edge, as every column (Chapter 6, §6.1.2). 96 g cm⁻²
corresponds to $`4.31\times10^{25}`$ cm⁻².

**Metal models.** Both the collapse applications and `metal_chem` supply the
sum of attenuated cosmic-ray ionization and two radionuclide contributions.

```math
\zeta_\mathrm{CR} =
\zeta_\mathrm{CR,0}\exp\!\left(-\frac{\rho\lambda_\mathrm{J}/2}{\Sigma_\mathrm{CR}}\right)
 + \zeta_\mathrm{SRA} + \zeta_\mathrm{LRA}
\quad [\mathrm{s^{-1}}].
```

By default, $`\zeta_\mathrm{SRA} = 0.076\,\zeta_\mathrm{CR,0}`$ and
$`\zeta_\mathrm{LRA} = 1.4\times10^{-22}\,Z\ \mathrm{s^{-1}}`$, where $`Z`$ is
metallicity in solar units. N21 (p. 3397, eqs. 12–15)
add these three sources and assume a linear scaling of short-lived radionuclide
ionization with the unattenuated CR rate and of long-lived radionuclide
ionization with metallicity. ARCHE uses the one-sided column mass
$`\rho\lambda_\mathrm{J}/2`$ in g cm⁻². With zero unattenuated CR rate, the default
long-lived term still applies. N21's own runs at $`\zeta_\mathrm{ion} = 0`$ have
no ionization source at all (their §3.1, p. 3397); add `METAL_LRA_RATE=0` to
reproduce them. At $`\zeta_\mathrm{CR,0}=0`$, the radionuclide rate
also drives reactions scaled by $`\zeta/(1.36\times10^{-17}\ \mathrm{s^{-1}})`$,
using the same reaction scaling as cosmic rays as an approximation for decay
products.

Umebayashi & Nakano (2009, p. 72, Tables 1–2 and p. 75, §4) estimate
$`1.4\times10^{-22}`$ s⁻¹ per H₂ molecule from long-lived nuclides, predominantly
⁴⁰K. Their adopted rate when short-lived nuclides are included is
$`7.6\times10^{-19}`$ s⁻¹ for the canonical ²⁶Al abundance, with ²⁶Al dominating.
The separate short-lived normalization here follows N21 eq. (14) and Higuchi,
Machida & Susa (2018, hereafter H18, p. 3332, eq. 3).

An explicit scale, including zero, selects the entire corresponding
radionuclide term. Leave both scales unset or empty to use the default
prescriptions. Each term takes one setting: the applications stop before the
first step (exit 1) when `METAL_SRA_RATE` and `METAL_CR_ATTEN_SECOND_FRAC`, or
`METAL_LRA_RATE` and `METAL_CR_METAL_BKGND`, are both set.

**Table 7.2.** Runtime parameters for metal ionization, their defaults, units,
and source equations.

| Parameter | Default | How it sets the rate |
|---|---|---|
| `METAL_ZETA0` | required | Unattenuated CR rate [s⁻¹] |
| `METAL_CR_ATTEN_COL_DENS` | 96 g cm⁻² | CR attenuation column scale (H18 p. 3332, eq. 2) |
| `METAL_CR_ATTEN_SECOND_FRAC` | 0.076 | SRA fraction of the unattenuated CR rate (N21 eq. 14). Not with `METAL_SRA_RATE` |
| `METAL_CR_METAL_BKGND` | 1.4 × 10⁻²² s⁻¹ | LRA coefficient per solar metallicity (N21 eq. 13). Not with `METAL_LRA_RATE` |
| `METAL_SRA_RATE` | unset | Dimensionless scale of 7.6 × 10⁻¹⁹ s⁻¹ (H18 eq. 3). Not with `METAL_CR_ATTEN_SECOND_FRAC` |
| `METAL_LRA_RATE` | unset | Dimensionless scale of 1.4 × 10⁻²² Z s⁻¹ (H18 eq. 4). Not with `METAL_CR_METAL_BKGND` |

### 7.1.3 X-ray ionization (ARCHE_XRAY)

The X-ray field is a single photon energy $`E_\mathrm{X}`$ [eV] (`*_E_X_EV`,
default 300 eV) with the primary H ionization rate $`\zeta_\mathrm{X}`$
(`*_ZETA_X`, default 0). In the collapse applications $`\zeta_\mathrm{X}`$ is
the unattenuated value, which §7.1.4 reduces. The primary He and He⁺ rates
are

```math
\zeta_\mathrm{X,He} = \zeta_\mathrm{X}\,\frac{\sigma_\mathrm{He}(E_\mathrm{X})}{\sigma_\mathrm{H}(E_\mathrm{X})},
\qquad
\zeta_\mathrm{X,He^+} = \zeta_\mathrm{X}\,\frac{\sigma_\mathrm{He^+}(E_\mathrm{X})}{\sigma_\mathrm{H}(E_\mathrm{X})}
\quad [\mathrm{s^{-1}}],
```

with the fits of Verner et al. (1996, eq. 1 and Table 1) for the 1s shells
of H I, He I and He II. At 300 eV, $`\sigma_\mathrm{He}/\sigma_\mathrm{H} = 26.7`$. The primary electrons carry $`E = E_\mathrm{X} - 13.6`$ eV (from H),
$`E_\mathrm{X} - 24.6`$ eV (from He) and $`E_\mathrm{X} - 54.42`$ eV (from He⁺).
Each primary electron causes $`\Phi_\mathrm{H}(E, x_\mathrm{e})`$ secondary H
ionizations and $`\Phi_\mathrm{He}(E, x_\mathrm{e})`$ secondary He ionizations
and deposits $`E_\mathrm{h}(E, x_\mathrm{e})`$ [eV] as heat, with
$`x_\mathrm{e} = y_\mathrm{e}/(1 + y_\mathrm{He})`$ clamped to $`[0, 1]`$:

```math
\Phi_X = c_X(u)\,\left[1 - x_\mathrm{e}^{p(u)}\right]^{q(u)} \frac{E}{E_{\mathrm{ion},X}}
\quad (E \ge 28\ \mathrm{eV}),
\qquad
E_\mathrm{h} = \left\{1 - \left[1 - x_\mathrm{e}^{p'(u')}\right]^{q'(u')}\right\} E
\quad (E \ge 11\ \mathrm{eV}),
```

where $`u = E/(28\ \mathrm{eV})`$, $`u' = E/(11\ \mathrm{eV})`$,
$`E_\mathrm{ion,H} = 13.60`$ eV and $`E_\mathrm{ion,He} = 24.59`$ eV. Each of
$`c_X`$, $`p`$, $`q`$, $`p'`$ and $`q'`$ is a constant plus a power law, e.g.
$`c_X = c_{X,1} + 0.9904\,u^{-0.006490}`$ with $`c_{\mathrm{H},1} = -0.5517`$
and $`c_{\mathrm{He},1} = -0.8986`$; `cooling/xray_secondary.h` lists all
coefficients. $`\Phi_X = 0`$ below 28 eV and $`E_\mathrm{h} = E`$ below 11 eV.
The coefficients are unpublished fits by K. Sugimura (2026, private
communication) to the Monte Carlo results of Shull & van Steenberg (1985).
They revise the fits of Ricotti, Gnedin & Shull (2002, App. A).

The code advances H, He and He⁺ over the step $`\Delta t`$ as

```math
\Delta y_\mathrm{H} = y_\mathrm{H}\left[1 - e^{-\zeta_\mathrm{eff,H}\Delta t}\right],
\qquad
\zeta_\mathrm{eff,H} = \zeta_\mathrm{X}\left[1 + \Phi_\mathrm{H}(E_\mathrm{X} - 13.6)\right]
 + \zeta_\mathrm{X,He}\,\Phi_\mathrm{H}(E_\mathrm{X} - 24.6)\,\frac{y_\mathrm{He}}{y_\mathrm{H}},
```

```math
\Delta y_\mathrm{He} = y_\mathrm{He}\left[1 - e^{-\zeta_\mathrm{eff,He}\Delta t}\right],
\qquad
\zeta_\mathrm{eff,He} = \zeta_\mathrm{X,He}\left[1 + \Phi_\mathrm{He}(E_\mathrm{X} - 24.6)\right]
 + \zeta_\mathrm{X}\,\Phi_\mathrm{He}(E_\mathrm{X} - 13.6)\,\frac{y_\mathrm{H}}{y_\mathrm{He}},
```

and, in models with He²⁺, $`\Delta y_\mathrm{He^+} = y_\mathrm{He^+}[1 - e^{-\zeta_\mathrm{X,He^+}\Delta t}]`$ without secondary ionizations. Each
ionization releases one electron. $`y_\mathrm{H}`$ and $`y_\mathrm{He}`$ are
the neutral H and He abundances at the start of the update. The abundance ratios
in the cross terms turn the secondary ionizations caused by the photoelectrons
of the other element into a rate per atom, so that
$`y_\mathrm{H}\zeta_\mathrm{eff,H} + y_\mathrm{He}\zeta_\mathrm{eff,He}`$ counts
each ionization once (IO11, §2.4.3); a cross term is 0 when its target
abundance is 0 (`xray::ionization_rates`, `cooling/xray_secondary.h`). The
energy spent on ionization and heat then stays at or below the absorbed photon
energy (`tests/xray_energy_budget.cc`); it equals it at $`x_\mathrm{e} = 1`$,
where $`\Phi_\mathrm{H} = \Phi_\mathrm{He} = 0`$ and $`E_\mathrm{h} = E`$.
H₂ is not a target of the secondary ionizations (the fits are for atomic H and
He). In H₂-dominated gas the H ionizations by the He photoelectrons all go to
the atomic H: $`\zeta_\mathrm{eff,H}`$ grows as $`1/y_\mathrm{H}`$, while
$`y_\mathrm{H}\zeta_\mathrm{eff,H} \rightarrow y_\mathrm{He}\zeta_\mathrm{X,He}\,\Phi_\mathrm{H}(E_\mathrm{X} - 24.6)`$
stays finite, and one update ionizes at most $`y_\mathrm{H}`$.
The heating rate per unit mass is

```math
\Gamma_\mathrm{X} = \frac{\zeta_\mathrm{X}\, y_\mathrm{H}\, E_\mathrm{h}(E_\mathrm{X} - 13.6)
 + \zeta_\mathrm{X,He}\, y_\mathrm{He}\, E_\mathrm{h}(E_\mathrm{X} - 24.6)
 + \zeta_\mathrm{X,He^+}\, y_\mathrm{He^+}\,(E_\mathrm{X} - 54.42)}{(1 + 4y_\mathrm{He})\,m_\mathrm{p}}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}],
```

with the energies converted from eV to erg. The abundances are those after
the ionization update of the step. The He⁺ term is evaluated only when He⁺
was ionized in the step. H₂ is not photoionized by X-rays.

### 7.1.4 X-ray attenuation

The collapse applications attenuate $`\zeta_\mathrm{X}`$ by

```math
\zeta_\mathrm{X} \rightarrow \zeta_\mathrm{X}\, e^{-\tau_\mathrm{X}},
\qquad
\tau_\mathrm{X} = n_\mathrm{H} L_\mathrm{sh,H}\left[(y_\mathrm{H} + 2y_\mathrm{H_2})\, \sigma_\mathrm{H}(E_\mathrm{X}) + y_\mathrm{He}\,\sigma_\mathrm{He}(E_\mathrm{X})\right] .
```

This form follows IO11, with the one-sided shielding length
$`L_\mathrm{sh,H}`$ of Chapter 6 (§6.1.2). H₂ counts as two H atoms
($`\sigma(\mathrm{H_2}) = 2\sigma_\mathrm{H}`$). $`y_\mathrm{He}`$ is the neutral He
abundance; at 300 eV, $`y_\mathrm{He}\sigma_\mathrm{He}/\sigma_\mathrm{H} = 2.2`$ for
$`y_\mathrm{He} = 0.0833`$, so He absorbs about two thirds of the photons in atomic gas.

---

## 7.2 Implementation

### 7.2.1 Lyman–Werner channels

- In the network steps the three LW reactions are first-order sinks in the
  rate equations and the Jacobian of the implicit step. After a Saha step
  (Chapter 8) they act on the Saha composition as
  $`\Delta y = y[1 - e^{-k\Delta t}]`$, operator-split; a following Saha step
  recomputes the composition from the element budgets and $`T`$ (Chapter 8,
  §8.1).
- They change the composition at fixed specific internal energy. This
  neglects the heat of photodissociation and photodetachment: the LW
  channels add no heating and do not enter $`\Lambda_\mathrm{chem}`$
  (Chapter 6, §6.1.8).
- $`b_5`$ follows $`T`$, while α uses $`\min(T, 8000\ \mathrm{K})`$. For
  $`T \gtrsim 163`$ K ($`A_1 \ge 0`$) this gives α ≥ 0.1298, the value of
  $`A_2`$ at 8000 K, so $`f_\mathrm{sh,H_2} \le 1`$. The linear extrapolation of
  α in $`\log_{10}T`$ would turn negative at high density above
  $`1.09\times10^4`$ K. Below 163 K $`A_1 < 0`$ and α
  falls towards low density: 1.20 at 50 K and $`n_\mathrm{H} = 10^{-3}`$ cm⁻³,
  and 1.66 at 50 K and $`n_\mathrm{H} = 0.1`$ cm⁻³, where the default collapse
  starts. In colder and more diffuse gas α turns negative (at 50 K below
  $`n_\mathrm{H} = 2.2\times10^{-6}`$ cm⁻³), and $`f_\mathrm{sh,H_2}`$ can exceed 1;
  a host code that passes such gas uses the fit outside its range.
- The WG19 fit is used at every density up to the end of a collapse
  (`*_XNH_STOP`, default $`10^{21}`$ cm⁻³), and the WG11 fit for HD at every density and
  temperature, beyond the (v, J) = (0, 0) populations and the 200 K at which
  it was fitted (§7.1.1).
- Above the $`n_\mathrm{H} \sim 10^7`$ cm⁻³ up to which WG19 find their fit good, the
  density dependence of α is an extrapolation. The factor
  $`\exp(-0.2856 \log_{10} n_\mathrm{H})`$ is still 0.14 at 10⁷ cm⁻³ and keeps
  falling, so at fixed $`T`$ and $`N_\mathrm{H_2}`$ $`f_\mathrm{sh,H_2}`$ keeps
  rising: from 10⁷ to 10¹¹ cm⁻³ by a factor of 2.2 at 3000 K and
  $`N_\mathrm{H_2} = 10^{19}`$ cm⁻², and of 7.4 at 8000 K and 10²² cm⁻² (columns
  beyond the fitted 10¹⁷ cm⁻² too). Level populations in LTE depend on $`T`$ alone
  (WG19, §2.3), and $`f_\mathrm{sh,H_2}`$ would then not depend on
  $`n_\mathrm{H}`$; a host code that irradiates such dense gas should allow for this.
- The cross-shielding factors are `lw_shield_by_HI` and `lw_shield_by_H2`
  (`solve/integrator.h`); they act wherever $`k_\mathrm{H_2}`$ and
  $`k_\mathrm{HD}`$ do (network steps and the split after a Saha step). The
  collapse applications pass `ChemShielding::Nc_H` = y(H) n_H L_sh,H;
  `*_LW_CROSS_SHIELD=none` leaves the self-shielding only.
- $`F_\mathrm{H^-}`$ is `ChemShielding::Hm_photodetach` (default 1, the flat
  spectrum). The collapse applications compute it once, before the first
  step, from `*_LW_SPECTRUM` and `*_LW_TBB` (`kinetics/lw_spectrum.h`, a
  16384-point midpoint rule in ln E, relative error below 10⁻⁷).

### 7.2.2 X-ray channels

- The X-ray ionization is operator-split: it acts after each accepted
  chemistry step, at fixed specific internal energy plus
  $`\Gamma_\mathrm{X}\,\Delta t`$, and the temperature of the step's end state
  is re-derived from the equation of state (Chapter 2, §2.2.1).
- Because $`\Gamma_\mathrm{X}`$ uses the abundances after the update, it
  underestimates the heat deposited in the step where
  $`\zeta_\mathrm{eff,H}\Delta t \gtrsim 1`$ or $`\zeta_\mathrm{eff,He}\Delta t \gtrsim 1`$.
- A single photon energy (default 300 eV) is used in place of the spectral
  integrals of IO11 (§2.4.3).

---

## References

Draine & Bertoldi (1996, DB96); Glover & Jappsen (2007); Higuchi et al. (2018,
H18); Inayoshi & Omukai (2011, IO11); Nakano & Umebayashi (1986); Nakauchi et
al. (2019, N19, 2021, N21); Omukai (2001); Ricotti et al. (2002); Shang, Bryan
& Haiman (2010); Shull & van Steenberg (1985); Sugimura (2026); Tegmark et al.
(1997); Umebayashi & Nakano (2009); Verner et al. (1996); Wishart (1979);
Wolcott-Green & Haiman (2011, WG11, 2019, WG19). Full entries are in
[references.md](references.md).

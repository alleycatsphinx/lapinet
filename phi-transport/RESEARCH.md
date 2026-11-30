# φ-Transport laboratory · numerical research log

Status: experimental reference model, **not** a derivation of hydrogen or a confirmed continuum limit. The independent Lapinet laboratory is at [`index.html`](./index.html).

## 2026-11-29 · Coulomb response, spatial refinement, and finite volume

### Definitions and method

The simulator projects integer six-coordinate addresses into a three-dimensional icosahedral cut-and-project window (internal-window radius 1.5). Its 12 disjoint edge matchings provide a palindromic, reversible second-order schedule of complex proton/electron amplitudes and classical U(1) electric flux and link phase. The gauge field is solved from Gauss's law; **no direct `−1/r` interaction is inserted into the matter evolution**.

Unless stated otherwise:

- Initial probability densities are independent Gaussian packets of standard deviation **σ = 0.6 Bohr**; charges are +1 and −1, with proton-to-electron mass ratio **25:1** as a motion-visible toy control.
- Physical domain radius is **3.2 Bohr**, and graph scale is `a = physicalRadius / projectedRadius`.
- The gauge-coupled run is compared with an *identically initialized* freely spreading run on the same graph. The quantity `Δ⟨r⟩` is the coupled-minus-free expectation of pair separation, computed from the full independent joint density `Pₚ(i)Pₑ(j)`; `ΔRMS` is a distinct observable.
- All duration comparisons use exact model duration **τ = 0.6** (partial final transport gates where needed), not simply a common number of events. These model duration/length calibrations are **assumed**, not emergent predictions.

### Fixed physical volume

The original test placed the proton packet at the origin and the electron packet at `(0, −2.016, 0)` Bohr. The results at τ=0.6 are:

| Projected cutoff | Sites | Link scale a | Δ⟨r⟩, Bohr | ΔRMS, Bohr |
| ---: | ---: | ---: | ---: | ---: |
| 1.6 | 265 | 2.000 | −0.017292 | −0.014435 |
| 2.0 | 435 | 1.600 | −0.030233 | −0.026611 |
| 2.4 | 887 | 1.333 | −0.031432 | −0.026446 |
| 3.2 | 1,919 | 1.000 | −0.036444 | −0.029682 |
| 4.0 | 3,981 | 0.800 | −0.033256 | −0.026639 |

The coupled pair moves inward relative to free transport at every resolution, but the finest two **mean** results disagree by approximately 9%, so this is not a converged continuum observable. The maximal Gauss residual stays below `3×10⁻¹³`, and halving the numerical step alters the pair mean shift only by approximately `1–5×10⁻⁶` Bohr, while reducing energy drift fourfold. The spatial/finite-volume model, not integration error, dominates the differences.

### Position and orientation controls

Placing the same two packets **symmetrically** about the origin, at ±1.008 Bohr, reduces Δ⟨r⟩ to approximately `−0.017962` (887 sites), `−0.018123` (1,919), `−0.018689` (3,981). This is roughly half the original offset-placement response, exposing a significant finite-boundary/placement effect. The symmetric result does show a smaller relative refinement spread; it is **not** evidence that the original stronger attraction was physical.

At 3,981 sites, symmetric separation 2 Bohr, rotation along x, y, z, xy and xyz directions yields Δ⟨r⟩ between `−0.018458` and `−0.018590` Bohr (about 0.7% spread); icosahedral angular bias looks modest in this particular sample. That is not a full isotropy proof.

Varying separation from 1.2 to 2.4 Bohr in the small 3.2-Bohr-radius domain produces a **far flatter** center response than a bare inverse-square law. This matters: a negative separation shift alone cannot establish Coulomb's law.

### Increase the *physical* domain at fixed link scale

The crucial control holds `a = 0.8 Bohr` and σ=.6 fixed while changing the **physical radius** and site count:

| Physical radius | Projected cutoff | Sites | Relative RMS of fitted Coulomb energy-slope shape |
| ---: | ---: | ---: | ---: |
| 3.2 Bohr | 4 | 3,981 | 4.11% |
| 4.8 Bohr | 6 | 12,667 | 2.16% |
| 6.4 Bohr | 8 | 30,741 | 1.33% |

To isolate cross-interaction, the initial graph-Laplacian electric field was decomposed into separate positive and negative source fields, each compensated by a uniform opposite background (`ρₚ−1/N` and `ρₑ−1/N`). These backgrounds cancel in the combined neutral configuration. The energy is split into `U_self,p + U_self,e + U_cross`; the split recombines to the original field energy to better than `3×10⁻¹³`.

We compare the finite-difference **cross-energy slope** from separations 0.8, 1.2, 1.6, 2.0, 2.4, 2.8 Bohr to the analytically expected shape for two continuum Gaussian charge clouds:

\[
 U_{\mathrm{Gaussian\,Coulomb}}(r) \propto -\frac{\operatorname{erf}(r/(2\sigma))}{r}.
\]

After fitting **one** multiplicative coupling strength for each domain, the relative RMS error in the five slope samples drops as the physical boundary moves outward. The best-fit strengths are 1.0432, 0.9852, and 0.9685 respectively in the chosen toy normalization. At the largest domain, the unscaled measured-to-continuum slope ratios range from approximately 0.960 to 1.004. These results support the idea that the graph electric Green function is **approaching a Coulomb-like shape** under this *domain expansion* control. They do **not** establish convergence with `a→0` or a unique physical coupling constant.

For example, at separation near 2.6 Bohr, the dimensionless diagnostic `r² dU_cross/dr` moves from 1.129 to 1.021 to 0.983 across the three domains. Here the actual Gaussian comparator is more appropriate than raw 1/r² at small separations.

### Enlarged-domain transport

At physical duration τ=0.3, separation aligned with +y and symmetric centers, `a=.8`, the **center-of-density** displacement relative to the free control remained inward:

| Radius | d₀=1.2 Bohr | d₀=2.0 Bohr | d₀=2.8 Bohr |
| ---: | ---: | ---: | ---: |
| 3.2 Bohr | −0.014828 | −0.013850 | −0.013252 |
| 4.8 Bohr | −0.012682 | −0.010177 | −0.007653 |
| 6.4 Bohr | −0.012141 | −0.009269 | −0.006352 |

These are **relative centroid-separation** shifts, *not* total pair-separation expectations. At the largest domain and `d₀=2.8`, the coupled-minus-free **RMS separation is instead positive** (`+0.000259` Bohr), because the clouds also spread. Thus “attractive centroid force” and “binding” are not interchangeable. Maximal Gauss residuals in this enlarged dynamic test were less than `6×10⁻¹⁴`, and absolute relative energy drift was about `10⁻⁴`.

### Remaining falsification targets

1. **True spatial limit:** at fixed *physical* volume considerably larger than the packets, refine `a→0` while independently estimating the graph diffusion coefficient and static Green function. The domain-expansion test above fixes `a`; it is not this test.
2. **Self-field control:** remove or separately track spurious position-dependent self-energy. A dual-field or multilattice design with individually sourced flux and a neutralizing boundary/reference field is a viable control, not yet an established physical model.
3. **Charge-sign response:** add a consistent background-charge channel to compare repulsion and attraction without violating neutrality/Gauss's law on a closed graph.
4. **Spectrum and binding:** test stationary eigenstates, orbital shapes, long-time moments, and scaling with the physical 1836:1 mass ratio. Short-time inward motion alone is insufficient.
5. **Reversible GPU implementation:** translate twelve conflict-free matchings to WGSL and compare against the double-precision CPU reference. The current browser version is **not yet GPU-compute**.

## Reproduction

From this directory with a recent Node.js:

```bash
node phi-transport-test.mjs
node phi-transport-convergence.mjs
node --expose-gc phi-transport-extent.mjs
```

The numerical experiments in these scripts are deterministic and use no downloaded datasets or precomputed lookup tables. All calculations are in toy-model units calibrated by explicit constants in `phi-transport-engine.js`.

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
node phi-transport-hidden-tests.mjs
```

The numerical experiments in these scripts are deterministic and use no downloaded datasets or precomputed lookup tables. All calculations are in toy-model units calibrated by explicit constants in `phi-transport-engine.js`.

## 2026-11-29 · Hidden-state multiplicity tests A and B

We tested whether an apparent projected force arises from additional lifted states alone, and whether a signed Gauss-constrained link field distinguishes opposite and like charges. The exact reproducible test is `phi-transport-hidden-tests.mjs`.

### Lift definition and audit

**This is a two-sheet phason-window *toy lift*, NOT an E8 root-lattice implementation.** Start with the existing 6D integer cut-and-project graph. Keep every accepted vertex as sheet 0. A vertex additionally has sheet 1 if its six-coordinate perpendicular projection lies inside a second radius-1.5 acceptance ball whose center is displaced by 0.5 along the internal projection of the first coordinate axis. Both sheets render at the **same physical XYZ** when present. Existing permitted axis edges are copied within each sheet; duplicates may be joined by vertical intersheet links. All edge groups remain disjoint matchings and are evolved through symmetric reversible local gates.

For projected cutoff 4 (physical radius 3.2 Bohr), 3,981 distinct projected sites became **6,916 lifted states** (2,935 duplicates), with **25,875 links** and 2,935 vertical transitions. Each site multiplicity is one or two. The initial *marginal projected* Gaussian packet density is identical between lifted and collapsed controls: each lifted amplitude is weighted by the inverse square root of its site's multiplicity before normalization.

### Test A: topology-only independent reversible transport

No electric field, Coulomb potential, or matter–matter coupling. Each species makes an independent unitary quantum walk on the exact same graph. The initial packets are symmetric at ±1 Bohr, σ=.6, mass ratio 25:1; results are for model duration τ=.3:

| Transport graph | Change of projected centroid separation, Bohr |
| --- | ---: |
| One sheet | +0.00379990 |
| Two sheets, vertical links absent | +0.00135901 |
| Two sheets, vertical links active | +0.00141282 |

The active lift differs from the one-sheet result by `−0.00238708` Bohr: it reduces the apparent **outward spreading**, but the two free clouds still move apart slightly. This is a **one-body projection effect**, not genuine proton–electron attraction. A second control evolved both species together and separately on the same lifted graph; their wavefunction components agreed **bit-for-bit** (maximum difference exactly zero). Independent linear dynamics on an unsigned graph cannot create a pairwise interaction. A shared joint-state constraint, charge representation, or field would be required. This does not exclude effective interactions from *noncrossing histories or exclusion rules*, which we have not tested.

### Test B: electric U(1) link field and charge sign

On the same lifted graph, enable a classical U(1) link phase and electric field. The field satisfies local Gauss law `div E = qₚ|ψₚ|² + qₑ|ψₑ|² − (qₚ+qₑ)/N`. The final uniform term is a **static neutralizing background**: without it, a closed finite graph cannot carry nonzero net charge for like-charge pairs. Matter hopping transports exactly the corresponding signed flux; no explicit Coulomb pair potential is inserted. The magnetic plaquette term is switched off in this test.

At τ=.3, the coupled-minus-free **centroid separation** shifts are:

| Physical radius | Lifted states | Initial separation | Opposite (+,−) | Like (+,+) |
| ---: | ---: | ---: | ---: | ---: |
| 3.2 Bohr | 6,916 | 1.2 Bohr | −0.00865406 | +0.00526978 |
| 3.2 Bohr | 6,916 | 2.0 Bohr | −0.00789434 | +0.00283419 |
| 3.2 Bohr | 6,916 | 2.8 Bohr | −0.00744455 | **−0.00059935** |
| 4.8 Bohr | 22,206 | 2.0 Bohr | −0.00581312 | +0.00411828 |
| 4.8 Bohr | 22,206 | 2.8 Bohr | −0.00426387 | +0.00180935 |
| 6.4 Bohr | 53,793 | 1.2 Bohr | −0.00713038 | +0.00602742 |
| 6.4 Bohr | 53,793 | 2.0 Bohr | −0.00530149 | +0.00440425 |
| 6.4 Bohr | 53,793 | 2.8 Bohr | −0.00352885 | +0.00227684 |

All three physical radii use the *same physical projected edge scale* `a=.8`. The tiny inward like-charge shift at small physical radius and `d=2.8` is a finite-volume/background artifact: it changes to outward motion as the boundary recedes. The 6.4-Bohr model has the expected sign at every tested separation. The charge-conjugate controls (−,+) and (−,−) reproduce (+,−) and (+,+) respectively at 3.2 Bohr. The maximum Gauss residual is `<6×10⁻¹⁴` at 6.4 Bohr, and recovery after forward and inverse gates is within approximately `3×10⁻¹⁵`. At 3.2 Bohr the relative energy drift in the coupled runs stays below `1.7×10⁻⁴`.

Separating the sign-even baseline from the sign-dependent response, define `S = (Δ_like + Δ_opposite)/2` and `C = (Δ_like − Δ_opposite)/2`. For `d=2.8`, `S` improves from about `−0.004022` to `−0.001227` to `−0.000626` Bohr as the physical radius increases, while `C` remains positive (`0.003423`, `0.003037`, `0.002903` Bohr). This is an empirical decomposition, **not** an exact separation of background and mutual forces in the nonlinear dynamics.

### Critical single-sheet counterexample

The signed force response is **not unique to hidden multiplicity**. At the same 6.4-Bohr physical radius, the unlifted 30,741-site network gives:

| Initial separation | Opposite (+,−) | Like (+,+) |
| ---: | ---: | ---: |
| 2.0 Bohr | −0.00926894 | +0.00768754 |
| 2.8 Bohr | −0.00635211 | +0.00391536 |

The two-sheet lift *reduces* the signed response magnitude, in this implementation, to about 57–60% of the unlifted control. The extra sheet also increases the number of transport and field links, changing effective conductivity and kinetic dispersion; these have **not** yet been normalized to a shared continuum coupling. Therefore we cannot credit the changed force strength to special hidden physics rather than ordinary channel-count rescaling.

**Neutralizing-background sensitivity.** At the 6.4-Bohr radius, the uniform compensating background for like charges was reassigned from equal charge per *lifted state* to equal total charge per *projected XYZ site* (then split among that site's multiplicities). The outward response changed only `+0.00440425 → +0.00440049` Bohr at `d=2`, and `+0.00227684 → +0.00227252` at `d=2.8`; the signs and Gauss/reversal audits held. This is a limited robustness check against two plausible finite-domain background distributions, **not** an open-boundary or infinite-volume construction.

### Interpretation and next discriminating experiment

- **A fails as a genuine mutual-interaction test:** uncorrelated independent hidden-state walks change projected kinetics but produce exactly zero interaction between independently evolving species.
- **B succeeds at the sign test in the larger domains:** signed, Gauss-preserving gauge feedback yields opposite-charge attraction and like-charge repulsion without explicitly inserting a `1/r` pair potential.
- **B does not establish that multiplicity is required:** the single-sheet graph already supports the signed field response. The present lift is a minimal phason control, not the proposed full E8→H3 multiplicity structure.

The next topology-only candidate must include a **shared admissibility rule on lifted joint histories** (for example, noncrossing paths, exclusion, or group-action constraints) and be tested with U(1) feedback disabled. Its phase and multiplicity structure must then be compared to the field-coupled baseline at matched effective diffusion and gauge normalization. Only if a signed, distance-dependent interaction survives those controls could an emergent-force explanation be supported.

## 2026-11-29 · Joint-state exclusion: a negative attraction test

Reproducibility: `node phi-transport-joint-constraints.mjs`. This is an **exact two-body Hilbert-space** check of the preceding section's shared-rule proposal, not independent one-particle evolution. The two distinguishable excitations occupy ordered configurations `|u,v⟩` of the **same** two-sheet graph, with a joint probability amplitude and separate transport rates (`tₚ=tₑ/25`). A reversible, palindromic matching-gate schedule propagates a tensor-sum kinetic Hamiltonian on that graph, with all U(1) phases, Gauss flux, charge signs, and explicit pair potentials disabled. Two exclusion rules delete hopping transitions leading to forbidden configurations:

1. **Lift-state exclusion:** `u≠v`. Two particles may occupy different hidden sheets of the same projected site.
2. **Projected-site exclusion:** `baseIndex(u)≠baseIndex(v)`. Two particles may not project to the same physical site, even from different hidden sheets.

For every run, the unrestricted reference **begins in precisely the same normalized, exclusion-conditioned joint state**. Thus both evolutions have identical initial correlations and initial centroids; differences reflect their subsequent allowed transport transitions, not differences in initial overlap. The exclusion itself is an *assumed physical rule*, not a consequence deduced from the φ geometry.

With `σ=.6` Bohr, physical cutoff 3.2 Bohr, duration `τ=.42` (model units), and phason shift 0.5, the constrained-minus-unrestricted projected **signed centroid separation** is:

| Cut/project radius | Lifted states | Initial d (Bohr) | Lift-state exclusion | Projected-site exclusion |
| ---: | ---: | ---: | ---: | ---: |
| 1.6 | 454 | 1.2 | **+0.00112386** | **+0.00187815** |
| 1.6 | 454 | 2.0 | **+0.00032127** | **+0.00055847** |
| 2.0 | 774 | 1.2 | **+0.00094611** | **+0.00159534** |
| 2.0 | 774 | 2.0 | **+0.00028981** | **+0.00049793** |

All shifts are in Bohr and **positive = greater separation**, not attraction. As a one-sheet negative control at radius 1.6, both rules coincide and yield `+0.00194363` Bohr for `d=1.2`. The mean **radial** pair distance is also greater under constraint in every tested case: at radius 2.0, `d=1.2`, its changes are `+0.00264666` and `+0.00444640` Bohr respectively. Rules primarily change short-range collision probability, and the effect weakens between the two tested initial separations; it is not a demonstrated `1/r²` force.

Reversibility maximum error `<2.7×10⁻¹⁵`; forbidden amplitudes remain identically zero; norm error `<6×10⁻¹³`. The cut/project radius changes *spatial resolution* at fixed physical cutoff; neither study shows a sign change under that refinement. **Conclusion:** These occupancy constraints create a weak effective **contact repulsion** but fail the proton–electron attraction test. Moreover, the neutral kinetic model is indifferent to an electric charge label: it cannot yield attraction for unlike charges and repulsion for like charges without additional charge-sensitive structure. We stop tuning these exclusions to imitate electromagnetism.

## 2026-11-29 · Pivot: hidden-channel spectrum and refinement scale

Reproducibility: `python phi-transport-hidden-spectrum.py` (NumPy, SciPy, Node). The script obtains *exactly the same graph* from the joint-test module and diagonalizes its sparse **one-body graph Laplacian** `L=D−A`. Its first twelve modes are resolved against a local, normalized sheet-symmetric basis and a sheet-antisymmetric basis on doubly occupied sites. In the symmetric subspace each projected vertex's two copies combine with `1/√2`; the odd channel uses their difference. Physical kinetic energies below multiply Laplacian eigenvalues by `tₑ=1/(2Dϕ a²)` where `a=3.2/R`. These are *toy transport-mode energies*, **not** hydrogen atomic eigenvalues.

With the original weight-one vertical links:

| R | States (lifted) | First nonzero lifted energy | Lowest **pure-odd restricted** energy | Max odd weight among 12 lowest modes |
| ---: | ---: | ---: | ---: | ---: |
| 1.6 | 454 | 0.14451 | 0.46025 | 2.49% |
| 2.0 | 774 | 0.17495 | 0.71093 | 1.95% |
| 2.4 | 1,558 | 0.16044 | 1.03162 | 2.83% |
| 3.2 | 3,347 | 0.19350 | 1.87666 | 2.14% |

The ground state is sheet-symmetric to numerical precision; all of the first twelve modes carry less than 3% of their norm in the odd basis in this rule. The **restricted odd minimum** is the variational bottom of `B₋ᵀLB₋`, not an exact gap of the full, symmetry-mixed Hamiltonian. It grows approximately as `a⁻²` because the vertical link's coupling was held fixed *in dimensionless lattice units* as spatial hopping increased. This is a **choice of continuum scaling**, not a necessary property of a hidden dimension.

Therefore we also tested a second vertical-link weighting, `κ=(a/2)²`, so its physical energy scale `tₑ κ` remains constant while the projected lattice refines:

| R | Vertical weight κ | Pure-odd restricted energy | Max odd weight among 12 lowest modes |
| ---: | ---: | ---: | ---: |
| 1.6 | 1.0000 | 0.46025 | 2.49% |
| 2.0 | 0.6400 | 0.48557 | 15.30% |
| 2.4 | 0.4444 | 0.53081 | 51.20% |
| 3.2 | 0.2500 | 0.67473 | 78.90% |

The *same cut/project geometry* can consequently look nearly single-channel or develop **substantial low-energy hidden-sector participation**, depending on how the internal transport scale is defined. The pure-odd restricted floor is still not constant because overlap-region boundaries and horizontal motion mix channels. Neither scaling constitutes a converged continuum theory, and **neither produces an interaction on its own**: spectral structure here is still one-body.

### Direction change

The occupancy-only test is unpromising for Coulomb attraction. The more discriminating next question is whether the relevant **higher-dimensional representation and its holonomy** compel a particular internal-channel scale and charge-sensitive connection. The current two-sheet phason lift supplies no E8 root multiplicities, no derived internal connection, and no nontrivial geometric phase. A worthwhile next step is to construct a mathematically specified E8/H4-to-H3 projection or other justified fiber structure, calculate its degeneracies and loop transport, and *then* ask whether any shared covariant transport follows **without inserting its interaction sign by hand**. Our present evidence supports none of those stronger claims yet.

## 2026-11-30 · Gravity-control: true acceptance-window graph versus free 6D propagation

Reproducer: `node phi-transport-gravity-window.mjs` (same `buildLattice` engine, no additional numerical dependencies).

**Question:** does a finite hidden-space window destroy the projected `1/r` response, or does a genuinely *windowed cut-and-project graph* itself have three-dimensional large-scale transport?

The two operations must not be conflated:

1. Integrating the *unrestricted 6D* Green function over a **finite ball of hidden detector coordinates** gives an apparent `1/r` response only for `r` small compared with the ball's radius, and crosses back toward `r⁻⁴` at larger `r`.
2. **Restricting the 6D integer graph** to a fixed perpendicular-space acceptance window before constructing its nearest-neighbor edges produces a genuinely **three-dimensional volume-growth graph**, even though each vertex retains six address coordinates.

The second model is the actual `Z6 → R3` φ-quasicrystal graph of the laboratory. We enumerated all sites within a physical radius `R`, internal radius `W`, and retained all signed integer-axis edges whose endpoints were accepted. All tested networks are connected. Their site counts at `R=8` were:

| Window W | Sites | Edges | Growth exponent from R=4 to 8 | `N/R³` | Six-dimensional cut-volume estimate `(16π²/9)W³` |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.25 | 17,719 | 58,464 | 2.98437 | 34.6074 | 34.2695 |
| 1.50 | 30,741 | 112,176 | 2.94896 | 60.0410 | 59.2176 |
| 1.75 | 48,175 | 189,420 | 2.99973 | 94.0918 | 94.0354 |

The growth exponents are finite-radius estimates, not exact asymptotic dimensions. The approximate product of orthogonal 3-ball volumes explains why the state count scales as `R³` at fixed internal window.

### Static Green function and finite-boundary audit

Solve the positive graph Laplacian `L G = δ_origin` on the retained **interior** vertices, with Dirichlet zero boundary values at projected radii `r≥R−1`. The point source is explicitly inserted. For `R=8`, radial-shell averages at intermediate distances are fitted to both `A/r+B` and `C/r⁴+D` using the same population-weighted least squares and a fitted additive boundary offset:

| Window W | Fitted A for 1/r | RMS residual of 1/r fit | RMS residual of 1/r⁴ fit | Residual ratio (1/r⁴)/ (1/r) |
| ---: | ---: | ---: | ---: | ---: |
| 1.25 | 0.01739935 | 0.00003612 | 0.00069051 | 19.1× |
| 1.50 | 0.00894594 | 0.00001420 | 0.00035005 | 24.6× |
| 1.75 | 0.00515586 | 0.00000666 | 0.00019901 | 29.9× |

The conjugate-gradient Dirichlet solve reached maximum residual `<3×10⁻¹¹` in 44–46 iterations at `R=8`. Shell-to-shell deviations and the finite boundary remain visible; the results **favor the 3D-like Green kernel** on this accepted graph, not an exact continuum law.

An independent Python/SciPy implementation in `cut_project_green_probe.py` reproduced the `R=4,W=1.5` graph's **3,981 vertices, one connected component and origin Green value 0.09631453940068121**; the JavaScript solver gave 0.09631453940068124. The two agree to floating-point roundoff despite independently implemented graph enumeration and sparse solvers.

The fit amplitude is **not universal**: changing W changes the density and link conductivity. A simple isotropic edge-density estimate follows from projected edge length `|Δx|²=1/2`:

`κ_eff≈E/(6V),\quad A_pred≈1/(4πκ_eff)=2R³/E`.

The observed `A/A_pred` at `R=8` is `0.9934,0.9800,0.9537` respectively (agreement within 4.7%). This estimate assumes isotropic homogenization and ignores microscopic correctors; it is not a derivation of Newton's constant.

### Passive-defect null experiment: reversibility is insufficient

On the same graph at `R=6,W=1.5`, 504 local edges near the origin were weakened from transport weight `1` to `0.25`. A deliberately **unitary and exactly reversible** edge update used

`U_e(θ)=exp[-iθ (|u⟩−|v⟩)(⟨u|−⟨v|)]`.

For a uniform probe amplitude every edge gate acts as the identity, regardless of how the local rates vary. After 20 complete ordered sweeps, uniform-state deviation was **exactly zero** in this run; 20 inverse sweeps recovered the initial state with **zero reported round-trip error**. This is a mathematically expected null, not surprising numerical evidence for or against gravity.

**Inference:** a passive localized change of symmetric transport conductances does not automatically cause a stationary probe to accelerate toward a persistent excitation. A true long-range response needs a dynamically specified source–transport coupling (or an explicitly derived state-dependent entropy measure); none has been obtained merely from reversible local gates. The Poisson test instead inserts a source `δ_origin`, so its positive Green-kernel result is a **necessary kinematic compatibility check**, not a derived gravitational interaction.

### Next discriminating test

Construct a conservative, time-reversible *joint* excitation–field model whose field coupling, sign, and relation to inertial energy are **derived or separately constrained**. Test a source/probe swap, source-magnitude linearity, probe-mass independence, reversibility, causal propagation, and finite-size/refinement behavior. A scalar mediator with an assumed energy-density coupling can serve as a benchmark, but would reproduce an ordinary attractive scalar field rather than explain why gravity emerges. Keeping that control separate prevents an inserted potential from being mistaken for a geometric discovery.

### Exploratory first-encounter multiplicity: a conditional long-range preference

There is a distinct **history-counting** candidate that uses no inserted pair potential. For a *reversible random-walk reference graph* (the graph Laplacian is symmetric), consider the entire path from a starting vertex until it reaches either the source vertex or the outer Dirichlet boundary. Let `h(u)` be the probability the path first reaches the source. It obeys `Lh=0` away from the source, with `h(source)=1` and `h(outer)=0`. For exactly the same finite graph,

`h(u)=G(u,source)/G(source,source)`

holds, where `G` is the positive Dirichlet Green function already solved above. This follows from the discrete harmonic boundary-value problem; it is **not** an independently fitted interaction.

For an explicitly **assumed** persistent excitation with `m≥1` compatible terminal hidden outcomes *if* the probe path visits it, versus one outcome if it does not, the weighted path partition is

`Z_m(u)=1+(m−1)h(u)`, and the conditional effective potential is `U_m(u)=−ln Z_m(u)`.

Because `h(r)∼c/r` in the graph's intermediate-distance regime, `U_m(r)≈−(m−1)c/r` when `h` is small, with an **inward** effective radial gradient proportional to `1/r²`. This is a consequence of transient first-passage statistics on approximately three-dimensional graphs, **not** unique evidence for φ geometry or physical gravity.

Numerically at physical cutoff `R=8` for `m=2`, the mean of `r² dU/dr` over midpoints `2.5≤r≤5.3` is:

| Perpendicular window W | Coefficient from `A/G(origin)` | Measured `⟨r² dU/dr⟩` | Relative radial scatter |
| ---: | ---: | ---: | ---: |
| 1.25 | 0.16214 | 0.15948 | 8.57% |
| 1.50 | 0.09136 | 0.09293 | 5.24% |
| 1.75 | 0.05384 | 0.05299 | 5.88% |

At `W=1.5`, varying the assumed local outcome count gives

| Local outcomes m | Measured `⟨r² dU/dr⟩` |
| ---: | ---: |
| 1 | 0 |
| 2 | 0.09293 |
| 3 | 0.18384 |
| 4 | 0.27279 |

The near-linearity in `m−1` holds because the tested hitting probabilities are small at those distances. The overall coupling also depends strongly on window size; no universal Newton coefficient is found.

**Most important caveat:** selecting `m` available outcomes upon first encounter is an extra *statistical rule*, and its attractive sign is not forced. A source that instead excludes paths would favor repulsion. The first-encounter/escape classification is not yet implemented as a closed **reversible joint source–probe evolution**. An invertible microscopic map cannot create `m` new microstates from one; any extra internal labels must exist in the source/probe state space and be exchanged with other degrees of freedom while preserving total information. Before interpreting this conditional entropy gradient as a force, the outcome multiplicity must be derived from a bijective joint-history rule, its source register accounted for, and actual probe trajectories measured. The stationary-uniform unitary null above still applies and has **not** been contradicted.

## 2026-12-01 · Strict reversible encounter and local hidden-fiber tests

Reproducers:

- `node phi-transport-reversible-encounter.mjs` — an **exact 720-route enumeration** on a six-coordinate elementary cube, with an invertible source-register collision gate and exhaustive inverse checks.
- `node phi-transport-gravity-fiber.mjs` — **genuine extra local states** attached to a source on the accepted `Z6 → R3` φ graph (`R=4`, `W=1.5`; **3,981 original sites**, **13,548 edges**), plus first-hit and explicitly reversible coherent transport controls.

### A: Can extra first-encounter outcomes arise from reversible collision?

The six-coordinate cube has `6!=720` shortest ordered edge paths from `000000` to `111111`. An interior source `000111` at depth three lies on exactly `3!3!=36` paths, so its uniform-route hit probability is `p=.05`. This is an algebraic Q6-cell control; it does **not** claim that all 64 vertices survive the laboratory perpendicular acceptance window `W=1.5`.

The collision maps `(route, source-register)` to a uniquely invertible pair. When a route hits, the register advances by one modulo `m`, and two *subsequent* route channels swap when the old register is even. The full inverse retrieves the old register and original route. The collision really scatters routes and records source contact, but assumes no stochastic branching, erasure, or postselection.

| Source-register states `m` | Naive hit-only count `720+36(m−1)` | Naive weighted hit probability | Genuine joint states `720m` | Actual hit probability after reversible gate |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 720 | 5.000% | 720 | 5.000% |
| 2 | 756 | 9.524% | 1,440 | 5.000% |
| 3 | 792 | 13.636% | 2,160 | 5.000% |
| 4 | 828 | 17.391% | 2,880 | 5.000% |
| 8 | 972 | 29.630% | 5,760 | 5.000% |

All `720m` inputs for each test map bijectively to distinct outputs and **every inverse was checked exactly**. Even with the source register prepared in a single state `s=0`, there are just **720** outcomes and **36** hits: the collision cannot produce `36(m−1)` extra histories. With a uniform source register, conditioning on any single *final* register value likewise gives 5% encounters. If the source begins prepared at `s=0` and `m≥2`, reading `s_final=1` isolates encounters; this is **postselection**, not unconditional attraction. The source register can retain `H₂(.05)=0.286397` bits of route/encounter information with no change in route probability.

**General obstruction:** any bijection of a complete finite `probe × source` state space preserves the uniform measure. If the source has `m` internal states before contact, *missed* paths carry those same `m` possibilities. Counting `m` for hit paths but only one for misses is an **extra preparation, admissibility, or boundary rule**, not an automatic consequence of reversible contact. This does not exclude forces in nonuniform ensembles, source-coupled energies, nonequilibrium settings, or constrained higher-dimensional geometry; it rules out the naive multiplier alone.

### B: What if the source's hidden local states actually exist?

Attach `m−1` literal leaf states to the original φ graph's source, which has degree `d=12`. Each undirected edge has symmetric transport. The uniform **microscopic** equilibrium measure is invariant under the symmetric continuous-time random-walk generator. When projected back to physical position, the source location has `m` microstates while any ordinary vertex has one; hence the projected equilibrium source-to-neighbor occupancy ratio is exactly `m:1`, and the local entropic contact depth is `−ln m`. **This is a contact enhancement, not a radial `−C/r` potential.**

The new leaves cannot be reached *before* visiting the source, so first-hit paths from outside are **pathwise unchanged for any `m`**. For an outer stopping radius of 3 and 20,000 sampled original-graph paths from three representative start radii `r≈1.026,1.842,2.575`, observed hit fractions were `4.420%,2.405%,0.740%`. These are one-vertex Monte Carlo controls, not shell-averaged fits. Only the **post-encounter residence time** changes: each excursion from the source to a leaf and back consumes two steps, giving exact mean escape hops `1+2(m−1)/12`.

| Local source states `m` | Equilibrium projected source/neighbor density | Expected hops to depart source neighborhood |
| ---: | ---: | ---: |
| 1 | 1 | 1.0000 |
| 2 | 2 | 1.1667 |
| 4 | 4 | 1.5000 |
| 8 | 8 | 2.1667 |

This **is** a constructive topological effect: the extra states genuinely increase local source residence and projected bound-state occupancy without duplication or erasure. A symmetric Markov generator satisfies stochastic detailed balance; independently, a symmetric Laplacian supports *unitary* dynamics. We explicitly propagated edge gates `exp[−iθ(|u⟩−|v⟩)(⟨u|−⟨v|)]` across every original and attached edge and exactly reversed their order. In twelve 30-sweep tests (three single-site initial states times `m=1,2,4,8`), wavefunction-norm errors were `<1.5×10⁻¹⁴` and maximum round-trip state errors `<1.3×10⁻¹⁴`.

The finite-time coherent response is **not a reliable inward pull**. From starting projected radius `1.02605`, the final mean radius after 30 sweeps is `1.719924` for `m=1` and `1.723099` for `m=8`: slightly *farther out*. Other initial states show different source-occupation responses; no universal inverse-square acceleration is seen. One finite duration cannot exclude resonances or longer-time localization.

**Result and next direction.** Genuine reversible hidden multiplicity can cause *encounter memory*, *post-contact scattering*, and *local residence*, but no automatic change in pre-encounter first-passage probability or long-range attraction. The preceding statistical `−ln[1+(m−1)h]` formula remains a **conditioned ensemble** rather than a derived force. The next non-arbitrary candidate should propagate a source-created internal/geometry disturbance through the accepted φ graph *as a dynamical state variable*, with a conserved reversible coupling and sign fixed before observing any drift. Compare to an ordinary scalar-mediated control; then audit source/probe exchange, large-distance scaling, window/refinement robustness, and whether gravitational and inertial couplings genuinely coincide. Until those checks pass, a finite hidden lens is a focusing mechanism, not a gravity derivation.

## 2026-12-01 · Four-force norm and the missing φ-fiber rank

Reproducer: `python phi-transport-force-norm.py` (NumPy). A proposed **single norm for the four interactions** is separated into three distinct assertions: (1) shared causal speed bound, (2) a nondegenerate algebraic force-fiber metric, and (3) an experimentally invariant magnitude of four *running interaction strengths*. These statements do **not** imply one another.

### 1. The φ lattice has an exact full-dimensional transport norm

Use the laboratory's original six normalized physical projection vectors, the columns of `P∥`:

`(0,1,φ), (0,1,−φ), (1,φ,0), (1,−φ,0), (φ,0,1), (φ,0,−1)` divided by `sqrt[2(1+φ²)]`.

`P∥P∥ᵀ=I₃`, and the complementary hidden projector is `Q⊥=I₆−P∥ᵀP∥`. For any real six-coordinate displacement `z`, `|P∥z|²+zᵀQ⊥z=|z|²` exactly. Each primitive six-coordinate unit edge has **physical projected length `1/√2` and perpendicular length `1/√2`**; this was checked numerically for all six edges to floating-point accuracy.

With a newly postulated *single microscopic causal clock* `τ`, the formal cone could be `c_*²dτ²−|dx∥|²−|dx⊥|²=0`, with `c_*Δτ=1` per primitive unit edge. This gives a universal **kinematic upper bound** on projected transport distance per microstep if *every* force sector shares the same strictly local nearest-edge update. It does **not** derive a physical conversion from lattice time to seconds, Lorentz invariance, equal dynamical wave speeds across force sectors, or an additional physical velocity constant. Standard relativistic field theory already imposes the ordinary causal bound `c` on signals from all sectors; massive mediators can have subluminal group velocity.

### 2. A four-channel hidden norm is rank-deficient—and admits a one-channel completion

Temporarily map four unlabeled interaction coordinates `f=(f₀,f₁,f₂,f₃)` to primitive six-coordinate axes `e₀,…,e₃`, via `U=[e₀ e₁ e₂ e₃]`. Define their hidden quadratic norm as `|f|²⊥=fᵀK⊥f`, where `K⊥=UᵀQ⊥U`. **This assignment is an illustrative hypothesis, NOT an identification of actual gravity/U1/SU2/SU3 generators with those directions.**

The resulting Gram matrix has diagonal entries `1/2`, off-diagonal entries `±1/(2√5)`, and exact eigenvalues

`{0, (1−1/√5)/2, (1+1/√5)/2, 1} ≈ {0,0.2763932023,0.7236067977,1}`.

The unique null direction of this particular four-axis selection is proportional to

`n=(1,1,φ,−φ)`, with `K⊥n=0` (numerical residual `1.76×10⁻¹⁶` for the unit vector).

Thus four linearly independent interaction coordinates **cannot** be represented by a nondegenerate norm using *only three perpendicular dimensions*. The rank deficiency is pure linear algebra, not yet a physical relation among the forces. This particular null vector lies in the real physical projection subspace; because it involves irrational `φ`, it is **not** an integer-lattice closed cycle.

There is a canonical **minimal rank-one metric completion** once that particular assignment is chosen:

`K_λ = K⊥ + λ n̂ n̂ᵀ`, where `n̂=n/|n|` and `λ>0`.

For `λ=1`, its eigenvalues are `{0.2763932023,0.7236067977,1,1}`: positive definite. The direction of the missing channel is determined algebraically, **but its scale `λ`, dynamics, conserved current, force identification, and interpretation are not**. One *possible* eight-dimensional bookkeeping space is three observable spatial dimensions + three original hidden dimensions + one additional internal channel + one causal clock (`3+3+1+1=8`). This is dimension counting compatible with an eight-coordinate proposal, **not** an E8 root-lattice embedding or a deduction of spacetime signature: E8's canonical root inner product is positive definite, whereas a causal metric must include a negative time direction.

### 3. The observed running couplings fail the naive constant force-norm hypothesis

A direct, deliberately limited physical control uses dimensionless strength amplitudes `f(μ)=(√α₁(μ),√α₂(μ),√α₃(μ), μ/M_P)`. Here `α₁=(5/3)α_Y` is GUT-normalized hypercharge, `α₂` is weak SU(2), `α₃` is strong SU(3), and `α_G(μ)=(μ/M_P)²` is a **chosen** dimensionless gravitational comparator for processes with characteristic energy `μ`. Gravity is not a fourth Yang–Mills factor, and this `α_G` is not a measured running gravitational gauge coupling.

The one-loop Standard Model extrapolation uses `dαᵢ⁻¹/dlnμ=−bᵢ/(2π)` with `b=(41/10,−19/6,−7)`, baseline `α_EM(MZ)⁻¹=127.95`, `sin²θW(MZ)=.23122`, `α₃(MZ)=.118`, `MZ=91.1876 GeV`, and `MP=1.22089×10¹⁹ GeV`. These approximate inputs and one-loop evolution **omit precision matching, particle thresholds, and new physics**; the extreme-energy entries are extrapolations rather than measurements. See the Particle Data Group [grand-unification review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-guts.pdf) and [electroweak review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf).

| Scale μ (GeV) | α₁ | α₂ | α₃ | α_G | Completed φ-norm squared `fᵀK₁f` |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 91.1876 | .01694 | .03380 | .11800 | 5.58×10⁻³⁵ | **.15140** |
| 10⁶ | .01889 | .02918 | .05308 | 6.71×10⁻²⁷ | **.09341** |
| 10¹² | .02276 | .02425 | .02921 | 6.71×10⁻¹⁵ | **.07218** |
| 10¹⁸ | .02864 | .02075 | .02015 | .006709 | **.06909** |

The completed φ-norm with fixed `λ=1` is **not constant**: its squared value falls by about 54% from the Z mass to `10¹⁸ GeV`, with an intervening minimum of `.06824` at `10¹⁵ GeV`. The raw Euclidean sum of dimensionless α strengths also varies: `.16874` at the Z mass, `.07625` at `10¹⁸ GeV`. All 24 arbitrary permutations of the four strength labels across the chosen lattice axes were tested: even the *most nearly constant* completed norm has a maximum-minus-minimum range equal to **84% of its mean** across the seven test scales. No exact force-strength invariant appears in this ansatz. This does **not** disprove all nonquadratic, scale-dependent, or dynamical constraints; it rejects one particularly simple fixed positive metric.

For comparison, the three approximate one-loop pairwise gauge-coupling crossing scales are distinct: `α₁=α₂` at `1.03×10¹³ GeV`, `α₁=α₃` at `2.43×10¹⁴ GeV`, and `α₂=α₃` at `9.71×10¹⁶ GeV`, reproducing the known **incomplete Standard Model gauge unification** in this simple extrapolation.

### 4. Distinguish speed from maximum force magnitude

There is an existing but **conjectural and contested** analogue of a universal magnitude bound: Gibbons's [maximum-tension proposal](https://arxiv.org/abs/hep-th/0210109) `F_max=c⁴/(4G)` in a class of classical general-relativistic contexts. It concerns **force/tension magnitude**, not propagation speed. Ordinary Lorentz and Yang–Mills forces are not a scalar four-vector with a unique invariant norm; their charges, fields, running couplings, and representations differ. One should not simply divide four different forces by `F_max` and call the resulting sum an invariant.

**Discriminating next test:** Take the proposed new fourth *internal* channel as an actual dynamical field or retained local coordinate rather than a fitted rank-one matrix term. Construct a fixed, local, invertible update with a common characteristic cone, then test whether the *same action/transport rule* produces (i) all four source response channels, (ii) a conserved positive norm or appropriate indefinite invariant, and (iii) a noninserted mutual coupling. The current φ geometry predicts a rank deficit and exact primitive-edge norm split; it **does not yet determine the four fundamental forces**.

## 2026-12-01 · Actual fourth internal coordinate: reversible Z4 channel transport

Reproducer: `node phi-transport-chi4.mjs`. This directly tests the preceding proposal by constructing an **actual extra cyclic spatial coordinate** `χ∈Z₄` attached to every accepted vertex of the φ lattice, rather than merely appending a metric term. Each state is an ordered pair `(n∈Z₆ accepted, χ∈{0,1,2,3})`. Time is the **ordered reversible microstep schedule**, not a simulated continuum time coordinate. The proposed `3 physical+3 hidden+1 χ+1 clock=8` is dimensional bookkeeping, not a demonstration of the E8 root system or Lorentz invariance.

### One law, four symmetry labels, one shared locality bound

Fourier states on the added χ circle are `|q⟩=(1/2)Σ_{χ=0}³ exp(2πiqχ/4)|χ⟩` for `q=0,1,2,3`. All four use the *identical* φ-graph hopping gates `exp[−iθ(|u⟩−|v⟩)(⟨u|−⟨v|)]` on every edge, with `θ=.055`; there is **one** cyclic χ transport `χ→χ+1 (mod 4)` per sweep, no mode-specific hopping rate or hand-assigned continuum force constant. The underlying φ network uses the same 12 disjoint matching layers as previous tests. Spatial gates act identically on all χ states, and the uniform cyclic shift diagonalizes in the four Fourier characters. Therefore **with no source defect, their projected spatial dynamics are exactly identical** (up to a global phase), not merely approximately matched.

The full state norm `Σ_{n,χ}|ψ(n,χ)|²=1` is conserved under every local gate. Each physical step is one six-coordinate unit edge with physical and perpendicular projected lengths `1/√2` each; each χ shift is one unit edge of the χ cycle. Thus there is a shared bound of **one full 7-dimensional graph edge per elementary local layer**. One sweep includes **12 spatial matching layers plus one global χ step**, plus potentially one source-local step, so it cannot be equated with one microscopic edge tick. This exact locality statement does **not** establish physical light speed, a Lorentz invariant dispersion, or a common *measured* propagation velocity.

**Representation limitation:** Z₄ has four distinct complex Fourier characters but is an **abelian** group, with only one-dimensional complex irreducible representations. Its *real* internal Laplacian has only three distinct spectral eigenvalues `{0,2,2,4}` (the `q=1,3` modes are degenerate). This cannot directly implement the non-Abelian gauge structure of the weak SU(2) and strong SU(3) interactions, let alone gravity. Four geometric mode labels are not four derived physical forces.

### Two imposed source geometries; one exact inverse

We use a **pinned source at the original φ lattice's origin**. It is an imposed persistent geometric defect, not yet a dynamical mass/charge excitation. Compare three source conditions:

1. **None:** no change to χ transport, exact shared spatial dynamics for all `q`.
2. **Cyclic source holonomy:** one *additional* `χ→χ+1` shift at the source each sweep. Fourier sectors remain unmixed, but each gets a distinct local phase `exp(±iπq/2)` on encounter. This is mathematically an inserted *discrete local phase defect*, not a gravitational potential derived without interaction assumptions.
3. **Source transposition:** swap `χ=0` and `χ=1` at the source each sweep. This discrete permutation **does not commute** with χ translation; therefore it can scatter a prepared Fourier mode into other modes, with no adjusted force-specific constants. The source swap is nevertheless an *assumed rule*, not entailed by φ geometry.

Every χ shift, transposition, and complex two-site gate is independently invertible. Our reverse sweep applies the inverse defect, inverse global χ translation, and inverse φ edges in exactly the opposite order. Across all reported runs, the complex-amplitude norm error is at most approximately `1.4×10⁻¹⁴` and the maximum state-recovery error is `<9×10⁻¹⁵`. Fourier-sector populations sum to one to floating precision.

### What happens to a probe?

Prepare a normalized single-site wavepacket at projected radius `r≈1.02605` in one Fourier sector; evolve 40 identical sweeps. With the larger network `R=8,W=1.5` (30,741 physical sites and 122,964 total states), the reference `q=0` mean projected radius is `1.97162718`. Under a **source χ transposition**, `q=3` instead gives a mean radius smaller by `−0.00065885` model distance units. Moving the boundary inward to `R=6` gives `−0.00066357`; at `R=4`, `−0.00124421`. The response survives the `R=6→8` *finite-volume* control, although this is not a true lattice-spacing refinement.

At `R=6,W=1.5`, with 40 sweeps and the same start site, the source transposition produces:

| Fourier mode | Change in mean projected radius vs free | Change in probability at source | Final weight retained in original mode |
| ---: | ---: | ---: | ---: |
| `q=0` | exactly `0` | exactly `0` | ~100% |
| `q=1` | `+0.00371185` | `−0.00028645` | `99.99850%` |
| `q=2` | `+0.00384210` | `−0.00029963` | `99.99940%` |
| `q=3` | **`−0.00066357`** | **`+0.00146336`** | `99.92844%` |

**Sign convention:** `−` centroid change is a smaller radial extent relative to an identically prepared *free* packet, not proof of acceleration or an attractive conservative force. The `q=3` source occupancy is enhanced, while `q=1,2` are suppressed at this time. Crucially `q=0`, the uniform χ character, is **exactly blind** to any local permutation of χ: the source gate acts as the identity on its internal state. Consequently this minimal four-channel model *cannot* yield universal gravitational attraction affecting every sector.

The observation is duration-sensitive. At `R=6`, for the same `q=3` transposition compared to free evolution:

| Sweeps | Radial centroid difference |
| ---: | ---: |
| 10 | `+0.00089629` |
| 20 | `+0.00085368` |
| 30 | `+0.00107381` |
| 40 | `−0.00066357` |
| 60 | `−0.00362466` |
| 80 | `−0.00730229` |

The **sign reverses with observation time**: this is consistent with coherent scattering/interference, and a single inward-looking snapshot must not be identified with a static inverse-square force. At a larger cutoff `R=8` after 80 sweeps the same `q=3` difference is `−0.00741428` (so this later inward-looking difference is not solely a finite-domain boundary effect), while `q=1` gives **outward** `+0.00246270`. These opposite sector responses make the system a promising *charge-selective transport-scattering toy*, not an acceptable universal-gravity result.

### Verdict and what a more complete model would require

**Positive mathematics:** An extra single cyclic coordinate generates **four exact complex symmetry sectors** under one update law; all preserve a common microscopic norm and common finite graph-locality bound. A single *discrete* source permutation can generate distinct outward/inward-looking finite-time responses and weak inter-sector conversion, entirely reversibly, with no separately tuned continuous coupling for each sector.

**Negative physics:** Nothing identifies these Z₄ Fourier labels with actual gravitational, electromagnetic, weak or strong interactions; Z₄ cannot supply non-Abelian gauge representations; the source remains a hand-imposed static defect; the apparent inward response is not monotonic in time or universal across sectors. The process does not recover Newtonian gravity, Coulomb's sign rules, gravitational/inertial equivalence, or a physical speed `c`.

**Next strict direction:** replace the imposed origin permutation with a **conserved dynamical source coordinate** and a local χ connection whose link holonomy/curvature is determined by the source's state. Verify that a pure-gauge rephasing cannot produce a fake observable interaction; calculate actual plaquette holonomies on the φ graph. Then check whether a non-Abelian fiber representation (potentially tied to a specified E8 subgroup action) can give independently compelled sector transformations. Keep the source/probe mutual backreaction, exact inverses, and fixed transport norm explicit from the start.

## 2026-12-01 · Two-level 16-bit multilattice: Hamming multi-locality and a conserved gauge norm

Reproducers:

- `node phi-transport-multilattice-gauge.mjs` — complete 16-bit binary graph, dynamical **finite Z₄ link connection**, exactly conserved discrete Gauss charges, gauge covariance, invertible updates, and **coin-directed mobile charge endpoints**.
- `node phi-transport-multilattice-maxwell.mjs` — complete 16-bit binary graph, **continuous real gauge connection** with reversible local kick/drift and an **exact positive gauge-invariant modified field norm**, verified numerically.

**Identity warning:** `Q₈×Q₈`, the Cartesian product of two eight-dimensional binary hypercubes, has `2¹⁶=65,536` *bit addresses*. It is **not** a direct construction of the E8 root lattice, its 240 roots, or a doubled E8 cut/project quasicrystal. This experiment isolates Chris's hierarchical Hamming-traversal proposal before assigning physically justified E8/φ geometry. The distinction matters for every attempted group-theoretic interpretation.

### Multi-locality is a *vector*, not just a Hamming scalar

For `x=(a,b)` and `y=(a′,b′)` with `a,b∈{0,1}⁸`, define

`d_multi(x,y)=(popcount(a XOR a′),popcount(b XOR b′))=(d_A,d_B)`.

The ordinary 16-bit Hamming distance is `d₁=d_A+d_B`. If a single physical update flips **only one bit anywhere**, its shortest path time is `d₁`. If instead an explicit *synchronous two-level clock* permits flipping at most one A bit and at most one B bit **during the same macro-tick**, while allowing idles, the shortest time is the `L∞`-type word metric `d_sync=max(d_A,d_B)`. The two metrics describe **different adjacency/update laws**; neither follows solely from the address representation.

| End-to-end 8+8-bit difference | Full Hamming distance | Sequential minimum steps | Synchronous minimum macro-ticks | Shortest synchronous route schedules |
| --- | ---: | ---: | ---: | ---: |
| `(8,0)` | 8 | 8 | 8 | `8! = 40,320` |
| `(4,4)` | 8 | 8 | **4** | `4!·4! = 576` |

The count of shortest *sequential* labeled routes is `8!=40,320` for both endpoints. For a synchronous clock with `T=max(d_A,d_B)` the number of choices of nonredundant bit-flip sequences, including placement of idle ticks, is `(T choose d_A)d_A! (T choose d_B)d_B!`. This is a combinatorial history count, **not** an increase in microscopic state count under reversible evolution; the selected local coin/route must itself be recorded.

### Full cross-level face structure

The 16-bit hypercube has `16·2¹⁵=524,288` undirected edges and `(16 choose 2)·2¹⁴=1,966,080` square faces. Classify each face by which bit directions it joins:

| Face family | Pairs of bit directions | Actual square faces | Share |
| --- | ---: | ---: | ---: |
| A–A | `28` | `458,752` | 23.3% |
| B–B | `28` | `458,752` | 23.3% |
| **A–B** | **`64`** | **`1,048,576`** | **53.3%** |

The **mixed squares** create a nontrivial place for transport or gauge curvature to couple the two level-specific localities. If all squares share exactly the same symmetric rule, however, the entire 16-bit hypercube still has bit-permutation symmetry: a relabeling of bit axes can map the `(8,0)` case to `(4,4)`. The decomposition only becomes physical when a justified rule breaks or constrains that symmetry (for example a specific level clock or cross-level connection).

### First connection test: finite Z₄ gauge dynamics and conserved Gauss charges

Store a four-valued link connection `A_e∈Z₄` and oriented electric flux `E_e∈Z₄` on each of the 524,288 edges. The plaquette curvature on every square is the oriented sum `F_f=A_{e0}+A_{e1}−A_{e2}−A_{e3} (mod 4)`. A gauge transformation adds the discrete gradient of a vertex phase; it changes **no plaquette flux**. Apply a local, reversible plaquette kick of electric flux using the odd integer function `f(F)=sin(πF/2)∈{−1,0,1}`, followed by a link drift `A←A+E (mod 4)`. The inverse subtracts the drift and reverses the kicks in reverse order. The curl kicks change electric flux only along closed oriented face boundaries, therefore **Gauss divergence remains exactly unchanged**, by `boundary∘boundary=0`.

Initial electric strings of unit flux between two specified endpoints create *conserved* source and sink charges: `div E = +1 at source, −1 at sink (mod 4)`. We tested both a string with `(d_A,d_B)=(8,0)` and one with `(4,4)`. Both have *identical 16-bit Hamming distance*. With **cross-level plaquette feedback disabled** (mixed flux can still be measured, but does not drive updates), the two cases give different numbers of active electric links after 3 updates: **282 vs 1,008**. With **all mixed faces enabled**, both give **1,370 active electric links**. This equality is the expected full-hypercube bit-permutation control, not unification. All four cases pass **exact modular inverse** and **Gauss conservation**. An independently applied nontrivial Z₄ gauge transformation also remains exactly gauge-related throughout three subsequent field updates.

We also **move both charged endpoints** using explicitly recorded, local bit-flip coins: from initial `(d_A,d_B)=(4,4)`, moving the sink once in each level gives `(5,5)`, and moving the source once in each level gives `(6,6)`. Each endpoint hop updates the electric flux on precisely the traversed link so Gauss law follows the moving charge. Interleaved field evolution, all moves, and the full inverse reconstruct **every link, both charge addresses and the original state exactly**. This is genuinely reversible charge transport; the coin directions are *chosen inputs*, not yet forces derived from field energy or acceleration. The model does **not** account for the kinetic energy of moving charges.

**Important failure:** this modular kick/drift is invertible and gauge-covariant, but an obvious positive action proxy (sum of squared modular electric fields plus plaquette action `1−cos(πF/2)`) is **not conserved**. For example the fully coupled cases start at proxy value `8` and reach `22,844` after 3 steps. Reversibility **cannot** be substituted for a conserved physical norm.

### Stronger real-valued test: a genuinely conserved quadratic field norm

On the *same full 16-bit multilattice*, let `A∈R^E` denote an oriented edge connection, `E∈R^E` its conjugate electric field, and let `C` be the oriented **face–edge incidence / discrete curl matrix**, so physical curvature is `F=C A`. Select either the full face set (A–A, B–B, A–B) or the intra-level face subset only. Put `K=CᵀC` for that chosen face set and take one shared `h=1/8` (no per-level or per-sector couplings). The reversible local update is

`E′ = E − h K A`, then `A′ = A + h E′`.

The inverse is `A = A′−h E′`, then `E = E′+h K A`. Each term in `K A` is computed from **oriented square-face curvatures touching that link**; no pairwise gravitational/Coulomb potential is inserted. Because `div∘Cᵀ=0`, the discrete Gauss law `div E=ρ` is conserved for any prepared static source charge ρ. Because `C grad θ=0`, all dynamics are gauge covariant under `A→A+grad θ`, and the curvature is automatically a curl of a globally defined connection (so it satisfies the corresponding Bianchi identities).

The key calculation is an *exact* invariant of this kick-then-drift symplectic map:

`I(A,E) = ||E||² + ||C A||² − h ⟨C E,C A⟩`.

It is gauge invariant and remains equal to its initial value under **every** full update, not only in expectation. More strongly, writing `K=CᵀC`, one can complete the square:

`I = ||E−(h/2) K A||² + ⟨A,K(I−h²K/4)A⟩`.

The conservative operator-norm bound `||K||≤4(16−1)=60` and `h=1/8` give `h²||K||≤.9375<4`, guaranteeing this quadratic form is **positive on gauge-equivalence classes** (pure gauge A with zero E has zero norm, as it should). This is a discrete, positive **shadow energy**: it depends on the chosen update step and should not be mistaken for an experimentally identified total force magnitude.

We ran **12 forward steps and 12 exact inverse steps** for each of the two source/sink placements and each of the two mixed-face settings. Initial norm was `I=8` for every case, reflecting the eight unit-flux initial string links. Across all runs:

| Quantity | Maximum numerical error |
| --- | ---: |
| Positive invariant `I` across all 12 steps | `2.54×10⁻¹¹` |
| Conserved Gauss charge residual | `4.44×10⁻¹⁶` |
| Full reversal of all real edge `A,E` states | `2.22×10⁻¹⁶` |
| Gauge covariance for an independent vertex rephasing | `0` at reported machine precision |

At step 12, count edges with `|E_e|>10⁻⁹`:

| Source–sink Hamming pair | Without mixed-face feedback | With all mixed-face feedback |
| --- | ---: | ---: |
| `(8,0)` | **1,024** | **397,888** |
| `(4,4)` | **8,192** | **397,888** |

In the fully coupled case the *total* response for equal 16-bit Hamming distance is identical under permutations of the bit axes, even though the level-wise distributions differ. For `(8,0)` the full response divides into **237,120 A-level** and **160,768 B-level** active electric edges; for `(4,4)` it divides **198,944 + 198,944**. When mixed faces are *omitted from the kick*, the two source configurations remain distinguished by their vector Hamming locality. Thus the actual cross-level curvature terms—and not merely the existence of two word boundaries—determine whether hierarchical locality affects dynamics.

### Verdict and next decisive test

**Positive, fully audited result:** We have a 65,536-vertex two-level binary network with a **local, exactly invertible, gauge-covariant connection update** that conserves (i) source charge / Gauss divergence and (ii) a **positive quadratic gauge-invariant field norm**. The 64 A–B face types provide a concrete, testable mechanism for coupling two 8-bit localities. The model is not an E8 root lattice, and its invariant is a discrete shadow Hamiltonian for **one Abelian gauge field**, not the norm of four actual fundamental forces.

**Unresolved physical hurdles:** The real-valued norm test uses *pinned* charges; the separate mobile-charge test lacks field-driven motion and kinetic-energy exchange. The chosen equal face curvature coefficient and update clock are not derived from E8/φ/triality; there is no measured light speed, no derived Coulomb sign, no gravitational universality, no non-Abelian sector structure, and no source–probe self-consistent acceleration. To distinguish a physical two-level structure from arbitrary word labels, the **level split and the mixed-face connection must follow from an independently specified lattice embedding or symmetry**, not a decision to delete 64 face families after the fact.

**Next:** construct the actual lattice embedding of each eight-bit word into a justified E8-derived or φ-cut-and-project address, transport its face incidence/gauge connection through projection, then add **two mutually mobile charged excitations with exactly conserved total field-plus-matter energy**. Test whether the multi-locality metric `max(d_A,d_B)` or an anisotropic weight is generated by the *reversible schedule itself*, rather than imposed, and whether any sector-dependent force law survives physical refinement, source/probe swapping, and charge conjugation. The present result is a rigorous algebraic building block, **not a gravity derivation**.

## 2026-12-01 · Actual E8 embedding test: Hamming shortcuts, triangular curvature, preserved norm

Reproducers:

- `node phi-transport-e8-hamming.mjs` — **exact integer-root construction** of E8, an 8-bit simple-root coefficient cell, exhaustive geometric adjacency and shortest-path enumeration, and the two-level E8⊕E8 product combinatorics.
- `node phi-transport-e8-gauge-patch.mjs` — transport the previous *gauge-invariant, positive conserved shadow norm* to a two-level **E8-root-neighbor-derived** graph using its actual triangular cycles and mixed squares. Every forward/inverse gate and Gauss source is audited.

Context for canonical E8 roots and icosahedral/H4 links: [Knapp, *Lie Groups Beyond an Introduction*, exceptional root systems](https://www.math.stonybrook.edu/~aknapp/download/Beyond2-clickable.pdf) and [Dechant, *The Birth of E8 out of the Spinors of the Icosahedron*](https://arxiv.org/abs/1602.05985). Our numerical results below are independently reproduced from explicit coordinates, not assumed from those references.

### A genuine, independently verified E8 lattice basis for the eight bits

Choose eight **simple roots** `α₀,…,α₇∈R⁸` forming the E8 Dynkin diagram. The first two (in one valid ordering) are `α₀=(1,−1,−1,−1,−1,−1,−1,1)/2` and `α₁=(1,1,0,0,0,0,0,0)`; the remaining six are the explicit coordinate differences listed in the script. The squared norm of each is 2. The integral Gram matrix has diagonal 2, off-diagonal −1 exactly on the seven E8 Dynkin edges, and **determinant 1** (numerical `1.0000000000000004`). We independently enumerated the canonical **112 integer + 128 half-integer = 240** E8 root vectors and confirmed every selected simple root lies in that set.

Embed an eight-bit word `b=(b₀,…,b₇)` as the **E8 lattice point** `x(b)=Σᵢ bᵢαᵢ`. This injectively maps all 256 words to distinct points of E8. **This is a 256-point coefficient cube *inside* the E8 root lattice, not a full E8 lattice or a set of 256 E8 roots.** Each source bit flip moves by a simple root and is therefore one E8 nearest-root step, but E8 supplies **additional valid nearest-root steps that flip multiple bits simultaneously.** The 256-point induced root graph does *not* have the full E8 neighbor coordination 240 because most root neighbors lie outside this finite coefficient cube.

For any subset `S` of the eight Dynkin nodes, with coefficients all +1 (or all −1), the squared displacement is `|Σ_{i∈S}αᵢ|²=2|S|−2·(# Dynkin edges internal to S)`. Because the Dynkin graph is a tree, a **connected** nonempty subset has exactly `|S|−1` internal edges, yielding **squared norm 2**: the *entire connected set of bit flips is a single genuine E8 root jump*. For this coefficient cell, the converse also holds: disconnected supports or mixed signs cannot give a norm-two difference. The code verifies this criterion exhaustively against explicit E8 coordinates and the independently generated 240-root set.

| Number of changed bits in one E8 root edge | E8 root-neighbor edges within the 256-point cell |
| ---: | ---: |
| 1 | 1,024 |
| 2 | 448 |
| 3 | 224 |
| 4 | 112 |
| 5 | 48 |
| 6 | 20 |
| 7 | 6 |
| 8 | **1** |
| **Total** | **1,883** |

Compared with the 1,024 edges of an ordinary Q8 bit-flip graph, there are **859 additional genuine E8 root-neighbor shortcuts**. Across all `256 choose 2 = 32,640` unordered vertex pairs, **20,634 (63.2169%)** have shorter paths under E8 root adjacency than under ordinary Hamming adjacency. Mean bitwise Hamming distance is `4.015686`; mean induced-root graph distance is `2.979871`. The embedded finite graph has root-neighbor degree from 8 to 44, diameter 7, and **3,134 triangles**. These numbers are exactly reproduced by the script's independent graph and combinatorial connected-subtree checks.

The most extreme bit example: `00000000 → 11111111` has Hamming distance **8** but E8 root-graph distance **1**, because the sum of all eight simple roots has squared norm exactly **2**. Thus plain bitwise Hamming distance is **not** the geodesic distance of this legitimate E8 embedding. An attempted E8 theory that assumes “eight bit changes = eight elementary physical traversals” would be inconsistent with this root-neighbor adjacency.

### Two eight-bit words must carry E8 geodesic *multi-locality*

The direct-sum lattice E8⊕E8 provides a natural two-level 16-dimensional embedding `X(a,b)=(x(a),x(b))`. In the **root-metric** product, a genuine elementary root step lies entirely in *one factor*: `(α,0)` or `(0,β)` has squared length 2. A simultaneous two-factor step `(α,β)` has squared length **4**, and is **not** a root of E8⊕E8. Therefore a two-level clock that permits one root move in **each factor in one tick** introduces a faster *diagonal* move than the primitive E8⊕E8 root graph. If a shared causal speed bound is to be derived from Euclidean root length, that simultaneous step must take additional time (e.g., two primitive microsteps), or the clock/metric must be justified differently. `d_sync=max(d_A,d_B)` is **not automatic** in the E8 root norm.

The appropriate candidate multi-locality vector is now **`(d_E8(a,a′),d_E8(b,b′))`**, not just `(d_H8(a,a′),d_H8(b,b′))`. The two previous “same Hamming 8” examples become:

| Two-level endpoint | Hamming pair | Root-graph distance pair | Sequential root steps | Simultaneous root steps *if imposed* | Squared Euclidean E8⊕E8 displacement |
| --- | ---: | ---: | ---: | ---: | ---: |
| `(0xFF,0x00)` | `(8,0)` | **`(1,0)`** | **1** | 1 | **2** |
| `(0x0F,0x0F)` | `(4,4)` | **`(1,1)`** | **2** | 1 | **4** |

The prior unembedded Hamming model predicted synchronous times 8 versus 4; the genuine embedded root-neighbor graph instead gives 1 versus 1 under an *assumed* parallel clock, or 1 versus 2 under one-root-at-a-time traversal. This is a strict counterexample to interpreting the raw word-Hamming timing as an E8 physical speed. The **two-level distinction still exists**, but the correct transport measure and admissible tick schedule must be derived from the actual lattice root geometry.

The complete 256×256 coefficient product has 65,536 embedded points. With **all induced E8 root neighbors** rather than just bit flips, it has **964,096** undirected root edges (vs 524,288 bit edges). The two factors furnish **3,545,689 canonical mixed commuting squares** (the product of their 1,883 root-edge counts), versus 1,048,576 mixed squares in the original Q8×Q8 bit graph. Each factor also has 3,134 triangles, supplying `2·256·3134 = 1,604,608` intra-level triangular cycles in the product. There can be further intra-factor quadrilateral/other cycles; these figures are **not** a complete canonical E8 cell decomposition.

### Does the positive connection norm survive actual E8 triangular curvature?

For a directly runnable gauge test, we restrict **each** E8 factor to the 16 vertex masks that use its **first four simple-root coefficients** (genuine E8 lattice points and root edges, not arbitrary Euclidean unit axes). Each E8-derived factor patch has **16 vertices, 49 induced E8 root edges, and 46 triangular cycles**. Their Cartesian product has **256 vertices, 1,568 root edges, 1,472 within-factor triangles, and 2,401 mixed square faces**. We choose these two types of elementary 2-cells to form an explicit face–edge incidence `C`:

1. Three-edge oriented **E8 root triangles** in each factor;
2. Four-edge oriented **commuting E8×E8 root squares** joining factors.

For all faces, `boundary(face)=0` is checked **exactly**. This is a valid two-level cell complex built from actual E8 root edges; it is not yet *the* unique or complete E8 Delaunay/Voronoi face complex. Define the same real connection `A`, electric field `E`, `K=CᵀC`, and kick/drift `E′=E−hKA`, `A′=A+hE′`. At `h=.1` the script calculates a conservative `||K||` row-sum bound of **58**, so `h²||K||≤.58<4` guarantees positivity on gauge-equivalence classes. The exact same quadratic norm

`I = ||E||² + ||C A||² − h⟨C E,C A⟩`

is therefore analytically conserved, gauge invariant, and strictly positive modulo pure-gauge directions. The Gauss source charges `div E=+1 source, −1 sink` are untouched by curvature kicks. We tested three different charge-pair initial strings, both with and without mixed-square feedback, and **20 forward plus 20 inverse steps** in every case.

| Audit, all six runs | Worst numerical error |
| --- | ---: |
| Conserved positive quadratic norm | `2.80×10⁻¹⁴` |
| Gauss-law charge conservation | `1.11×10⁻¹⁵` |
| Full inverse recovery of all fields | `5.56×10⁻¹⁶` |

When a prepared electric string crosses just **one E8 root in factor A** (bit-mask `0000→1111`, **four bit changes** but one E8 root), the B-level field remains inactive under intra-level-only curvature feedback. With all mixed E8×E8 squares included, **588 B-level edges** carry non-negligible electric field after 20 steps (along with 784 A-level edges). This is a concrete dynamical *cross-level transport response* arising from E8-root-edge face incidence, with the same exactly conserved field norm. It is an ordinary Abelian gauge-field propagation effect, **not a derivation of a new gravitational or gauge interaction**.

### Outcome and necessary next refinement

**What passes:** Eight-bit coefficients can be embedded in a mathematically authentic E8 lattice basis; root adjacency creates a large, exactly enumerable network of multi-bit shortcuts; two-level traversal distances must then be specified by **per-factor E8 geodesics**. The previous positive conserved field norm extends to E8-root-neighbor-derived triangles plus mixed faces and retains exact reversible Gauss-preserving dynamics.

**What does not pass as physical unification:** The finite coefficient cubes have severe boundary/Weyl-symmetry artifacts; no verified E8→H4→H3/φ acceptance-window projection has yet been applied, and no relation to observed physical clocks, sector charges, coupling constants, or four interactions has been established. Allowing both E8 factors to advance in one tick can even violate a speed bound based on single-root Euclidean length unless its time norm changes. Source and probe field dynamics remain a controlled Abelian benchmark with *pinned* charges; full field-plus-matter energy and self-selected reversible trajectories are not derived.

**Next decisive test:** establish an **explicit E8→H4 (golden-ratio) orthogonal projection** using a published or independently reconstructed basis, verify the 240 E8 roots and their projected multiplicities, then count whether the added E8 root shortcuts and inter-level cross faces survive an acceptance window in the projected/hidden fibers. Compare two factor Hamming and E8 geodesic vectors with the resulting **projected transport metric**, and only then use that geometry to constrain a genuinely dynamical source–probe force law. Relevant mathematical starting points include [Dechant's icosahedral-spinor E8 construction](https://arxiv.org/abs/1602.05985) and [Moxness's explicit E8-to-H4 projection](https://arxiv.org/abs/2311.01486). Do not assume an integer-bit cube itself realizes the full E8 lattice or any Lorentzian spacetime.

## 2026-12-01 · Explicit E8→H4 Coxeter projection: golden shells and hidden-space filtering

Reproducer: `python phi-transport-e8-h4-projection.py` (Python NumPy/SciPy and Node.js; loads the exact simple-root basis from `phi-transport-e8-hamming.mjs`). This is a **new, direct numerical test**, not a fitted drawing of a golden-ratio construction. Literature for the E8/H4 Coxeter connection: [Dechant (2016)](https://arxiv.org/abs/1602.05985) and [Moxness (2023)](https://arxiv.org/abs/2311.01486).

### Intrinsic four-plus-four splitting

Construct the orthogonal E8 Coxeter matrix `w=s₀s₁…s₇` from reflection in each authentic simple root, with `sᵢ=I−αᵢαᵢᵀ` and `||αᵢ||²=2`. Verify `w^30=I` and the E8 exponents `1,7,11,13,17,19,23,29` numerically. Select the four real dimensions given by conjugate Coxeter eigenmodes with exponents **`1,11,19,29`**, the H4 exponents. The orthogonal complementary four-space uses `7,13,17,23`. Thus `P+Q=I`, `PQ≈0` (max error `3.76×10⁻¹⁵`). There is no chosen φ coordinate in the projector: it follows from the roots and Coxeter exponents.

Enumerate **all 240** canonical E8 roots and compute `||Pr||²` and `||Qr||²`. Each projected list consists of **120 occurrences at squared radius `0.5527864045`** and **120 at `1.4472135955`**. The outer/inner *radius* ratio is `1.61803398875 ≈ φ`, while `||Pr||²+||Qr||²=2` for every input root. Normalize the physical roots in either radial shell to squared norm 2: each 120-point set is closed under all of its own root reflections to error at most `2.42×10⁻¹³`. Their 120 *normalized radial directions* coincide to maximum nearest-neighbor distance `5.40×10⁻¹⁴`: one projective H4 direction has two distinct radial representatives at scale ratio φ. **This is radial/projective multiplicity, not two coincident physical points or evidence for extra particles.**

**Controls:** Twelve independently permuted Coxeter-reflection orders produced two-shell RMS dispersion below `2.08×10⁻¹⁵`, with maximum radius-ratio error from φ `2.23×10⁻¹⁶`. By contrast, 128 independently randomized orthogonal rank-four planes had *best* two-shell RMS dispersion `0.2096` and median `0.2412`; the actual E8/H4 projector scored `2.05×10⁻¹⁵`. The score partitions each sorted set of 240 squared projected radii into two groups of 120 and uses their independently computed means, so no φ is inserted into that control. This tests generic projection coincidence, not a statistical sampling theorem.

### E8 root transport through a finite hidden-space window

Project every 256-point simple-root coefficient cube vertex `x(b)=Σbᵢαᵢ`; center this finite cube at `bᵢ=1/2` for the hidden-window test. Retain vertices with `||Q(x−x_center)||≤R`, setting `R` from the specified percentile of all 256 hidden radii. For all 1,883 original induced root-neighbor edges, physical squared projected displacement is **either `0.5527864045` (1,349 edges) or `1.4472135955` (534 edges)**: a discrete φ ratio of step *lengths*, with the full 8D root step still having squared length 2. The projected four-dimensional length therefore cannot alone be used to claim the same original 8D traversal speed.

| Hidden radius percentile | Accepted vertices per E8 factor | Retained E8 root edges | Retained >1-bit shortcuts | Triangular faces | Components |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 70 | 355 | 215 | 604 | 1 |
| 50 | 128 | 813 | 469 | 1,450 | 1 |
| 75 | 194 | 1,327 | 693 | 2,308 | 1 |
| 100 | 256 | 1,883 | 859 | 3,134 | 1 |

The *finite graph induced by each window* remains connected, and the masks `0x00`, `0xFF`, and `0x0F` are accepted in all four windows. The `0x00→0xFF` and `0x00→0x0F` examples retain one-edge E8 root shortcuts in every tested window. Crucially, **centering/percentile-defined spherical hidden windows are hypotheses**; no infinite-volume, inflation-stable, physically preferred cut-and-project acceptance window has been derived.

For the **two-level Cartesian product** of independently windowed E8 factors, a factor having `N` surviving vertices, `M` root edges, and `T` triangles yields exactly `N²` product vertices, `2MN` one-factor root edges, `M²` commuting mixed square faces, and `2TN` inherited triangular faces. At the 50% window these are **16,384 vertices, 208,128 root edges, 660,969 cross-level mixed squares and 371,200 within-level triangular faces**. At the tightest 25% window, **4,900 vertices, 49,700 edges, 126,025 mixed squares and 84,560 inherited triangles**. These are **combinatorial product counts**, not a separately integrated interacting field simulation or a full H4 tiling/cell complex.

### Interpretation and next hard falsification

**Geometric pass:** the E8 Coxeter structure produces a reproducible, extremely non-generic golden H4 four-plus-four split and a two-radius multiplicity on the same 120 directions, while the E8 multilattice shortcuts, cycles, and cross-level commuting faces survive even stringent toy hidden-space windows. The already-proved positive reversible face-connection invariant `I=||E||²+||CA||²−h⟨CE,CA⟩` is applicable to *any* chosen oriented face incidence `C` at a sufficiently stable `h` provided `∂²=0`; this observation is not a claim that we have rerun dynamical gauge evolution on this windowed product.

**What remains unproved:** the 256-point coefficient cube and its artificial center break E8 translation/Weyl symmetry; the projected finite graph is not yet a proper **infinite E8→H4 quasicrystal**, nor the later **H4→three-dimensional** gravity/lens geometry. No attractive gravity, inverse-square behavior, Coulomb sign, equivalence principle, physical causal metric, four-force norm, or energy-conserving matter-field exchange follows from these counts. There are still no moving charges accelerated by a generated field. Geometric shell multiplicity is only a plausible place to *look* for physical transport multiplicities, not their identification.

**Next decisive tests:** (i) generate expanding E8 lattice balls and a mathematically specified H4 perpendicular-space window, measure edge/face density and connectivity under refinement and check window translation; (ii) project onward to a three-dimensional observation space and measure **anisotropic lens/focusing** against randomized orientation and boundary controls; (iii) run reversible face-connection dynamics on the accepted graph with two freely moving source/probe excitations and an **exact total field-plus-matter invariant**, then compare signed response, distance scaling, sector changes, and an explicit null model. If no persistent induced response appears, the gravity hypothesis fails this realization even though the E8/H4 geometry is genuine.

### Multilattice audit: two golden traversal families, mixed curvature cycles

Refine the classification by assigning each genuine E8 root edge to its projected squared-length family, `S=1−1/√5≈0.5527864` or `L=1+1/√5≈1.4472136`. Both retain original eight-dimensional squared length **2**; the other four hidden dimensions carry the complementary squared length, so `S_physical` means `L_hidden`, and vice versa. The projected step *length* ratio is φ. This is **not** two distinct kinds of original E8 roots, nor is physical Euclidean step length alone a causal clock.

Build independent `S`-only and `L`-only induced subgraphs from every retained finite hidden-window graph, counting isolated accepted sites as components. Also classify each retained genuine three-root triangle by the classes of its three edges, and classify every cross-level square in the two-factor product by its one edge class from each factor:

| Window percentile | Retained sites | S-only components (largest) | L-only components (largest) | Both combined |
| ---: | ---: | ---: | ---: | ---: |
| 25 | 70 | 1 (70) | 5 (66) | 1 (70) |
| 50 | 128 | 1 (128) | 3 (126) | 1 (128) |
| 75 | 194 | 1 (194) | 13 (172) | 1 (194) |
| 100 | 256 | 1 (256) | 15 (200) | 1 (256) |

In this sample the **S family alone forms a connected backbone in every tested finite window**, while L edges alone are insufficient to connect all retained sites. This is an observed property of the **chosen coefficient cell and percentile windows**, not yet an infinite-H4 theorem.

At the **50% window**, surviving triangular cycles have the following projected edge families: `SSS=476`, `SSL=580`, `SLL=268`, `LLL=126` (sum **1,450**). All four geometrically permitted compositions occur, including **848 mixed-family triangles**, meaning one-face curl coupling need not be invented by selecting arbitrary non-root edges. The two-factor product's **660,969 mixed commuting squares** divide as `SS=286,225`, `SL=297,460` (both factor orderings combined), and `LL=77,284`. The `SL` squares comprise approximately **45.0%** of the cross-factor squares. Other window counts are emitted by the reproducer.

**Multilattice interpretation:** two distinct eight-bit/E8 locality factors `(A,B)`, each with complementary visible/hidden projections and two φ-related projected step families, give a concrete **multi-local adjacency and face-incidence structure**. A mixed face allows reversible gauge-curvature transfer between families **if the dynamics assign it a justified coefficient**. Merely counting those faces does not make a Coulomb law, create a physical sector, or establish gravity. The next dynamical null test is to compare a single common face coefficient against independently motivated geometry-derived weights and to reject any apparent force that disappears under window refinement or source/probe interchange.

## 2026-12-01 · Reversible mobile-charge transport through the golden-family E8 multilattice

**New executable:** `python phi-transport-e8-multilattice-dynamics.py`. Its controls include `--window 25` (default) or `--window 50`, `--h 0.045` (default), `--steps 12`, and `--post-hop-steps 6`. A step-halving audit uses `--h 0.0225 --steps 24 --post-hop-steps 12`. The implementation imports the E8/H4 Coxeter projection, filters vertices by its perpendicular-space window, and builds the **actual retained root-edge** Cartesian product. It constructs an oriented face–edge incidence matrix `C` containing E8 root triangles within each factor and commuting mixed-factor squares. It explicitly verifies `C Dᵀ=0` for the oriented vertex–edge divergence `D`.

### Exact graph, curvature and reversible charged-hop update

| Finite hidden window | E8 sites per factor | Product sites | Product root edges | Inherited triangles | Mixed-factor squares | Total chosen faces |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 25th percentile | 70 | 4,900 | 49,700 | 84,560 | 126,025 | **210,585** |
| 50th percentile | 128 | 16,384 | 208,128 | 371,200 | 660,969 | **1,032,169** |

The positive gauge-invariant shadow norm is again `I=||E||²+||CA||²−h⟨CE,CA⟩` under `E′=E−h CᵀCA`, `A′=A+hE′`; the inverse runs exactly backwards. For the all-face 25% product, the conservative operator bound `||CᵀC||≤146` with `h=.045` yields `h²||CᵀC||≤.29565<4`, guaranteeing positive semidefiniteness on gauge-equivalence classes. The analogous full 50% bound is 197, giving `h²||K||≤.398925<4`.

Add a point charge `q` at vertex `u`, and move it to **an adjacent authentic E8 root neighbor** `v`, with directed edge orientation `σ∈{±1}`. To maintain Gauss exactly, change *only that link's flux* by `δE_e=−qσ`. The **exact instantaneous field-norm work** is

`ΔI=2δE_e E_e+(δE_e)²−h δE_e (Cᵀ C A)_e`.

The simulation compensates the work with an **explicit scalar energy ledger** `T←T−ΔI`, so `I+T` is preserved at every hop; `T` begins at 100 and stays positive in the tested moves. The rule is invertible provided the chosen route/edge is recorded. **This ledger is not yet a physical particle kinetic energy**, and the algorithm does **not** choose the hop from a self-consistent momentum equation. Therefore its `I+T` invariance proves the accounting of a reversible intervention, **not** an independently derived energy-conserving field-plus-matter Hamiltonian or spontaneous motion.

Choose a neutral `(+1,−1)` pair separated by three genuine root-graph steps in factor A (original masks `0→1→11→75`, both B coordinates fixed). Initialize an oriented electric flux string along that path, so Gauss has only the intended two endpoints. For each curvature mode, evolve twelve field steps, *move the positive charge one root step*, evolve six additional field steps with the charge at its new location, then run the complete inverse. Compare an independent sign-conjugated experiment (`E,A,q↦−E,−A,−q`).

Across all modes and both windows, the worst observed field-norm drift is below `1.7×10⁻¹⁴`, Gauss residual below `2.7×10⁻¹⁵`, and complete field/ledger/position rewind error below `9×10⁻¹⁶`. Charge-conjugation error is exactly zero at the reported machine precision. The factor-level group `A` moves a particle without any direct imposed pair potential; the B-level field can still become excited through the square curl faces.

### Does the physical coupling change when mixed golden families are removed?

Hold all root edges, source positions, initial flux string and time step **identical**, changing only which face curvatures kick the field. Use three conditions: all root triangles and mixed squares; **no cross-level squares**; and **no mixed S/L golden-family faces** (keeping single-family triangles and SS/LL cross-factor squares). Measure squared electric field on B-level edges after twelve steps:

| Face coupling | 25% window: B electric norm² | 50% window: B electric norm² |
| --- | ---: | ---: |
| **All faces** | 0.123956 | 0.071871 |
| **No cross-level squares** | **0** | **0** |
| **No mixed golden-family faces** | 0.353183 | 0.358614 |

Thus cross-level squares genuinely transmit excitation; eliminating the mixed golden-family faces changes the response and **increases** this particular B-field measure, rather than monotonically suppressing it. This is a dynamical geometry-dependent redistribution, **not evidence that the mixed faces generate attraction or gravity**. On the 25% graph, halving `h` while doubling both update counts at fixed physical update duration gives full-face B norm² `0.122460` (versus `0.123956`), no-cross-level `0`, and no-mixed-family `0.366121` (versus `0.353183`). On the 50% graph the half-step values are **`0.068443`, `0`, `0.364870`**, respectively, against `0.071871`, `0`, `0.358614`. The qualitative result survives both temporal and finite-window-size refinement controls, although the exact transient amplitudes change.

### Signed virtual work: ordinary electrostatics versus transient field response

For a source charged `+1`, enumerate *every incident root-edge hop* and classify each as decreasing (`toward`), increasing (`away`) or preserving the source–sink **root-graph distance**. Compute exact `ΔI` from the current field, but **do not call an externally chosen hop a generated acceleration**. For the 25% window:

| Face control | Mean work toward at time 0 | Mean work away at time 0 | Mean work toward at 12 steps | Mean work away at 12 steps |
| --- | ---: | ---: | ---: | ---: |
| All faces | 0.600 | 1.000 | **1.293** | **0.931** |
| No cross-level squares | 0.600 | 1.000 | **0.840** | **0.998** |
| No mixed golden-family faces | 0.600 | 1.000 | **1.134** | **0.937** |

In the prepared flux-string state, moves toward the opposite charge initially have lower average field cost. After propagation, all-face dynamics show the **opposite mean work preference**, and removing cross-level squares restores a toward preference in this particular test. The 50% window also shows higher mean *toward* cost (`1.153`) than *away* (`0.961`) with all faces, while the no-square control is nearly balanced (`0.963` vs `0.998`). These are **transients from one prescribed initial string and externally chosen directions**; the result is not a universal attractive or repulsive law.

As a vital independent null, compute the *minimum-electric-field electrostatic response* by solving the root-edge graph Laplacian `L=D Dᵀ` with a point charge and a uniform compensating background. Use the Green function to isolate the **pair-interaction cross term** (subtract self terms) for like versus unlike charges. For a candidate hop toward a fixed source on the 25% product, the *mean* like-charge cross-energy change is `+0.0005012`, and the opposite-charge mean is `−0.0005012`; away hops have the reverse mean signs (`−0.00006533` versus `+0.00006533`). At the 50% window, the analogous toward values are `±0.00014405`. These are the expected **like-charge repulsion / unlike-charge attraction tendencies of a conventional Abelian graph-field Green function**. `L` uses the E8 root **edges**, but **does not use the face selections** at all, so this static signed result cannot be credited to hidden golden-family curvature.

**Conservative conclusion:** we have successfully transported a reversible, charge-carrying gauge field through the φ-projected two-level E8 root graph and directly measured face-induced cross-level mixing. Exact inverse, Gauss, positivity and shadow-field conservation survive a genuine mobile-charge intervention. There is **no stable derived force law yet**: static Coulomb-like tendencies belong to generic Abelian electrostatics, and the tested dynamic work preferences are history-dependent and can reverse. The next meaningful falsification requires **self-selected reversible matter momentum** with a real total Hamiltonian/invariant, multiple initial configurations and source exchanges, systematic infinite-window refinement, and a null geometry without φ root classes. We should not claim gravity or a four-force unification from this experiment.

### New test: autonomous particle momentum with a conserved joint Hamiltonian (no hop ledger)

The same `phi-transport-e8-multilattice-dynamics.py` now also runs a **separate and stronger** coupled matter–field test, with `--matter-steps 24` by default. Each particle inhabits one genuine **oriented E8 root edge**, with a continuous barycentric location `xᵢ∈[0,1]` and canonical momentum `Pᵢ`. Charge `qᵢ` and root-edge orientation `σᵢ` enter the covariant kinetic momentum `vᵢ=Pᵢ+qᵢσᵢ A_{eᵢ}` (unit mass). The chosen quadratic Hamiltonian is

`H=1/2 [||E||²+||C A||²+Σᵢ (Pᵢ+qᵢσᵢ A_{eᵢ})²]`.

This is an explicit **minimally coupled Abelian gauge-field model**, not a four-force norm. Derive its canonical equations within fixed edge assignments:

`ẋᵢ=vᵢ`, `Ṗᵢ=0`, `Ȧ=E`, and `Ė=−CᵀC A−Σᵢ qᵢσᵢ vᵢ eᵢ`.

Here `eᵢ` is the canonical basis vector of that root edge. The **charge distribution now moves by the equations**, not by a recorded hop coin: starting at its edge's tail with charge `q`, fractional displacement `x` changes the endpoint charge by `−q x` at the starting vertex and `+q x` at the destination. Thus `ρ(x)=ρ₀−D Σᵢ qᵢσᵢxᵢeᵢ` and **`D E=ρ(x)` remains invariant under the coupled equations** because `D Cᵀ=0`. Gauge-transform `A→A+Dᵀθ`, `Pᵢ→Pᵢ−qᵢσᵢ(Dᵀθ)_{eᵢ}`; then each `vᵢ` and the Hamiltonian are unchanged. A unit-step test of this full matter/field gauge covariance is part of the reproducer.

Within a fixed selection of two edges this Hamiltonian is *quadratic* in the dynamical variables. Use a linear solve for the **implicit midpoint** map on `(A,E,x,P)`. For quadratic Hamiltonians the symmetric midpoint map conserves **the actual joint Hamiltonian `H`** in exact arithmetic, not the previous update-dependent field shadow norm or a manually compensated ledger. Its inverse uses `−h`. Conventional electromagnetic time reversal (`A,P→−A,−P`, with `x,E` even) is verified independently.

**Initialization control:** Solve the product root-graph Poisson equation `D Dᵀ φ=ρ(x₀)` for the *actual fractional initial charge density* at `x₀=(0.5,0.5)` and set `E₀=Dᵀφ`, `A₀=P₀=0`. This removes the artificial initial electric-string tension that would otherwise dominate the first acceleration. Compare like and opposite charges; for like charges add a fixed **uniform neutralizing background** so global Gauss neutrality is possible. Compare two particle-edge geometries: both on A-factor edges pointing along the source–sink route (`AA_toward`), or one on A and the other on B (`AB_crossLevel`). Repeat for all faces, no cross-level squares, and no mixed golden-family faces. **No explicit interparticle potential, preselected move sequence, or kinetic-energy ledger is introduced in this new model.**

Both the **25% (4,900 sites, 210,585 faces)** and **50% (16,384 sites, 1,032,169 faces)** hidden windows passed all twelve combinations of face selection, edge geometry, and charge signs, 24 forward and 24 inverse midpoint steps (`h=.045`). Worst Hamiltonian drift was at most approximately `1.6×10⁻¹⁷`, Gauss residual at most about `1.1×10⁻¹¹` (dominated by the Poisson solve), full rewind error below `1.3×10⁻¹²`, and coupled one-step gauge-covariance error below `5.5×10⁻¹¹`. The explicitly checked time-reversal relation had **zero reported numerical error**. All particles remained within their assigned root edges during these runs, so no unimplemented vertex event was crossed.

For the **opposite-charge `AA_toward`** case, positions after 24 steps (both start at `0.5`) respond slightly but reproducibly to face incidence:

| Window | Face selection | Source coordinate `x₁` | Sink coordinate `x₂` |
| ---: | --- | ---: | ---: |
| 25% | All faces | 0.499294144 | 0.501062805 |
| 25% | No cross-level squares | 0.499323614 | 0.501007670 |
| 25% | No mixed S/L golden faces | 0.499309752 | 0.501042662 |
| 50% | All faces | 0.499468828 | 0.500310237 |
| 50% | No cross-level squares | 0.499491033 | 0.500291970 |
| 50% | No mixed S/L golden faces | 0.499483237 | 0.500305814 |

At the 25% window, using **`h=.0225` and 48 matter steps** at the same total numerical evolution duration changes the full-face source position by only about **`1.1×10⁻⁸`** and the sink position by about **`8.4×10⁻⁹`**. Conservation and full inverse remain at machine-level accuracy. This checks that the small face-dependent mobility change is not merely coarse-step drift.

### Does the resulting autonomous force have the desired sign?

Not universally. With the same A-edge source orientation, the *initial source acceleration* at the 25% window is `−0.00125030` for an **opposite-sign** partner and `−0.00259446` for a **like-sign** partner. At 50% it is `−0.000931163` (opposite) versus `−0.001442815` (like). The difference has the expected signed **relative** electrostatic tendency: an opposite partner pulls *more toward* the chosen partner direction than a like partner. But **both net accelerations are negative** in these configurations; vertex/edge self-field and lattice asymmetry can outweigh the weak pair contribution. The initial acceleration is identical across face selections because `A₀=0` and the static minimum-energy Poisson field depends only on the graph **edges**, not its curvature faces. The face selection changes the subsequent non-equilibrium matter trajectories, not the instantaneously prepared static force.

**What this establishes:** authentic φ-projected multilattice face curvature changes **autonomous charged-particle trajectories**, with a **joint positive, gauge-invariant, exactly conserved quadratic Hamiltonian**, charge continuity and reversible evolution. The force is generated by the edge connection rather than an inserted pair potential. **What it does *not* establish:** unrestricted particle motion across graph vertices, unique scattering among multiple root neighbors, a physical derived clock, a continuum force constant, a universal attraction sign, or gravity. It is still a constrained Abelian minimal-coupling model whose basic force mechanism is known independently of φ. The next hard test is a **reversible vertex-scattering rule** that conserves the same joint Hamiltonian while maintaining Gauss, followed by an E8-root-vs-plain-Hamming null graph and refinement of the acceptance window. Those may falsify, not just refine, the proposed gravitational interpretation.

## 2026-12-01 · Direct gravitational-constant audit: energy, velocity, sign, and scale

**Reproducer:** `node phi-transport-gravity-window.mjs`, now emitting `ENERGY_VELOCITY` for each `Z6→R3` φ window and `ENERGY_VELOCITY_CUBIC_NULL` for ordinary cubic controls. This test returns to the independently established **three-dimensional** cut-and-project graph; it must **not** be mistaken for a completed E8→H4→3D projection of the later two-level matter model. The direct questions are whether the energy cost of a source, the velocity of propagation, and the long-distance force coefficient determine a positive, universal Newtonian `G`, or whether they expose a missing coupling.

### Test 1: common static/dynamical operator normalization

On a finite, nearly isotropic graph let `L=D Dᵀ` be its positive graph Laplacian. The positive Dirichlet source equation `L G_graph=δ_source` has shell average `G_graph(r)≈A/r+B` in an intermediate three-dimensional region. For the *reference* scalar-wave Hamiltonian

`H_wave=1/2 Σ_vertices (∂ₜu)²+1/2 Σ_edges (u_v−u_w)²`,

the long-wavelength inertia density is `n=N/V`, and its continuum spatial-stiffness tensor is `K_ij=(1/V) Σ_edges Δx_i Δx_j`. For a measured isotropic tensor `K≈κ I`, the **predicted** low-frequency wave speed with unit vertex inertia and unit wave-operator clock is `c_wave²≈κ/n`. The *same* spatial operator predicts Green amplitude `A≈1/(4πκ)`. Their common-operator consistency condition is therefore

`Π=4π n A c_wave²≈1`.

This calculation does **not** directly track a wavefront and does **not** identify the internal `c_wave` with the measured speed of light; it derives the inferred velocity from actual edge-displacement tensor and the chosen inertial kinetic normalization. On all three φ radius-8 graphs, the directly enumerated tensor is isotropic to numerical precision (maximum diagonal departure below `10⁻¹²`, off-diagonal ratios below `2×10⁻¹⁷`). Its scalar value agrees with `κ/n=E_edges/(6N)` because all φ projected root edges have squared physical length `1/2` and the graph retains the icosahedral symmetry of the centered window.

| φ perpendicular window | Vertices | Green `A` | Inferred `c_wave` | `Π=4πn A c_wave²` | Mean of `−r² dG/dr` | Radial scatter |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.25 | 17,719 | 0.01739935 | 0.741565 | **0.993394** | 0.01744550 | 8.04% |
| 1.50 | 30,741 | 0.00894594 | 0.779858 | **0.979999** | 0.00920145 | 5.04% |
| 1.75 | 48,175 | 0.00515586 | 0.809518 | **0.953733** | 0.00511462 | 5.90% |

The radial mean uses consecutive `0.5`-wide shell bins with midpoint `2.5≤r≤5.3`. These values are **direct finite-difference slopes**, not assumed from the fitted `A`. They are consistently positive for the *decreasing* Green kernel, with finite-window fluctuations. The raw force coefficient changes by about a **factor 3.4** with the window, and even the inferred speed shifts from `0.742` to `0.810`. The near-unity `Π` is exactly the earlier Green-amplitude-versus-isotropic-conductivity comparison rewritten in velocity language; **it is not a new independent dynamical measurement of light speed**.

**Generic geometry control:** Apply exactly the same Dirichlet Green solver and edge-tensor audit to an ordinary centered **cubic** integer graph inside a physical ball:

| Graph | Radius | Vertices | Green `A` | Inferred `c_wave` | Consistency `Π` |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cubic | 8 | 2,109 | 0.08056933 | 0.952151 | **0.902628** |
| Cubic | 12 | 7,153 | 0.08013488 | 0.968683 | **0.933794** |

The cubic graph also approaches the same normalization as its boundary influence decreases. Its `A` is close to the standard cubic-continuum value `1/(4π)≈0.07958`, so neither the positive `1/r` Green kernel nor `Π≈1` is specific to golden-ratio projection or gravitational physics. In both graph families the finite-domain Dirichlet boundary, discrete contact lattice and anisotropic short-scale corrections prevent a literal asymptotic equality at the tested radii.

### Test 2: sign and equivalence using source *energy* as charge

Suppose positive rest energy defines inertial mass `m=E/c²` and the simplest proposed gravitational charge is **positive and proportional to that mass**, `q=αm`. The preceding **positive** Abelian electric field energy produces a static cross interaction `U_cross=+q_source q_probe G_graph(r)` (after self terms are removed). For `G_graph≈A/r` with `A>0`, the signed outward radial force is `F_r≈+α²m_source m_probe A/r²`: **like positive-energy sources repel**. An operational Newton coefficient defined by `a_r=−G_eff m_source/r²` is therefore `G_eff≈−α² A`, i.e. **negative**. Flipping the probe's sign gives `G_eff>0` but destroys universal positive-mass attraction. Taking `q∝m` does cancel the probe inertial mass algebraically in `a=F/m_probe`; that equivalence is **imposed by the proposed charge law**, not derived from φ. A genuinely gravitational interaction must establish the *inward* sign for both matter and antimatter rest energy without assigning an arbitrary negative gravitational mass.

The numerical raw slopes above are compatible with this sign analysis: with unit source mass, unit coupling and graph units, `G_eff` for **same positive-energy charges** is approximately `−0.01745`, `−0.00920`, `−0.00511` across the three windows, **not** a positive universal coefficient. The field's finite propagation speed or exact reversibility does not reverse this static Gauss-law sign. Other mediator structures, induced metrics, collective history constraints or additional interactions may differ, but the present **static positive Abelian sector fails this gravity-sign test**.

### Test 3: dimensional calibration against measured Newtonian G

The physical dimensions are `[G]=L³/(MT²)`, whereas `[c]=L/T` and energy `[E]=ML²/T²`. If a lattice theory derives a **dimensionless** inward gravitational amplitude `γ`, a physical edge/continuum length `ℓ`, and an independently fixed positive rest-energy scale `E_*`, then the dimensional prediction must have the form

`G_pred=γ c⁴ ℓ/E_*`.

This is a **required dimensional conversion**, not an equation that itself determines `γ`, `ℓ`, or `E_*`. The current same-positive-charge model has `γ<0` and cannot match a positive `G_pred` with positive scales. For perspective only, if one *assumed* an attractive mediator with `γ=+A` from the three raw Green amplitudes, using the [NIST/CODATA](https://physics.nist.gov/cuu/pdf/wall_2022.pdf) constants `c=299,792,458 m/s` (exact) and `G_N=6.67430(15)×10⁻¹¹ m³ kg⁻¹ s⁻²` would **back-calculate** the necessary energy per length `E_*/ℓ=γ c⁴/G_N` as approximately `2.106×10⁴²`, `1.083×10⁴²`, and `0.624×10⁴² J/m` for windows `1.25`, `1.50`, `1.75`. This is calibration to the *known* `G_N`, **not its derivation**; the inconsistent window ratios show why an independent physical scale and coupling rule are indispensable.

### Direct verdict and nearest falsification

**Pass:** an isotropic projected three-dimensional graph can support a consistent *static Green amplitude versus inferred wave stiffness/inertia speed* relation, and the radial Green force coefficient is approximately `r⁻²` over a finite intermediate region. **Fail:** the universal attractive sign, a fixed dimensionless raw force coefficient under window changes, an independently measured/common causal light speed, and an independently determined SI conversion scale. The same normalization appears on a cubic graph, making it a **generic linear-operator identity rather than the gravitational constant**.

The next candidate must couple a *positive conserved energy source* to a genuine, reversible **causal-metric or transport-clock response** that can yield an inward, source/probe-symmetric acceleration **without choosing the sign**, then measure `−r²a/m_source` across charges, masses, radii, lattice windows, and refinement. A signed scalar source can benchmark the analysis but would assume an attractive interaction. Until such a matter/geometry coupling survives these controls, **the gravitational constant has not been derived**.

### Conditional repair attempt: positive source energy occupies hidden causal speed

The same `phi-transport-gravity-window.mjs` now emits `CONDITIONAL_CLOCK`, `CLOCK_RAY`, and cubic-geometry null reports. This is an **explicit hypothesis audit**, not a claim that the E8/H4 graph has generated a gravitational metric. It implements the user's conjecture that a common, conserved transport norm can redistribute velocity between observable and hidden dimensions. Take a source with **positive** hidden-transport occupancy fraction `η h(r)`, where `0≤η<1`, and impose the simple positive sum-of-squares budget

`c_visible²(r)+c_hidden²(r)=c₀²`, with `c_hidden²=c₀² η h(r)`.

Then `c_visible²=c₀²(1−ηh)` is necessarily smaller where the source's hidden occupancy is greater. **This inward-sign conclusion is conditional on the unidentified physical rule mapping source energy to hidden occupancy.** To test a long-range candidate, choose the existing stationary graph Green profile `h(r)=G_graph(r)/G_graph(source)` from the independently solved Dirichlet source equation. `h` is positive and decreases outward in the sampled region. If, *additionally*, the squared visible transport speed is the actual time-time coefficient of a weak-field causal metric, the metric ansatz is `g₀₀=−c₀²(1−ηh)`, giving

`Φ(r)=−c₀²ηh(r)/2`, `a_r=−dΦ/dr=+(c₀²η/2) dh/dr < 0`.

Here `c₀²` is the **inferred** wave-speed squared from the previous graph operator, not the measured physical `c²`. The sign is inward **without assigning negative gravitational charge**; the user-suggested *visible/hidden norm conservation* forces the sign **once** the metric and source-to-hidden-occupancy maps are assumed. Neither map has been obtained as a joint reversible lattice evolution. This is therefore a useful way to formulate the missing physical law, **not an already derived one**.

Choose `η=0.2` and source mass `m_s=1` only to make numerical comparisons; at each sampled radius define the dimensionless Newton-like coefficient `γ(r)=−r²a_r/m_s`. Evaluate the radial derivative directly from consecutive measured shell means for `2.5≤r≤5.3`:

| φ perpendicular window | Mean inward `γ` | Relative scatter over sampled radii | `γ/η` |
| ---: | ---: | ---: | ---: |
| 1.25 | **+0.00894023** | 8.04% | 0.0447011 |
| 1.50 | **+0.00571527** | 5.04% | 0.0285763 |
| 1.75 | **+0.00350005** | 5.90% | 0.0175002 |

The `r⁻²` *shape* is approximately present over these finite distances because the assumed **Poisson-sourced** hidden profile is approximately `1/r`. However the candidate varies by **a factor of 2.55** across hidden windows for the same selected `η`. There is no universal constant. With `η=0`, all long-range clock accelerations vanish. If source energy is restricted to a **compact local occupation** rather than a nonlocal Green profile, the metric returns to its source-free value outside the occupied region and its *long-range* acceleration vanishes as well. Thus the Poisson-sourced hidden clock is the pivotal additional mechanism, not a consequence of local positive energy alone.

**Optical-ray control:** In the fitted intermediate regime take `h(r)≈A/[G_graph(source) r]` and refractive index `n_opt(r)=c₀/c_visible(r)=[1−ηh(r)]⁻¹ᐟ²`. Integrate the **Fermat-ray equation** for a ray initially parallel to the x-axis at impact parameter `b=3` from `x=−5` to `x=+5`, then integrate the same equation backward as a numerical reversibility check. With `η=.2` and 1,000 fourth-order numerical steps, outgoing slopes are negative (toward the source), giving:

| Geometry | Deflection angle (toward source is negative) | Backward integration error |
| --- | ---: | ---: |
| φ window 1.25 | **−0.53921°** | `1.3×10⁻¹⁸` |
| φ window 1.50 | **−0.30181°** | `7.5×10⁻²⁰` |
| φ window 1.75 | **−0.17723°** | `7.5×10⁻¹⁹` |
| Ordinary cubic ball radius 8 | **−1.12689°** | `1.4×10⁻¹⁸` |
| Ordinary cubic ball radius 12 | **−1.10192°** | `2.2×10⁻¹⁸` |

The negative angles show that the **postulated refractive metric** can yield the desired focusing sign; they are **not** measurements of actual gravitational lensing. The ray can be back-integrated, but the Poisson source and its metric field remain stationary and external: **a reversible ray is not a closed, reversible source-plus-probe theory**. Cubic geometry demonstrates that the same effect is generic when the same metric rule is postulated. Also, no-source (`η=0`) and compact-local-source-at-`b=3` nulls are identically straight in this model.

**Outcome:** A conservation-of-visible-plus-hidden-speed **can conditionally repair the attraction sign** by putting positive source energy into hidden causal transport, rather than treating it as positive electric charge. The experiment isolates exactly what must be generated next: an energy- and time-symmetric **microscopic source→hidden-clock coupling** that creates the nonlocal profile while conserving the complete source+field+probe state, supplies a physically calibrated universal `η/m_source`, and survives changing windows and comparing with cubic/Hamming null graphs. Until those conditions hold, the resulting inward `γ` and ray deflection are consequences of explicit metric and Green-function assumptions, **not a derivation of Newtonian gravity**.

### New closed local source/field experiment: a conserved-energy rotor creates a hidden field dynamically

Reproducer: `node phi-transport-gravity-rotor.mjs`. This uses the previously verified `Z6→R3` φ cut-and-project graph with radius `R=8`, perpendicular window `W=1.5` (**30,741 full sites; 20,269 Dirichlet interior sites**). It is not the later E8→H4 4D projection. The test now generates a *hidden transport field* from a **local, reversible, energy-conserving interaction** with a persistent source, without supplying the static Poisson `1/r` profile as the field's initial condition.

Let `h_u` be a real hidden-field coordinate at graph vertex `u`, `p_u` its canonical momentum, and `L_D` the positive Dirichlet root-edge graph Laplacian. A single internal source has periodic phase `θ` and conjugate **conserved momentum `Q`** (so `Q̇=0`). Choose a strictly positive rotor inertia `I(h_origin)=I₀ exp(λh_origin)` and joint Hamiltonian

`H_total=||p||²/2 + hᵀL_Dh/2 + Q² exp(−λh_origin)/(2I₀)`.

Its canonical equations are local: `ḣ=p`, `ṗ=−L_Dh+λ E_source(h_origin) δ_origin`, and `θ̇=Q exp(−λh_origin)/I₀`, with `E_source=Q² exp(−λh_origin)/(2I₀)>0`. Thus the source only communicates with the origin; the extended field must propagate through local graph edges. The Hamiltonian is bounded below by zero and is even under `Q→−Q`, so flipping a rotor's rotation direction does not change the field source. The velocity-Verlet field step plus symmetric source-phase update is **exactly invertible by reversing the step** to floating-point precision, second-order symplectic and time symmetric. The *continuous* Hamiltonian is exactly conserved; Verlet introduces numerical shadow-energy drift that must decrease under step refinement.

For `λ=.5`, `Q=±2`, `I₀=1`, starting from `h=p=0`, the source initially has energy `2`. The local rotor generates a field with origin amplitude about `0.0888` at numerical duration `10`; the source energy falls to `1.91316`, while the field stores `0.08676` (the remaining small difference at the printed precision is numerical drift). Maximal absolute total-energy error at step `dt=.04` is `1.3838×10⁻⁴`; halving to `dt=.02` at the same duration reduces it to `3.4584×10⁻⁵`, almost exactly fourfold. The full forward–inverse recovery error is `4.2×10⁻¹⁶` at the base step and `1.5×10⁻¹⁵` at half-step. The generated hidden field is **identical** for `Q=+2` and `Q=−2` (maximum observed difference zero), confirming a sign-even energy source.

For independent validation *after* evolution, solve the static Dirichlet equation `L_D G=δ_origin`; it gives `G(origin)=0.09791525635`. The nonlinear equilibrium source strength `s` obeys `s=(λQ²/2I₀) exp[−λ s G(origin)]`, with static field `h_static=s G`. This `G` and `s` are **reference predictions only; neither is used to initialize or drive the dynamical field**. A single undamped reversible run does not settle to this static state. However, averaging each run's field over the **last half** of its evolution reveals a sometimes close, approximately `1/r` radial profile:

| Numerical duration | Relative RMS of *time-averaged radial profile* against independently solved static `s G` | Mean `−r² dh_avg/dr` | Static reference slope |
| ---: | ---: | ---: | ---: |
| 10 | 99.27% | 0.013328 | 0.008781 |
| 40 | **6.40%** | 0.008425 | 0.008781 |
| 80 | **2.92%** | 0.008966 | 0.008781 |
| 160 | **8.43%** | 0.009054 | 0.008781 |

The radial derivative uses consecutive half-unit shells at intermediate radii. At duration `80`, its five or six radial samples show relative gradient scatter about **3.52%**. At the *same duration*, halving the numerical step gives averaged radial error `2.94%` and slope `0.008966`, consistent with the coarse-step results. The improvement through duration `80` is **not monotonic convergence to equilibrium**: the duration-160 average worsens as the finite, undamped, completely reversible box recurs. This is *dephasing of a persistent field*, not heat dissipation or an actual irreversible approach to rest. An instantaneous field remains strongly oscillatory even when its radial time average is close to `sG`.

### Rigorous sign tests: the real missing ingredient is orientation

The local rotor–field interaction above is positive and **even in Q**, but choosing the sign of its constitutive parameter `λ` is still decisive. Switching `λ→−λ` at the same **positive conserved rotor energy** produces the exact field sign reversal `h→−h`, with the same total-energy evolution. The experiment verifies zero reported discrepancy in radial field sign reversal. Thus the long-range field is dynamically generated, but its would-be attractive orientation is **not forced** by energy positivity and reversibility alone.

As a sharper control, replace the sign-sensitive inertia with an equally positive **sign-symmetric** one `I(h)=I₀(1+λ² h_origin²)`. Its local field force is proportional to `h_origin` and vanishes exactly for the initially symmetric vacuum `h=p=0`. Even with `Q²=4` of positive source energy, **no hidden field develops** from that state: measured origin field and extended-field energy stay exactly zero. Give the symmetric model a seed `h_origin=+10⁻⁶` or `−10⁻⁶`, and the outcomes are equal and opposite (`h_origin≈±2.7974×10⁻⁸` after duration 10), with the same positive energy and reversible rewind. The seed **chooses** orientation; the symmetric source does not.

**Interpretation:** a *local, closed, reversible source with conserved positive energy* can produce an extended, approximately `1/r` field when its constitutive rotor inertia has a nonzero signed derivative. A time average may resemble the static Green profile without any energy loss. Yet **the signed derivative is precisely the unearned gravitational assumption**. An even microscopic hidden-transport capacity by itself cannot excite a signed field from a symmetric vacuum. The next falsification must construct a sign/orientation rule from independently specified causal-cone or triality structure (with all source and hidden states counted), then show that its positive-energy branch produces a universal inward *metric* response and a window/refinement-stable force coefficient. The rotating source is a local **scalar-field benchmark**, not itself a derived gravity field, and the physical clock, causal speed and SI `G` remain undetermined.

## 2026-12-01 · H4→H3 causal-axis and actual multilattice equidistribution audit

Reproducer: `python phi-transport-e8-h3-equidistribution.py`. Starting from the **existing exact E8→H4 Coxeter projector**, choose one antipodal pair from the 120 projected H4 roots as a *candidate* time axis. The orthogonal spatial rank-three sector contains **30 H3 roots**; the remaining five E8 dimensions (the candidate time plus four H4-hidden dimensions) form a perpendicular acceptance window. Choosing a time axis is **assumed**, not produced by dynamics. Full H4 reflection invariance preserves only a Euclidean quadratic form, so the causal choice breaks that symmetry. The earlier Householder-reflection metric `g=I−2ttᵀ` can have Lorentzian signature, but interpreting this Euclidean reflection as a physical metric and choosing its source-dependent tilt remain extra hypotheses.

**Exact angular control.** Equal-weight H3 root directions have isotropic second and fourth angular moments to `~2×10⁻¹⁶`; their first residual anisotropy occurs in degree six, with maximum sampled deviation `0.00952` from the spherical reference `1/7`. An ideal *independent, equally weighted* walk on those 30 antipodal steps has long-wavelength angular log-kernel anisotropy scaling as `N⁻²`; this follows from isotropic moments through degree four. This ideal benchmark does **not** establish equidistribution on the accepted multilattice, where boundary constraints and path multiplicities determine weights.

**Original two-word Hamming multilattice fails the spatial-isotropy test.** The existing 256-vertex `0/1` simple-root cube has 1,883 E8 root-neighbor edges when its full H4-hidden window is retained, including changes of 1–8 bits. The Hamming-8 edge histogram is `{1:1024, 2:448, 3:224, 4:112, 5:48, 6:20, 7:6, 8:1}`. For a 16-bit two-level product formed from two such 8-bit factors, there are 65,536 microscopic product states and 964,096 undirected product edges, but only **729 distinct spatial projected fibers** (maximum fiber multiplicity **1,024**). Each edge changes exactly one word, so the full 16-bit Hamming distance is the Hamming distance within that word while the other word's distance is zero. The **spatial step covariance eigenvalue ratio is 22.98**, and product replication does not change it. A twelve-step exact product-graph neighbor-walk marginal from the complementary `(0,255)` word pair still has a maximum second-order angular-moment error **0.299** from an isotropic sphere. Merely multiplying the same biased 8-bit factor therefore does **not** equidistribute its spatial traversals.

**Finite-box versus exact spherical acceptance:** Rectangular simple-root coefficient patches break H3 symmetry and bias the answer. At fixed spatial radius `R=3`, perpendicular radius `W=2`, increasing the coefficient half-width gives spatial covariance eigenvalue ratios `8.995`, `3.000`, `1.725`, `1.350` for widths `1,2,3,4`. To remove this truncation artifact entirely, enumerate the complete E8 lattice as all 8D integer or half-integer points of even coordinate sum, retain points inside the **spherical R3 × W5 cut**, and join every accepted pair separated by one of the exact 240 E8 roots. Unlike the original 256 cube, there is **no coefficient-box cutoff**:

| Physical 3D radius `R` | Perpendicular 5D window `W` | Accepted E8 states | Root edges | Spatial covariance eigenvalue ratio | Degree-four spherical-moment max error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2.0 | 1.50 | 1,467 | 44,400 | **1.000000000000001** | `1.9×10⁻¹⁶` |
| 2.5 | 1.75 | 5,453 | 216,990 | **1.000000000000001** | `1.4×10⁻¹⁶` |
| 3.0 | 2.00 | 18,173 | 854,372 | **1.000000000000001** | `1.7×10⁻¹⁶` |

All three accepted root graphs are connected. This is a **strong pass for exact low-order spatial isotropy under an H3-symmetric acceptance rule**, not an emergence of the Lorentzian metric or gravitational coupling. Degree-six angular moments remain anisotropic (maximum sampled error `0.0036–0.0039`). Increasing `R,W` enlarges a finite domain; it is **not** yet a continuum-spacing or quasiperiodic refinement proof. A six-direction cubic walk has isotropic second moments but not fourth moments, making the H3 fourth-order result a meaningful structural distinction.

**Path and hidden-fiber audit.** On the largest exact graph, a degree-balanced random-neighbor walk from the origin reduces the sampled sixth-order **endpoint angular span** from `0.00659` at one step to `0.000573` at twelve steps, preserving total probability to floating-point precision. The residual does **not** follow the ideal independent-step `N⁻²` law across all steps: finite acceptance boundaries, unequal degrees, and path correlations matter. Crucially, **18,173 microscopic E8 states project onto only 6,081 distinct spatial sites**; their maximum multiplicity is six. There are **1,371 projected spatial fibers whose lifts have differing microscopic degrees**. Among 512 deterministically sampled pairs of lifts at the same spatial coordinate, **99 have different projected next-step probability distributions** (maximum total-variation distance `0.361`). Thus the XYZ quotient is **not strongly lumpable**: hidden states retain predictive information and cannot be discarded to manufacture a closed 3D Markov rule. The full undirected graph admits reversal-paired histories and a detailed-balanced random-walk marginal, but that marginal is not a closed, invertible microscopic simulation.

**Decision:** Equidistribution is valid on the fully H3-symmetric accepted geometry, while the literal 8-bit/two-level-16-bit simple-root-cube implementation fails without a new path/boundary structure. The exact low-order isotropy of the symmetric graph is expected from H3 symmetry, not evidence of physical gravity; neither causal-axis selection, source→metric dynamics, tensor gauge/Bianchi identities, universal attraction, SI `G`, nor a proper lattice-spacing limit have been derived. The next experiment should **retain the actual hidden fibers**, define a local reversible joint history update that equilibrates admissible edge families without hand-assigned weights, and check angular moments and signed source/probe acceleration under genuine geometric refinement.

## 2026-12-01 · Scheduled causal transport: complete E8 edge matchings and source/clock null

Reproducers: `python phi-transport-e8-h3-scheduled-clock.py` (exact deterministic permutations) and `python phi-transport-e8-h3-coherent-clock.py` (palindromic unitary partial-edge gates). These use the **same complete H3-symmetric E8 spherical acceptance graph and five-dimensional perpendicular window** from the preceding experiment, preserving every microscopic hidden lift and all 240 root-neighbor displacements. Each of the 120 antipodal root families is split by integral root-coordinate parity into **two disjoint edge matchings**; no matching updates a site twice. Their elementary causal layers are ordered group actions, not stochastic jumps or an assigned number of seconds. The largest projected length of any single E8 root step is `1.20300191` in these model units. A full sweep contains many elementary layers and cannot itself be identified with one light-travel tick.

**Strict full-swap control.** Each probe carries a route bit `c∈{0,1}`, and the persistent source carries a bit `s∈{0,1}`. At the exact source site, a local encounter gate swaps `(c,s)→(s,c)`; subsequent root-family matching color is chosen by `c`. Forward and backward updates are explicit compositions of disjoint transpositions. Every one of the `4N` joint basis states rewinds **bit-for-bit** through eight full sweeps, for all tested graph sizes. A uniform distribution over the complete joint state space is exactly invariant (`maximum error 0`): a reversible permutation alone cannot create a new stationary source-dependent volume measure, even though localized preparations can scatter.

The source-versus-free difference in mean *spatial radius* for a uniform initial shell `0.8≤r<1.25` (negative means inward) is:

| E8 graph `R,W` | Full sweeps | Source bit 0 | Source bit 1 |
| --- | ---: | ---: | ---: |
| `2,1.5` | 1 | `+0.010114` | `−0.029883` |
| `2,1.5` | 2 | `−0.003675` | `+0.006186` |
| `2,1.5` | 8 | `−0.000203` | `+0.011060` |
| `3,2` | 1 | `+0.003047` | `+0.000274` |
| `3,2` | 8 | `−0.001179` | `+0.001657` |

Reversing the *arbitrary order* of root families on the smallest graph changes the two-sweep shift for source bit 0 from `−0.003675` to `+0.019249`. Even without any source gate, a fixed ordered root schedule breaks the graph's exact second-moment H3 isotropy: the free probe's covariance eigenvalue ratio is `1.338` after one sweep on `R=2` (versus `1.103` on `R=3`). Hence **a symmetric edge set is insufficient; the schedule itself must be H3-balanced or equivariant**. Strict full swaps cannot be naively doubled into a nontrivial forward/reverse palindrome, because identical involutive edge layers would cancel.

**Coherent palindromic control.** To implement the previously used partial-gate scheduled transport faithfully, each link acts by the unitary two-site Laplacian gate `exp[−iθ(|u⟩−|v⟩)(⟨u|−⟨v|)]` with a common `θ=.045`. A sweep traverses all 240 disjoint color-family layers in forward order, applies one source-local unitary register-exchange gate `exp(−iκ X)` in the `|01⟩,|10⟩` subspace, and traverses those spatial layers again in reverse order. The second half has the **same signed** link angle, so the evolution is nontrivial; negating `θ,κ` in the same palindrome gives its inverse. All four internal states are retained. Maximum forward/inverse complex amplitude error after eight sweeps is `7.2×10⁻¹⁵`; norm errors are `≤5×10⁻¹⁴`.

For `κ=+.45` relative to `κ=0` on the `R=2,W=1.5` sphere, the measured mean-radius shifts after `1,2,4,8` sweeps are `−0.000482`, `+0.001288`, `+0.000013`, `−0.003406`. Reversing the root-family order changes the eight-sweep shift to `+0.000587`; enlarging the accepted domain to `R=2.5,W=1.75` changes it to `+0.001417`. Here the two prepared source-bit labels and `κ↔−κ` give equal spatial results due the particular symmetric initial state; the **time/order/domain sign instability nevertheless rejects universal inward acceleration**. These are finite-time coherent scattering fringes in a model with an **imposed** local source coupling, not a derived gravitational field.

**Clock/metric consequence.** The preceding Doob-transform identity `L_H=D H⁴ Δ_{H⁴δ}` is a valid continuum **change of clock and statistical ensemble**, but these strictly scheduled dynamics do not generate its `H⁴` rate factor, `H⁶` spatial volume density, or the Schwarzschild lapse. In the full-swap model, the uniform microscopic stationary measure is unchanged with the source enabled; in the unitary model, the maximally mixed density operator is unchanged under any of the gates. The reversible source exchange modifies *prepared trajectories*, not the number of admissible states or the metric of the full joint ensemble. The local source bit is not positive rest energy and its coupling is not a gravitational invariant.

**Important representation limit:** The four labels are carried by a *single transported excitation*, and the `source` bit is one of its internal labels. An exchange applied only at the origin models a prescribed scattering center; it is **not** a second independently evolving, spatially localized many-body source. In particular, neither script has an autonomous source energy density or a backreacting gravitational field. A robust two-body result would need that enlargement of the Hilbert/state space.

**Decision:** Scheduled transport removes an independently chosen hopping probability and provides a genuine local causal gate order, but does not by itself solve the gravitational clock or force-sign problem. The new falsification isolates **schedule equidistribution**, **source-dependent changes to the full admissible-history measure**, and a **positive-energy-driven metric/lapse degree of freedom** as distinct missing mechanisms. Future tests should use a symmetry-balanced sequence of local partial gates and a *dynamical* source/clock field, compare inertial probe preparations, and extract signed geodesic acceleration without an inserted `H` profile or terminal postselection. These finite domains are not continuum-spacing refinement.

## 2026-12-01 · Fixed-action refinement of the coherent matching schedule

Reproducer: `python phi-transport-e8-h3-schedule-refinement.py`. The preceding coherent palindrome is a symmetric local-gate integrator. To isolate the effect of arbitrary E8 root-family order, divide every edge angle `θ=.045` and local source exchange angle `κ=.45` by `m`, but execute `8m` complete sweeps. Therefore the total edge action per root family remains `8θ=.36` and total source action `8κ=3.6`. There is **no rescaled source mass, postselection, stochastic rate, or external radial potential**. This is a *gate-step/Trotter refinement*, not a refinement of E8 lattice spacing or an identification of physical seconds.

For every test, the graph has 1,467 microscopic sites and 44,400 undirected E8 root edges; the initial quantum preparation uniformly occupies the spatial shell `0.8≤r<1.25` with either of two internal source-state labels. The two labels give identical radial observables for this preparation. `Δ⟨r⟩` below is source coupling minus free propagation; negative means inward.

| Refinement `m` | Free covariance eigenvalue ratio, root order forward | Free covariance ratio, root order reversed | `Δ⟨r⟩`, forward | `Δ⟨r⟩`, reversed |
| ---: | ---: | ---: | ---: | ---: |
| 1 | `1.066150` | `1.081712` | `−0.00340631` | `+0.00058687` |
| 2 | `1.013571` | `1.016129` | `+0.00175526` | `+0.00172574` |
| 4 | `1.003245` | `1.004032` | `+0.00034463` | `+0.00037112` |
| 8 | `1.000802` | `1.001007` | `+0.00010390` | `+0.00011197` |
| 16 | **`1.000200`** | **`1.000252`** | **`+0.00004783`** | **`+0.00004993`** |

All norms remained within `7.0×10⁻¹³` of 1 even at `m=16`; the source coupling changes an interference pattern, not normalization. The anisotropy ratios minus 1 decrease by approximately a factor of four each doubling of `m` once in the fine-gate regime. This agrees with the **second-order splitting error** expected for a palindrome. The two orders' source shifts also converge toward one another. Extrapolating the last two points as `a+b/m²` suggests `Δ⟨r⟩≈+2.9×10⁻⁵` for this one preparation, window and fixed total action: **a tiny outward shift**, not a stable inward gravitational pull. It is an estimate rather than a proven asymptotic error bound.

In operator terms, for edge Laplacian terms `L_e` and a prescribed origin-exchange operator `V`, the limiting fixed-action evolution is of the form `exp[−iT(θ Σ_e L_e + κV)]`. The **full accepted-edge sum**, unlike any arbitrary ordered product at finite step size, respects the chosen H3 spatial symmetry; the origin exchange also respects it. This explains restored second-moment isotropy without establishing a Lorentzian metric. Each finite microscopic schedule still has a preferred action ordering. Moreover, the experiment preserves a selected finite accepted domain: it is not a continuum graph-spacing convergence test or a derived speed of light.

**Decision:** We now have a mechanism for suppressing an artificial schedule-induced anisotropy, plus a precise failure of the first apparent attractive signal under that refinement. The missing gravitational ingredient is not a better ordering of the same local unitary edges alone. Next, explicitly introduce a **separately conserved, independently located source degree of freedom** and a local clock constraint that responds to its positive energy; test whether a probe-independent lapse and signed radial acceleration emerge under **both** gate refinement and genuine geometric refinement. Do not assign the desired `1/r` metric or SI `G` in the update rule.

## 2026-12-01 · The local clock is state evolution, not a gate counter

**Conceptual correction from Chris:** Scheduled gates define the *possible causal updates*; a local clock is defined by evolution of the local state itself. Counting available gates or defining an independent seconds-per-sweep rate does not implement this principle. A reversible state path can be traversed forward and backward, with its orientation changing sign but its intrinsic elapsed *path length* remaining positive. A strictly idle state has zero clock advance regardless of any inserted identity gates.

Reproducer: `python phi-transport-e8-h3-state-clock.py`. For a region `A` of the full E8 accepted graph, use its reduced quantum state `ρ_A`. This one-excitation four-register-state model gives the local density `ρ_A=(1−p_A)|vac⟩⟨vac|+|ψ_A⟩⟨ψ_A|`; it retains all hidden lifts and internal register coherence. Define one **candidate** clock increment as the Bures angle `d_A(ρ,σ)=acos(√F(ρ,σ))` and the accumulated local state path length `τ_A=Σ_n d_A(ρ_A(n),ρ_A(n+1))`. For one-excitation states the root fidelity is computable without tracing a giant density matrix: `√F=√[(1−p_A)(1−q_A)] + |⟨ψ_A|φ_A⟩|`. The angle is dimensionless and independent of global quantum phase. It measures locally distinguishable evolution, not externally assigned physical seconds, and is a chosen information-geometric functional rather than an already-derived GR proper time.

**Refinement audit.** Use the same 1,467-site/44,400-edge graph, shell `0.8≤r<1.25`, source-center internal exchange `κ=.45`, and forward E8 family schedule. Each refinement divides local gate angles by `m` and increases the number of sweeps to `8m`, holding total generator action fixed. `core` means all 29 E8 microscopic sites with projected `r<.45`; `shell` contains 94 sites, with hidden multiplicities intact. `Δτ` means source-gate enabled minus free; the whole-system result is the pure-state quantum path length.

| Gate refinement `m` | Free core clock `τ_core` | `Δτ_core` | `Δτ_shell` | Free whole-state clock `τ_all` | `Δτ_all` |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `1.585718` | `−0.003827` | `+0.001114` | `4.914978` | `+0.002751` |
| 2 | `2.726057` | `+0.027620` | `−0.020094` | `10.760936` | `−0.001768` |
| 4 | `3.834275` | `+0.025977` | `−0.014791` | `12.790771` | `−0.000629` |
| 8 | `4.084818` | `+0.023879` | `−0.015595` | `13.263993` | `−0.000174` |
| 16 | **`4.145119`** | **`+0.023249`** | **`−0.015597`** | **`13.379274`** | **`−0.0000445`** |

The coarsest sweep can skip large parts of the state curve, so its apparent elapsed length is much shorter. The finer samples approach a stable intrinsic length despite **different numbers of scheduled gates**. At `m=16`, enabling the local exchange increases the core clock length by about `+0.56%`, decreases the prepared shell clock length by about `−0.34%`, and changes the entire-system path length by about `−0.00033%`. Reversing the arbitrary root-family order gives near-identical fine-step differences (`Δτ_core=+0.023228`, `Δτ_shell=−0.015575`, `Δτ_all=−0.0000443`). This is **redistribution of local distinguishable state change**, not a uniform/source-independent time-dilation law. Neither the spatial distribution of quantum evolution nor a change in the Bures clock of this prepared excitation is automatically gravitational proper time.

**Invertibility/idle controls:** All measured regional clocks advance by exactly zero for an identical pre/post state. At `m=4`, a complete `32`-sweep forward history followed by the signed-inverse `32`-sweep history returns complex amplitudes to maximum error `2.53×10⁻¹⁴`, and yields matching forward/reverse accumulated regional clock lengths within `1.38×10⁻¹²`. Probability norm errors across the entire 1→16 refinement family remain `≤7×10⁻¹³`.

**Decision:** This implements the proposed *state-defined clock* within the existing reversible toy model; it corrects the previous use of the schedule as the clock. It shows that localized interaction redistributes state-change intensity without by itself producing a universal lapse. The local algebra `A`, the distinguishability metric, and the identification of any clock with a material reference system still require physical derivation; in particular, a single transported excitation's local state cannot replace an independently evolving source, a real clock subsystem, or Einsteinian stress-energy. Next compare candidate local clocks from **multilevel Hamming/transport-change histories** and **reversible quantum information geometry** on the same multilattice, then demand clock-ratio invariance across different probes, clock preparations, gate refinement, and spatial lattice refinement. No prescribed `H⁴` lapse or seconds-per-gate should enter.

## 2026-12-01 · Joint spatial/hidden norm versus state-defined causal time

Reproducer: `python phi-transport-e8-h3-causal-norm.py`. The proposed next question is whether the local state-evolution clock and visible spatial transport form a *shared invariant norm*. First isolate the strict geometric fact from a causal claim. Orthogonality of the existing `E8→H3` spatial projector `P3` and its five-dimensional complement `P5` implies for **every root** `r` that `‖P3r‖²+‖P5r‖²=‖r‖²=2`, verified with maximum residual `8.9×10⁻¹⁶` over the 120 antipodal root families. There are **eight distinct visible squared-step-length classes** with multiplicities `(0:2), (0.19098301:12), (0.4145898:20), (0.5:24), (0.5527864:15), (1.0854102:20), (1.30901699:12), (1.4472136:15)`. The projection retains constant full E8 length but reallocates length between visible and hidden directions. This is an exactly known **positive-definite Euclidean** identity, not a derived Lorentzian signature or a physical speed of light.

**Selected time-axis failure.** The earlier one-dimensional `H4` root axis `T` lies within the five-dimensional complement, yielding a split `R8=R3_spatial ⊕ R1_candidate-time ⊕ R4_other-hidden`. Yet **30 of 120 root families have `ΔT=0` and `‖Δx3‖>0`**, while two have zero visible spatial movement. Therefore no finite `c` can make every allowed root hop respect `‖Δx3‖≤c|ΔT|` for this fixed `T`. Among the 90 time-changing families, the distinct visible-speed ratios are numerically `0`, `0.72654253`, `1.73205081`, `3.07768354` (matching golden-angle tangent/cotangent values). Choosing `c*=3.07768354` *after inspecting these ratios* classifies the 120 roots under the trial quadratic Minkowski form `c*²ΔT²−‖Δx3‖²` as **30 spacelike, 24 null, 66 timelike**. That division is a diagnostic of the *chosen* projected axis, not an emergent Lorentz invariant. The 30 H3 directions might instead be adjacency/constraint operations within a spatial slice, but their physical interpretation is open.

**Accepted graph windows.** The exact root-wise `3+5` norm also survives every accepted edge in each finite domain:

| Physical radius `R`, window `W` | Microscopic sites | Root edges | Edges with `ΔT=0` | Mean visible `‖Δx3‖²` | Mean hidden `‖Δu5‖²` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `2,1.5` | 1,467 | 44,400 | 12,060 | `0.789804` | `1.210196` |
| `2.5,1.75` | 5,453 | 216,990 | 57,390 | `0.791881` | `1.208119` |
| `3,2` | 18,173 | 854,372 | 224,940 | `0.784274` | `1.215726` |

Each pair of last columns sums to exactly `2` within numerical precision. These are larger finite windows, **not** geometric lattice-spacing refinement. The differing mean visible contributions show that a globally constant microscopic norm does not imply a fixed visible transport rate or causal clock.

**Actual reversible scheduled histories.** Use the 1,467-state graph's 120 family matchings with a prepared spatial shell, two routing-bit preparations and source label 0 or 1, retaining every hidden lift and the origin register-exchange control. Each active root traversal changes site but not either of the two internal register bits; the explicitly imposed local source exchange changes **both** bits but has zero spatial displacement at that instant. The one-sweep root permutations reverse exactly after eight sweeps (`0` failed inverse states across all eight tested cases). For three forward-order source preparations:

| Prepared cohort | Active traversals, eight sweeps | Candidate-time forward | Candidate-time backward | Candidate-time unchanged | Mean visible squared step |
| --- | ---: | ---: | ---: | ---: | ---: |
| Source bit 0, exchange **off** | 47,237 | 17,239 | 17,259 | 12,739 | `0.790127` |
| Source bit 0, exchange **on** | 41,837 | 15,320 | 15,298 | 11,219 | `0.796618` |
| Source bit 1, exchange **on** | 55,240 | 20,166 | 20,169 | 14,905 | `0.780731` |

The corresponding mean hidden squared steps are `2−visible`, i.e. `1.209873`, `1.203382`, and `1.219269`. Reversing the arbitrary family ordering changes the active traversals and split but preserves the exact root norm and exact inverse. There is **no monotone progression of the candidate `T` coordinate** even in a strictly reversible forward schedule; indeed the forward/backward projected-time counts nearly cancel. The prescribed register coupling can redirect prepared histories, but its sign and the observed visible/hidden allocation depend on source-label preparation.

**Can the observed state change be used in the same norm?** Not automatically. For a pure site-basis root hop `|u⟩→|v⟩`, the full global Fubini–Study/Bures state angle is always `π/2` because the basis states are orthogonal, regardless of the root's visible step length; it **includes** movement and cannot also serve as an independent internal clock without double counting. The internal source/routing register does not change at all for an ordinary root hop, so its own Hamming and Bures clock increments are zero even though the spatial step can take eight values. With unit spatial conversion coefficient, `d_FS²+‖Δx3‖²` ranges from `2.467401` to `3.914615`; no *positive* constant spatial coefficient makes it invariant across all families because `d_FS=π/2` is fixed while `‖Δx3‖²` varies. A root's hidden five-dimensional geometric displacement is also not automatically its independent quantum clock-state change. This is a **negative test of two naive clock identifications**, not a universal impossibility theorem for multilattice clocks. The user's full two-level 16-bit Hamming address structure has **not yet** been instantiated; the two register bits here form only a deliberately minimal control.

**Decision:** The multilattice does provide a constant full norm of possible primitive actions, and it is legitimate to investigate *partitioning* that norm between visible transport and hidden evolution. But the selected H4 `T` direction and an uncalibrated local-state Bures length do **not** yet give the state-defined causal clock required to turn that identity into a Lorentzian spacetime interval. A productive next model must explicitly identify independently evolving clock-state degrees of freedom within the hidden fiber, distinguish spatial-slice constraints from time-oriented transport actions, and test a joint norm against **both** causal-orientation constraints and probe-independent clock ratios. The common `c` must be derived or independently falsified, not chosen by taking the largest root slope. No prescribed metric, source mass, Schwarzschild lapse, or SI `G` was inserted or inferred.

## 2026-12-01 · Total informational displacement, not two independently counted clocks

**New hypothesis from Chris:** Perhaps the invariant is *total informational displacement* of the evolving joint state, and spatial transport and local clocks are complementary projections of that one displacement. This improves the preceding simplistic `dℓ_clock²+‖dx‖²` proposal: a full quantum state also carries relative phases and correlations, and counting local distinguishability changes separately can double count information. Distinguish accumulated path length from endpoint displacement: a reversible history can accumulate nonzero state-path length and yet return to its initial state.

Reproducer: `python phi-transport-e8-h3-total-information.py`. For a normalized pure joint state `|Ψ⟩`, define the global projective Fubini–Study metric `dI²=⟨dΨ|dΨ⟩−|⟨Ψ|dΨ⟩|²`. Under a time-independent Hermitian **group-action generator** `G` and dimensionless action parameter `α`, `|Ψ(α)⟩=exp(−iαG)|Ψ(0)⟩`, the instantaneous informational path speed is `dI/dα=ΔG=√[⟨G²⟩−⟨G⟩²]`. Since `G` is conserved, its variance is constant along that particular autonomous history, so the *continuous-limit path length* over `A` units of group action is exactly `I_path=A ΔG`. This is a mathematical quantum-information result, **not** a physical time conversion or an assertion that `ΔG` is the same across different states or sources.

**Source comparison and exact explanation.** In the coherent E8 schedule's palindromic Trotter limit, use `G_0=.045 Σ_edges L_edge` and `G_κ=G_0+.45 V_origin`, where `V_origin` exchanges the internal `|01⟩` and `|10⟩` labels of a mobile excitation *only at the origin*. The initial shell state is supported at spatial radii `0.8≤r<1.25`, excluding the origin, so **`V_origin|Ψ_shell⟩=0` exactly**. Consequently `G_κ|Ψ_shell⟩=G_0|Ψ_shell⟩`, and both initial generator expectations and variances agree. The conservation of variance under *each* fixed generator proves equal whole-state information path speeds and equal limiting path lengths for this preparation, even though their later local state distributions and paths differ.

| Initial preparation | Free `ΔG` | Source `ΔG` | Free total FS path `8ΔG` | Source total FS path `8ΔG` |
| --- | ---: | ---: | ---: | ---: |
| Launch shell, origin empty | `1.677177642` | `1.677177642` | **`13.417421133`** | **`13.417421133`** |
| Pure origin `|01⟩` | `0.697137002` | `0.829759001` | `5.577096019` | `6.638072009` |
| Half shell + half origin | `3.108856252` | `3.102806824` | `24.870850014` | `24.822454594` |

**This is a conditional invariant, not universal information conservation across arbitrary interactions.** The source can increase or decrease the total informational speed for different preparations. The `m=16` palindromic finite-gate estimates for the shell (`13.379274` free, `13.379229` coupled) are approaching the proven common continuous limit `13.417421`. The finite-gate approximation is still too coarse to equal the limit exactly. Endpoint information distance is **not** total path length: for the `m=16` shell the initial/final Fubini–Study angle is only about `0.5820` (free) or `0.5812` (coupled), even though each trajectory accumulated around `13.38` radians of state-path length. For origin `|01⟩`, the measured path lengths are `5.5103` and `6.5819`, whereas endpoint distances are only `0.1059` and `0.4524`.

**Exact projected-fiber information-metric decomposition.** On the 1,467-site accepted graph, the visible H3 projection has **691 unique spatial positions**, with up to **five** microscopic E8 lifts at one visible position. For each projected site `X`, group *all* its hidden lifts and four internal labels into an unnormalized conditional vector `Ψ_X`, define `p_X=⟨Ψ_X|Ψ_X⟩`, `χ_X=Ψ_X/√p_X`, and phase connection `a_X=Im⟨χ_X|dχ_X⟩`. For a normalized full-support state, the total FS tangent metric has the **exact positive decomposition**

`dI² = (1/4) Σ_X (dp_X)²/p_X  +  Σ_X p_X ds_FS²(χ_X)  +  Var_{p_X}(a_X)`.

These are respectively (i) **visible-site occupancy Fisher information**, (ii) **hidden-lift/internal conditional quantum change**, and (iii) **relative phase change between projected fibers**. The phase variance is essential and cannot be silently discarded or called proper time. Direct numerical evaluation on a fixed-seed, complex full-support state and its Hermitian-generator tangent gives:

| Generator | Visible occupancy Fisher | Conditional hidden/internal FS | Relative fiber-phase variance | Sum = direct total FS metric |
| --- | ---: | ---: | ---: | ---: |
| Free | `0.007015461` | `0.292419557` | `1.662619303` | `1.962054320` |
| Source enabled | `0.007015461` | `0.289033338` | `1.660773534` | `1.956822333` |

Maximum decomposition residual is `7.2×10⁻¹⁵`. The prescribed local source exchange leaves visible occupancy's *instantaneous derivative* unchanged in this example while altering conditional hidden/internal and phase contributions. Later visible transport may respond through interference. This split is an identity in **quantum state-space geometry** and is not numerically or physically identical to the Euclidean `‖P3r‖²+‖P5r‖²=2` root projection norm; deriving the mapping between these two norms is a distinct open step.

**Decision:** Total informational *path* displacement is a coherent candidate for the norm from which relative local clocks and transport could be extracted. It is reversible, internally defined by state evolution, and it explains exactly why the previous shell's whole-state clock remained essentially unchanged while local-clock values redistributed. But the equality is state-preparation-specific, not Einsteinian time dilation, and the three-sector quantum split shows why reducing everything to `space²+clock²` without phase/fiber terms is premature. The next falsifiable criterion is a **universal relational conversion** from full information geometry to spatial/causal measures—consistent across distinct clock subsystems, source preparations, gate refinement, and genuine lattice refinement—without inserting `c`, a lapse, or an external force profile.

## 2026-12-01 · Retain full H4: 4+4 norm, isotropy and joint information

Reproducer: `python phi-transport-e8-h4-total-information.py`. Rather than choosing a candidate time axis within H4 and down-projecting to H3 *before* transport, retain the complete orthogonal `E8 → H4(visible 4D) ⊕ hidden 4D` Coxeter projection. No visible H4 coordinate is yet identified as physical time; its form remains **Euclidean positive definite**, not Minkowski `3+1`. Run complete E8 root-neighbor scheduled matchings on **H4/perpendicular4 spherical cut-and-project domains**, preserving all microscopic E8 positions and four internal state labels. The code imports the same Hermitian partial-edge gates and whole-state Fubini–Study information metric as the H3 controls.

**Golden H4 root norm.** All 240 E8 roots have total squared norm `2` and project onto two H4 root-length shells, each with 120 roots (or **60 antipodal root families**):

| H4 visible squared root step | Hidden-4 squared root step | Root families |
| ---: | ---: | ---: |
| `0.5527864045` | `1.4472135955` | 60 |
| `1.4472135955` | `0.5527864045` | 60 |

The outer/inner **length** ratio is `1.61803398875≈φ`, and the `4+4` norm identity is verified to maximum residual `1.34×10⁻¹⁵`. This is the exact projection counterpart to the `3+5` H3 identity, without already discarding one H4 direction into a chosen temporal/hidden bundle.

**Finite H4 accepted graphs and projection injectivity.** The full projected H4 position is unique for every E8 lattice site tested, even though the perpendicular 4D coordinates remain geometrically meaningful:

| H4 radius `R`, perpendicular window `W` | E8 microscopic sites | Undirected E8 root edges | Distinct projected H4 sites | Maximum exact projected multiplicity |
| --- | ---: | ---: | ---: | ---: |
| `1.5,1.5` | 961 | 24,240 | 961 | 1 |
| `2,1.5` | 1,681 | 62,880 | 1,681 | 1 |
| `2,2` | 5,281 | 228,720 | 5,281 | 1 |

Coordinates were grouped to `10⁻⁹` numeric projection precision; finite-window injectivity is **observed**, not yet proven for the infinite E8 lattice. On the **same 1,681-site H4-accepted graph**, down-projecting to the previously chosen H3 subspace yields only **691 visible XYZ positions**, with up to **seven** distinct microscopic E8 states on one H3 site. Retaining H4 therefore preserves visible distinctions that the H3 slice collapses. It does not remove or trivialize the perpendicular 4D internal geometry; it changes the observation algebra and what is hidden.

**Angular equidistribution using the exact same E8 edges.** Normalize projected root directions and weight by all accepted root edges. Against ideal uniform spherical even moments, maximum error over 128 fixed-seed probe directions is:

| Even angular moment | Full H4 error | H3 projection of the **same** accepted root edges |
| ---: | ---: | ---: |
| 2 | `1.7×10⁻¹⁶` | `2.8×10⁻¹⁶` |
| 4 | `1.1×10⁻¹⁶` | `2.2×10⁻¹⁶` |
| 6 | **`9.7×10⁻¹⁷`** | `0.004105` |
| 8 | **`7.6×10⁻¹⁷`** | `0.007662` |
| 10 | **`7.6×10⁻¹⁷`** | `0.010599` |
| 12 | `0.00022069` | `0.013321` |

Both second-moment covariance eigenvalue ratios are `1` to floating-point precision. H4 preserves angular isotropy through **degree 10**, with the first detected deviation at degree 12; H3 develops anisotropy at degree 6. This is a substantial **discrete geometric advantage** of retaining full H4, consistent with its higher-order symmetry. It is a test of the root-direction measure, **not** the Lorentzian light cone or state-dependent gravitational lensing.

**The same total information norm under two projections.** Take one identical fixed-seed full-support joint quantum state on the 1,681-site graph and one identical infinitesimal tangent `−iG|Ψ⟩` from the same scheduled E8 generator. Decompose its exact whole-state Fubini–Study norm as `visible occupancy Fisher + conditional hidden/internal quantum change + relative projected-fiber phase variance`, first grouped by H3 coordinates, then by full H4 coordinates:

| Observable partition (source off) | Visible occupancy Fisher | Conditional hidden/internal FS | Relative phase variance | Whole-state FS metric |
| --- | ---: | ---: | ---: | ---: |
| H3, 691 visible sites | `0.007126205` | `1.048403094` | `0.834725294` | **`1.890254594`** |
| H4, 1,681 visible sites | `0.018877207` | `0.107675696` | `1.763701692` | **`1.890254594`** |

With the local source gate enabled, both projections again give identical total squared FS norm `1.893127030`, despite different component allocations. The decomposition residual is at most `3.2×10⁻¹⁵`. **Projection changes where the information appears, not the full joint state or its information norm.** Importantly, what becomes visible as an additional H4 coordinate is not simply a replacement for clock time: conditional hidden quantum change and relative phases must still be accounted for.

**Scheduled dynamics, not only static geometry.** The H4 spherical `R=2,W=1.5` graph has 6,724 joint basis states (1,681 sites × four internal labels). All rewind exactly after eight source-enabled full-swap sweeps (`0` inverse failures). A coherent source-exchange test on a uniform four-dimensional shell of 120 starting sites yields the common source-free/source-coupled **continuous-limit** global information path length `14.663096535` over eight units of group action, because the initial shell excludes the interaction center and both fixed generators have the same initial variance. Finite palindromic schedules approach this result: at gate refinement `m=16`, measured lengths are `14.606609` free and `14.606557` coupled, with final probability-norm errors below `8×10⁻¹³`.

The **static** H4 edge set is isotropic but a coarse **ordered schedule** need not be. The free four-dimensional spatial covariance eigenvalue ratio decreases from `1.243019` at `m=1` to `1.004710` at `m=4` and `1.000277` at `m=16` when link angle is divided by `m` and sweep count multiplied by `m` at fixed total action. Thus the same symmetric Trotter refinement restores effective isotropy.

For a state-defined local clock (regional Bures path length) at `m=16`, the prescribed source interaction changes the single-site H4 origin/core clock by `+0.325901`, the launch shell's by `+0.066878`, the inner region's by `−0.046778`, and the **whole-state** path length by only `−0.0000521`. The mean projected **four-dimensional radius** shifts **outward** by `+0.010228` for this preparation. These are **prepared-state scattering effects**, not a universal gravitational force or time dilation. The H4 core here contains just the origin site, whereas the prior H3 core had 29 sites: component magnitudes between the two models cannot be equated without matching observation regions.

**Decision:** Full H4 is a notably better symmetry carrier than the preselected H3 slice: it retains projected site identities and exact angular isotropy through degree 10, while supporting reversible, norm-conserving state transport and a projection-independent full quantum information metric. It does **not** by itself produce a causal arrow, Lorentzian signature, a universal `c`, source-generated lapse, inward gravity, or Newton's `G`. A concrete next test is an **observer-/state-defined `3+1` foliation of H4** derived from independently evolving clock registers, testing whether local clock/transport ratios transform consistently across different H4 axes and source preparations while the total informational norm remains coherent. Do not impose a Minkowski interval by relabeling the positive-definite H4 coordinate metric.

## 2026-12-01 · H4→H3 clock foliation: conditional Lorentz form and exact no-go

Reproducer: `python phi-transport-e8-h4-causal-foliation.py`. The question is whether the complete positive-definite `H4` root algebra, coupled to the total Fubini–Study information norm of the reversible state evolution, **derives** an observer-dependent `3+1` Lorentzian causal metric. A clean answer requires separating what symmetry fixes from what needs a new clock/cause constraint. The code audits the full reflection-invariant symmetric-tensor space, a chosen root-aligned clock direction, covariance under H4 observer rotations, and actual information-state flow.

**Exact symmetry constraint (numerically certified).** Normalize all 240 projected E8 roots in H4, identify antipodes and the two golden radial shells, yielding **60 unique projective root lines**. For each line `r` build the 4D reflection `R_r=I−2rrᵀ`. Solve the homogeneous constraints `R_rᵀ g R_r=g` on the ten entries of a symmetric 4×4 tensor `g`. The linear system has **rank nine / nullity one**, with smallest nonzero singular value `8` and null singular value `2.4×10⁻¹⁵`; its invariant space is `span{I₄}`. Therefore **no nondegenerate Lorentzian metric can be invariant under the entire H4 reflection group**. This agrees with the elementary fact that a positive-definite orthogonal pullback of the E8 norm cannot introduce a negative direction; the projective quantum information metric is likewise nonnegative.

**Clock direction and H3 stabilizer.** Choose a normalized H4 root-axis `u` as a **hypothetical orientation selected by a clock state**. Exactly **15 projective root lines (30 oriented H3 roots)** are perpendicular to `u`. Their reflections fix `u` and generate the spatial H3 stabilizer. The corresponding symmetric-tensor invariance equations have **rank eight / nullity two**, with two null singular values below `5.3×10⁻¹⁵`. Because both `P_∥=uuᵀ` and `P_⊥=I−uuᵀ` are H3-invariant and linearly independent, they span the full allowed two-parameter metric family:

`g(u)=a P_⊥+b P_∥`.

If one separately postulates **positive spatial and opposite-sign clock sectors**, `a>0,b<0`, it has Lorentz signature `(3,1)`. In dimensionless equal-magnitude units `a=1,b=−1`, the candidate `g=I−2uuᵀ` has eigenvalues `(-1,+1,+1,+1)`. H3 invariance residual is `3.4×10⁻¹⁵`. But a generic H4 reflection does **not** preserve that *fixed* metric (maximum measured component violation `1.720`); instead the **family** is covariant, `R g(u) Rᵀ=g(Ru)`, with residual `1.1×10⁻¹⁵`. Finite H4 rotations between observer choices are **not** continuous Lorentz boosts. This exact H3 root-line stabilizer depends on a **special root-aligned** choice: a fixed-seed generic H4 direction has *zero* exactly perpendicular root lines and no corresponding exact H3 reflection stabilizer. The sign of `b` and the `|b|/a` clock/space calibration are not fixed by H4 or H3 symmetry. The metric form is therefore a **conditional derivation**, not the physical Lorentz metric derived from state dynamics.

**Direct quantum-information no-go.** For a state family with H4 position-dependent phases `exp(i k·X)|Ψ⟩`, the Fubini–Study metric in the four phase-gradient parameters is exactly the positive positional covariance `C=Cov_Ψ(X)`. For the symmetrical 120-site radial shell on the H4 accepted graph, `C=0.361803398875 I₄` to `≈10⁻¹⁵`; all four eigenvalues are positive. Positive state-information geometry and positive projected E8 geometry alone cannot generate a Lorentzian minus sign by linear restriction or projection.

**Attempt to derive the clock axis from the evolving state.** The observable 4D transport flow is `v=d⟨X⟩/dα`, with `α` a dimensionless group-action parameter. A real, symmetric shell has **zero** instantaneous visible flow, `‖v‖=0`, but a strictly positive global informational path speed `ΔG=1.832887067`. Therefore a time direction defined only from motion `u=v/‖v‖` is **undefined for a state that genuinely evolves internally**. Preparing phase gradients `exp(i k u·X)` *does* select a direction: for `k=.25,.5,.8,1.2`, the measured visible-flow vectors align with the prepared H4 axis to floating-point precision, with speeds `0.099397`, `0.194843`, `0.298925`, `0.410914`. Three other H4 root axes give the same `k=.8` flow magnitude and perfect alignment, confirming discrete rotational covariance. This flow orientation was **prepared** by the phase gradient; it was not independently generated by the clock. Different phase gradients change the ratio `‖v‖/ΔG` from `0` to `0.2512`, so it is not a universal causal speed.

**A genuinely derived information-flow bound.** The Robertson uncertainty relation, for every projected linear position observable `A=a·X`, gives `|a·v|=|i⟨[G,A]⟩|≤2 ΔG √(aᵀ C a)` in units with the group-action parameter dimensionless. With invertible `C`, maximizing over `a` proves the **exact inequality**

`vᵀ C⁻¹ v ≤ 4 (ΔG)²`.

Thus `β_info=√(vᵀC⁻¹v)/(2ΔG)∈[0,1]` is a **derived dimensionless normalized information-flow fraction**; one can algebraically define a nonnegative residual `σ_info²=(ΔG)²−(1/4)vᵀ C⁻¹v`. For the same five H4 shell probes with phase gradients `0,.25,.5,.8,1.2`, the measured `β_info` values are respectively `0`, `0.045301`, `0.090121`, `0.142582`, `0.208822`. This is the first exact **inequality between total state-evolution information and the observer's spatial flow** in this experiment. It is an uncertainty relation with a state-dependent covariance, **not a physical invariant speed `c`** or a proof of equality for causal/null modes. In the full visible H4 space its algebraic cone has **one informational scalar plus four spatial components**; identifying one H4 direction as the state clock to yield physical `3+1` requires an additional constraint. The covariance `C` here is the *wavepacket's global uncertainty*, not a local gravitational spacetime metric.

**Decision / precise remaining axioms:** The group's representation theory gives a firm conditional chain `H4 → root-aligned clock direction → H3 spatial stabilizer → two-coefficient metric`, and a causality-like **information-flow bound** follows rigorously from quantum state evolution. Yet neither full H4 nor positive information geometry selects (i) a clock axis for a spatially resting but internally evolving state, (ii) an **opposite causal metric sign**, or (iii) a **universal clock/space conversion factor**. Reversibility alone is not sufficient: ordinary Euclidean unitary transport is also reversible. A defensible next microscopic extension needs independently evolving *local clock-state registers* embedded in hidden fibers, an oriented relational constraint coupling their changes to transport, and tests of identical clock ratios for differently prepared observers, including rest states. No Lorentz boosts, source-dependent Einstein lapse, universal `c`, or Newtonian `G` have been derived here.

## 2026-12-01 · Independently evolving local clocks: the rest-clock test

Reproducer: `python phi-transport-e8-h4-independent-clocks.py`. Attach to **each** accepted E8 site (i) an independent two-state quantum clock, initially in an equatorial superposition, and (ii) a separate hierarchical 16-bit Hamming clock with two 8-bit locality levels and eight reversible two-bit GF(2) rotors. The qubit's local on-site rotation is `U_z(ω_x)` with model angle `ω_x`, producing actual local Fubini–Study (FS) changes; the Hamming clock is advanced by the bijection `(a,b)→(b,a⊕b)` for each two-bit rotor. Both transformations have explicit exact inverses. A **site-local extra qubit** is an internal clock degree of freedom, *not yet* a geometric realization of the four hidden H4-perpendicular coordinates. Projected visible/hidden positions are used to test how specified spatial **rate profiles** affect the clock field.

**Exact multiscale reversible clock audit.** Exhaustive tests of **all 65,536** 16-bit words confirm that one reverse step undoes one forward step, and every word returns after three forward steps. For the homogeneous patterned 16-bit word used at every site, actual changed-bit counts in the first three steps are `(low8,high8,whole16)=(6,5,11),(5,5,10),(5,6,11)`. Thus the cumulative three-step Hamming clock length is `(16,16,32)`, while instantaneous rates of the subclocks differ. No increment was assigned merely because an update was scheduled. The quantum clock's FS distance is `arccos |⟨χ_before|χ_after⟩|`; for equatorial `U_z(.31)`, this is `.155` radians per local update, or **1.86 radians of measured FS path length after 12 updates**. These Hamming and FS lengths are genuinely different measures of distinguishable state change; no universal translation between them follows without an additional norm/calibration rule.

**Visible and hidden edge orientation.** On the existing E8 graph define the explicit diagnostic `J_{X,U}=(1/N_edges) Σ_{(a,b)} Im(z_a* z_b)(ΔX,ΔU)`, with local coherence `z_x=2 χ_{x,0}* χ_{x,1}` and visible/hidden projected E8-root edge steps. This is a **phase-coherence orientation proxy, not a physical conserved transport current**—one would need an interacting Hamiltonian and continuity equation to promote it to one. On two tested spherical acceptance windows:

| Domain | Clock preparation or on-site angular-rate profile | Visible `‖J_X‖` | Hidden `‖J_U‖` |
| --- | --- | ---: | ---: |
| `R=1.5,W=1.5`, 961 sites, 24,240 edges | synchronized equatorial clocks | `5.9×10⁻¹⁸` | `6.2×10⁻¹⁸` |
| Same | initial hidden phase gradient `0.8 m·U` | `2.0×10⁻⁷` | **`0.18754`** |
| Same | initially uniform, hidden rate `ω=.31+.04 m·U` | `5.77×10⁻⁹` | **`0.11726`** |
| Same | initially uniform, visible rate `ω=.31+.04 n·X` | **`0.11726`** | `5.77×10⁻⁹` |
| `R=2,W=1.5`, 1,681 sites, 62,880 edges | synchronized equatorial clocks | `6.1×10⁻¹⁸` | `6.0×10⁻¹⁸` |
| Same | initial hidden phase gradient `0.8 m·U` | `1.87×10⁻⁷` | **`0.18203`** |
| Same | initially uniform, hidden rate `ω=.31+.04 m·U` | `5.33×10⁻⁹` | **`0.11371`** |
| Same | initially uniform, visible rate `ω=.31+.04 n·X` | **`0.12081`** | `6.21×10⁻⁹` |

Here `m` and `n` are normalized example root-projection directions **chosen by the experimenter**; the hidden- or visible-coordinate-dependent clock rates are **imposed microscopic profiles**, not self-generated gradients. The tiny cross-channel responses are retained as finite-window/numerical residuals, not asserted to vanish identically. A further **16-direction, fixed-seed non-root-axis stress test** at phase-gradient magnitude `.48`, in both visible-to-hidden and hidden-to-visible orientations, gives maximum cross-channel/primary-channel ratios `4.30×10⁻⁸` for the 961-site window and `4.09×10⁻⁸` for the 1,681-site window. The primary response aligns with each prepared axis to floating-point precision. Crucially, the entirely homogeneous clock field has **nonzero local FS evolution yet zero spatial phase orientation** in both H4 and hidden 4D. Locally measurable clock change does **not** by itself choose a causal axis in the H4 geometry.

**Local source control and reversibility.** Add an independently toggling source bit, conditional reversible `U_x(.17)` on the **origin clock qubit** plus a reversible origin word-bit flip. Twelve forward steps, then twelve exact inverses, recover the clock spinors to maximum error `1.3×10⁻¹⁵` and all 16-bit words/source bits exactly. The origin FS clock path grows from `1.860000` to **`1.996547`**, a local difference of **`+0.136547`**; the other 1,680 qubit-clock paths do not change at all, since no intersite clock coupling was included. This gate is an artificial local intervention, **not independently characterized positive source rest-energy**, and the zero remote effect cannot be construed as a measured gravitational field.

**Decision:** The **rest-clock obstruction is repaired** at the microscopic level: a local state can advance reversibly at rest without probe displacement. But the **causal-orientation obstruction survives**: invariant synchronous clocks furnish a scalar clock reading, not a preferred H4 axis, and even imposed hidden-sector gradients remain almost entirely in the hidden response. The next specific missing interaction is a *reversible, local hidden-clock ↔ visible-transport coupling* whose continuity law can be derived, whose spontaneous or matter-selected orientation survives changing the prepared axis, and whose clock/space conversion is preparation-, window- and refinement-independent. Neither Lorentzian signature nor physical `c` or gravity emerges merely from appending ticking registers.

## 2026-12-01 · Time-crystalline source candidate, local relay and exact traversal multiplicity

Reproducer: `python phi-transport-e8-h4-time-crystal-source.py`. The proposed persistent matter source should sustain a **collective periodic internal observable**, and its local clock should be tied to its own reversible evolution. But distinguish a generic periodically cycling rotor from a **time crystal**, which requires broken time-translation symmetry and a robust subharmonic many-body response. The equilibrium closed-system ground-state/canonical-ensemble no-go theorem is Watanabe–Oshikawa ([arXiv:1410.2143](https://arxiv.org/abs/1410.2143)); the non-equilibrium discrete Floquet time-crystal criterion is developed by Else–Bauer–Nayak ([arXiv:1603.08001](https://arxiv.org/abs/1603.08001)) and Khemani–Lazarides–Moessner–Sondhi ([arXiv:1508.03344](https://arxiv.org/abs/1508.03344)). We test **two separate layers**, not a completed microscopic gravitational Hamiltonian.

**Finite-size collective temporal-order benchmark.** Ten spin-½ internal source modes are evolved with reversible disordered nearest-neighbor Ising phase gates and imperfect global transverse rotations. A separate **internal three-state rotor** controls which of its three local actions applies the Ising/Floquet cycle, so the full bookkeeping map is autonomous: the prepared driver state participates in the reversible state. The driver observable repeats after three elementary actions; the candidate collective source magnetization oscillates at **six elementary actions** (the period-doubled subharmonic). This is still a particular **internally programmed non-equilibrium drive**, not spontaneous time-crystalline order arising from a time-independent equilibrium Hamiltonian, and a 10-spin experiment cannot certify a thermodynamic phase.

For 96 complete internal-driver cycles, define the late-time order diagnostic `Q=(1/N)Σ_{n=48}^{96}(-1)^n⟨M_z(n)⟩` (magnetization averaged over ten source spins). Keep the fixed-seed Ising disorder and pulse errors while comparing an interacting source to the **exact same uncoupled-spin control**:

| Imperfect rotation parameter `ε` | Uncoupled `J=0`: late `Q` | Interacting `J=1`: late `Q` |
| ---: | ---: | ---: |
| `0` (perfect flip) | `1.000000` | `1.000000` |
| `0.06` | `−0.158086` | **`0.976451`** |
| `0.12` | `0.015054` | **`0.845645`** |

Under error `ε=.08`, **five independent fixed-seed disorder instances** yield late interacting `Q` between **`0.93015` and `0.95370`**, while uncoupled controls are between approximately `−0.00946` and `−0.00125`. A single-spin-flipped initial source still has positive late `Q=0.46664` (not normalized to its smaller initial magnetization). In extended **384-Floquet-cycle controls**, late `Q` remains **`0.95543`** at interacting `ε=.08` and **`0.85757`** at interacting `ε=.12`, while the free-spin `ε=.08` value is **`0.00558`**. Complete 288 elementary-action forward histories rewind with worst spinor-amplitude error below `1×10⁻¹³`; the extended controls rewind as well. These data satisfy a **finite-size, perturbation-resistant period-doubled diagnostic** but establish neither infinite-size stability nor dynamical spontaneous symmetry breaking.

**Separate reversible E8 source relay.** To investigate how a cycling source could change *remote* clocks, encode a classical two-phase source order bit controlled by the same order-three rotor, giving a designed six-action source order period. Propagate the local field across the existing `R=2,W=1.5` accepted E8 graph (1,681 sites and 62,880 undirected root edges), using exactly invertible local modular shears on two registers `a_x,b_x`:

`a_origin ← a_origin + s;  a_x ← a_x + Σ_{y~x} b_y;  b_x ← b_x + Σ_{y~x} a_y  (mod p)`.

The inverse subtracts these updates in reverse order. Local clock qubits rotate through model angle `.31+κ 1_{(a,b)≠(0,0)}`. Importantly, this classical source bit is **not** a measurement or backreaction of the 10-spin quantum source; the layers are independent benchmarks. The coupling `κ` and the clock-rate response are explicitly **imposed**, not derived from rest mass or conserved energy. Every 36-step relay history—including all 1,681 qubit clocks—rewinds with maximum amplitude error `1.1×10⁻¹⁵`, with exact modular register recovery. A separate **five-alphabet test with random nonuniform initial fields**, random local clock phases and a different initial driver phase also rewinds exactly after 12 forward and 12 inverse actions for `p=2,3,5,7,11`, with clock-amplitude errors below `1.1×10⁻¹⁵`.

**A particularly revealing exact E8 multiplicity.** Count all directed **two-edge paths from the origin** in this finite root-neighbor graph, without early modular reduction. Every site in each shortest-path shell has identical two-hop multiplicity:

| Graph distance from origin | Sites | Distinct length-two paths from origin per site |
| ---: | ---: | ---: |
| 0 | 1 | **240** |
| 1 | 240 | **56** |
| 2 | 1,440 | **14** |

These are computed directly from the same 62,880 E8 edges, not inferred from an infinite lattice theorem. The multiplicity **14** gives a concrete mechanism for aliasing in multilattice local transport: **modulo 2 or modulo 7, all second-shell length-two contributions cancel**, whereas modulo 3, 5 or 11 they survive. The full reversible relay confirms the predicted difference: with 36 actions, binary `p=2` and `p=7` cases never activate sites beyond graph distance 1; `p=3,5,11` reach **all 1,681 sites**, including graph distance 2. Every active site respects the finite two-shear causal support bound. This is a discretization/representation effect of action counting and path multiplicity, **not a physical value for a force constant**.

**Relational clock consequences and sign test.** An isolated clock makes FS path length `5.58` radians over 36 local actions. With `p=2`, `κ=+.08`, the origin clock records `6.30`, nearby H4 sites (`0<r<1`) record mean `6.18`, intermediate sites (`1≤r<1.5`) mean `5.665714`, and outer sites remain `5.58`. Under `κ=−.08`, corresponding readings are `4.86`, `4.98`, `5.494286`, `5.58`. Thus an apparent local acceleration **or** slowing of clocks can be selected merely by changing the sign of an **input coupling**—we have not derived the sign of gravitational redshift. With positive `κ` and multiplicity-preserving `p=3,5,11`, outer-shell clock lengths increase instead to `6.28`, `6.833333`, `6.893333`. The shape and reach are **alphabet-dependent**, not universal geometry. Clock path length is a legitimate state-change metric but is still **not identified with physical elapsed proper time**.

**Decision / next genuinely missing bridge:** A robust collective periodic source is plausible in a non-equilibrium reversible model; its interaction needs to create clock changes through strictly local transport, and **E8 traversal multiplicities materially alter that propagation**. But the constructed period-six classical source is an engineered oscillator, the ten-mode source is only a finite-size Floquet benchmark, and the two have **not been coupled into one energy-accounted unitary model**. An internal driver also requires its own finite work/energy bookkeeping: an ideal indefinitely acting rotor must not silently serve as a free external energy reservoir. Next build one joint reversible source–clock–carrier Hilbert space (or a clearly identified classical limit) with local conservation and backreaction, then test persistent subharmonic order, source-generated remote clock ratios, and a preparation/refinement-independent sign and spatial profile. No claim of Lorentzian signature, physical `c`, `G`, or gravitational time dilation yet.

## 2026-12-01 · Unified quantum source, E8 orthoplex carrier and stationary clocks

Reproducer: `python phi-transport-e8-h4-unified-source-clock.py`. Rather than reading a quantum source's magnetization and feeding that expectation into a separate classical cellular automaton, place **ten interacting source spins, a single E8-position carrier and two independently anchored quantum probe clocks in ONE joint Hilbert space**. The carrier transport modifies source/clock state *coherently* through conditional Hamiltonian interactions. This experiment explicitly distinguishes (A) a closed **time-independent, energy-conserving Hamiltonian** from (B) a fully joint **internally driven Floquet unitary** that retains time-crystal-like behavior but still needs an explicit physical work reservoir. This is a genuine quantum unification of the components, **not yet** the stronger unification of energy-conserving, spontaneously time-crystalline matter and geometry.

**The 16-site E8 cross-polytope hidden in the 14-path result.** Within the same 1,681-site `R=2,W=1.5` full E8 root-neighbor graph, choose the origin `o`, any nonadjacent second-hop target `ō`, and the **14 shared root neighbors** connecting them. The induced graph of these **16 actual E8 sites** has exactly **112** E8-root edges, uniform vertex degree **14**, and precisely **eight nonedges**, which pair the sites into eight geometrical opposites. In the original **eight-dimensional** E8 embedding all 16 vertices lie on an exact radius-one cross-polytope centered halfway between `o` and `ō`: all opposite vertex pairs have identical sum and the eight representative radial axes have orthonormal Gram matrix (max observed numerical error **0** in exact doubled coordinates). Its adjacency matrix is

`A = J₁₆ − I₁₆ − P`, where `P` swaps the eight opposite pairs.

Consequently `spec(A)={14 (×1), −2 (×7), 0 (×8)}`. The unperturbed local quantum hopping generator `A` has the exact **perfect-transfer identity**

`exp(−i (π/2) A)|o⟩ = −|ō⟩`, and `exp(−i π A)=I`.

Transfer fidelity is `0.9999999999999989` and whole-gate revival residual `6.68×10⁻¹⁵` numerically. This is a strict, independent explanation of coherent **14-path** reinforcement and exact antipodal recurrence, derived from the E8 graph itself. It is **not** by itself a many-body time crystal: a commensurate finite-system quantum revival is insufficient for spontaneous temporal-order breaking.

**A. Closed, energy-conserving joint Hamiltonian.** Attach fixed probe-clock qubits at `o` and `ō`. The one-carrier position space has 16 modes; ten internal source spins contribute `2¹⁰`, and the two clock qubits contribute `2²`, for **65,536 complex amplitudes**. Use one constant Hermitian generator

`H = H_source(Ising+transverse X) + 0.5 A_carrier + H_clock(ω₀=.31,ω₁=.27) + λ Z_source,0 ⊗ |o⟩⟨o| + κ (|o⟩⟨o| Z_clock,0 + |ō⟩⟨ō| Z_clock,1)`, with `κ=.22`.

The operator acts on the joint source–position–clock tensor product; no source state is measured or supplied as an external classical control. Start from a source-spin product state, carrier at `o`, and two local equatorial clock states. Advance with `exp(−i Δα H)` for **52 steps** of `Δα=.12` (total **6.24 dimensionless group-action units**), calculate local reduced-state Bures angles after *each* step, and rewind the **entire** joint state by the inverse generator. There is **no physical seconds-per-gate assumption**. Compare source-carrier coupling `λ=0` and `λ=.28`:

| Measured joint-state quantity | Source-carrier decoupled | Coupled `λ=.28` | Coupled minus free |
| --- | ---: | ---: | ---: |
| Source local-spin Bures path length | `0.939827` | `0.718013` | **`−0.221814`** |
| Origin clock Bures path length | `1.595533` | `1.613327` | **`+0.017794`** |
| Opposite/remote clock Bures path length | `1.377727` | `1.335982` | **`−0.041745`** |
| Source-spin-0 ↔ remote-clock quantum mutual information (nats) | `~1.6×10⁻¹⁵` | **`0.000828912`** | nonzero |
| Highest carrier probability observed at opposite E8 vertex | `0.916278` | `0.855031` | `−0.061247` |

The local clock spinors become **mixed reduced states** under entanglement; thus the metric uses the qubit Bures fidelity rather than treating the clocks as independent pure spinors. Changing the source-carrier interaction creates a nonzero **quantum** source–remote-clock correlation and changes both clock trajectories and carrier transport, demonstrating two-way backreaction through the same Hamiltonian. The **global norm and Hamiltonian energy are conserved**; maximum measured energy expectation drift is **`3.38×10⁻¹⁴`**, with full-state inverse amplitude error `2.45×10⁻¹⁵`. This is the first verified **single energy-conserving source–clock–carrier quantum model** of this sequence. The internal source **is not shown to exhibit time-crystal order under this static generator**, so the no-go for equilibrium time crystals is not circumvented.

**B. Fully joint, internally driven period-doubled source.** Use the **same 16-site carrier and two anchored clock qubits**, but run the earlier **ten-spin disordered Ising Floquet source** *within the same quantum wavefunction* under a reversible **three-state internal driver**. This source/carrier/clock dynamics is now a single reversible quantum unitary: local source phases couple to the carrier at `o`, the carrier hops by the actual E8-induced cross-polytope adjacency, and it couples back to the two probe qubits. The three-state driver is representable by a third local qutrit factor, so the joint dimension is **196,608**; the initialized basis-sector can be evolved without materializing the other two empty sectors. The source collective magnetization is read every third action. Compare 48 complete driver/Floquet cycles:

| Joint Floquet case | Late period-doubled source order `Q` |
| --- | ---: |
| No Ising spin–spin interaction, `ε=.08` | `−0.016580` |
| Interacting, source–carrier disconnected, `ε=.08` | **`0.954915`** |
| Interacting, source–carrier coupled `λ=.28`, `ε=.08` | **`0.923067`** |
| Interacting, source–carrier coupled `λ=.28`, `ε=.12` | **`0.754127`** |

Under `λ=.28,ε=.08`, the **remote local Bures clock path changes by `+1.045846`** compared with the otherwise-identical disconnected system; the origin clock changes by `+1.321197`, while the source-spin Bures path changes by `−15.661118`. Full joint inverse amplitude error is `1.18×10⁻¹³`. **Thus a finite-size time-crystal-like collective source can remain period-doubled while genuinely entangled joint dynamics modifies a remote stationary clock**. Unlike the prior classical relay, there is no quantum-expectation measurement or classical feedback channel connecting the two.

**The remaining work/energy problem is now explicit.** The driven Floquet variant is reversible but **does not conserve the chosen passive Hamiltonian energy**: maximum change of its reference energy is `1.426918` in model units in the `λ=.28,ε=.08` run. Some energy drift also reflects splitting the carrier/interaction gates, and the source pulse requires work. The three-state driver is so far an **ideal cyclic control**, not a finite battery with energetic transitions and backreaction. Its cycle should **not** be interpreted as a perpetual autonomous source of free work. The closed static-H variant has exact energy conservation but does not establish robust time-crystalline order; the driven quantum variant preserves the temporal-order diagnostic but not yet a conserved total energy including the drive. Both are honest, useful controls.

**Decision:** Quantum source, E8 transport, source clock and remote site clocks are now **unified as dynamical subsystems** rather than separate classical and quantum models. The 16-site E8 orthoplex supplies a surprisingly exact microscopic 14-path transport geometry and perfect opposite transfer. The source affects remote clock state changes and develops genuine mutual information through a local reversible interaction. The single unresolved unification is a **finite, energy-accounted driver/battery** that sustains subharmonic order under full many-body backreaction without external work injection; after that, test whether source-dependent *relational clock ratios* and spatial profiles are stable across different E8 subgraphs, H4 projections, probes, prepared source sectors and energy-conserving refinements. No Einsteinian gravitational redshift, Lorentz cone, `c` or `G` has yet been derived.

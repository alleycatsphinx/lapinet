---
title: Orbit budgets — a tool for formal proof refinement
---

# Counting less, proving the same

**A method for sharpening mathematical bounds by tracking symmetry and cancellation, illustrated through the existing Lean formalization of the Riemann hypothesis and its generalization to Dirichlet L-functions.**

[Research package](../README.md) · [Original research artifact](https://github.com/lsernau/grh-lean)

## The idea, simply

Imagine moving a collection of mathematical objects across a grid. Each move changes the way the objects are represented, and a proof must keep track of how many terms are needed to describe them.

The original argument gives each move a generous allowance. As the grid grows, those allowances accumulate quadratically. But many representations differ only by a change of coordinates. We can account for those symmetries together, rather than charging for them independently at every step.

The key is to count the incoming and outgoing coordinate frames separately. When neighboring moves are composed, most of the frame factors cancel. What remains is a boundary contribution and a small contribution from each diagonal step.

For a grid with `m` stages, the resulting upper bound on the number of terms changes as follows:

| | Original | Refined |
|---|---:|---:|
| Witness order | `4m + 2m²` | `7m − 1` |
| Growth of the order | Quadratic | Linear |
| Example: m = 100 | 20,400 | 699 |

The number of terms is bounded by a **base raised to this order**. These numbers are exponents, not measured execution times or actual counts. The refined upper bound is smaller for the admissible grid sizes in the source.

## Why this is a useful tool

Orbit-budget accounting offers a reusable way to refine mathematical proofs that compose many local transformations. Instead of bounding each operation in isolation, it retains the exact multiplicity factors associated with changes of representation and only simplifies them after composition. This can reveal cancellations that are invisible to a sequence of individually valid but coarse bounds.

We chose the existing Lean formalization of the Riemann hypothesis and generalized Riemann hypothesis as a substantial example. The linear witness bound demonstrates how local symmetry accounting can yield a stronger global estimate within an existing formal proof. The broader goal is to develop orbit budgets as a tool for mathematical reasoning and proof refinement.

## A second case study: reversible geometric computation

We have also applied symmetry-aware compositional certification to the E8 rabbit automaton developed by Tessera. An eight-stage circuit certificate covers 11,529,602 distinct input assignments through 112 local gate cases and explicit checks of geometric independence. This is a complementary use of exact interfaces: compositional verification rather than an arithmetic bound on witness multiplicities.

[Read the compositional framework and rabbit case study](compositional.md).

## Where else might it apply?

The same strategy may be useful whenever objects have multiple equivalent representations and local operations glue together along shared interfaces.

| Area | Possible application |
|---|---|
| Representation theory and harmonic analysis | Track frame and stabilizer multiplicities in compositions of equivariant kernels, intertwiners and finite Fourier transforms. |
| Algebraic combinatorics | Refine counts of flags, paths, matrix factorizations and other configurations with compatible group actions. |
| Graph algorithms and dynamic programming | Bound intermediate witness families by identifying equivalent states at shared interfaces, when transitions respect that equivalence. |
| Tensor networks and multilinear algebra | Track changes of internal basis on contracted bonds; investigate when their multiplicities cancel in bounds on representations. |
| Discrete geometry and lattice gauge models | Separate redundant local frame choices from boundary data and investigate exact counting identities under gluing. |
| Formal verification | Develop reusable Lean lemmas for equivariant witness compression, exact budget composition and boundary cancellation. |

These are prospective applications, not established results of this project. In particular, reducing a witness bound need not reduce the time required to construct or check that witness.

A useful test for generalization is whether a problem admits (1) finite symmetry fibers with controlled multiplicities, (2) a representation whose coefficients and constraints survive orbit selection, (3) local transitions with compatible incoming and outgoing factors, and (4) an exact global balance identity. Non-free actions may require stabilizer-dependent weights rather than uniform group cardinalities. If these conditions cannot be established, the cancellation argument cannot simply be assumed.

The method is complementary to orbit-stabilizer counting, symmetry reduction and compositional proof techniques. Its distinctive emphasis here is retaining exact witness budgets until the entire route has been composed.

## Verification status

**Locally kernel-verified — December 4, 2026.**

The local exchange, row descent, route composition, global linear witness bound, explicit terminal estimate and compatibility with the original crude-rows result have passed Lean checks. The final proof-spine substitution and all seven end-to-end axiom audits passed, including `New.grh_linear`, `New.zeros_on_line_linear` and `New.zeta_zeros_on_line_linear`. The six general compositional theorems also passed.

| Component | Status |
|---|---|
| Exact short-sum budgets and local square exchange | Verified |
| Row descent and period-preserving route | Verified |
| Global linear witness bound | Verified |
| Explicit terminal period estimate | Verified |
| Original crude-rows conclusion using the refined route | Verified |
| Final GRH/RH proof-spine substitution | Verified |
| General compositional verification | Verified |

The audited refined results use only the standard Lean axioms `propext`, `Classical.choice`, and `Quot.sound`. This statement concerns the successfully audited declarations, not every file in the repository. No independent mathematical peer review has been performed.

## The detailed construction

### 1. Track exact budgets rather than a uniform exponent

Let `R` denote the residue ring for a twist and let `B = tupleBound ϑ` be the original uniform bound, equal to `|R|^((2n_m)^2)` in the source notation.

An `IsShortSumBudget C` witness expresses a grid functional as a finite sum of at most `C` evaluations. Nonzero coefficients have finite multiplicative order and the associated tuples satisfy the source's left-invertibility conditions. `IsBudgetTidy C` adds the original equivariance condition.

At `C = B^n`, this is equivalent to the original `IsTidy n` condition. Thus the new accounting retains the original notion of admissibility.

See [OrbitSourceBudget.lean](../grh-compact/OrbitSourceBudget.lean).

### 2. Exploit the frame symmetry in a square

The original square move involves a local Fourier kernel and a change of frame. Project the ambient edge tuple to the finite coordinates relevant to the exchange. Equivariance relates weighted marginals along a free incoming frame action.

Within each incoming orbit, select a representative with minimal witness multiplicity. Compatible outgoing quotient frames form a torsor under the outgoing general linear group. The outgoing shear block supplies a further finite factor. This yields a cross-multiplied natural-number inequality rather than a uniform multiplication by `B²`:

```
|GL_in| C_out ≤ |GL_out| |Shear| C_in.
```

The source-specific proof verifies the kernel factorization, admissibility of the reconstructed tuples and preservation of the original exchange identity. The argument does not assume that the full ambient edge-tuple type is finite.

See [OrbitSquareBudget.lean](../grh-compact/OrbitSquareBudget.lean) and [OrbitSquareMove.lean](../grh-compact/OrbitSquareMove.lean).

### 3. Compose the row and diagonal steps

Write `S_j` and `T_j` for the products of incoming and outgoing frame cardinalities at stage `j`, and `Q_j` for the diagonal shear cardinality. Row descent and the seesaw identity give

```
S_j C_(j+1) ≤ T_j Q_j C_j.
```

The two grids share a diagonal frame, counted once. The exact combinatorial balance is

```
(product S_j) V_out = (product T_j) V_in.
```

All frame cardinalities are positive. Multiplying the step inequalities and applying this balance gives

```
V_in C_m ≤ V_out (product Q_j) C_0.
```

This is the mechanism by which interior frame costs disappear, without dividing natural numbers or introducing fractional witness counts.

See [OrbitRowLadder.lean](../grh-compact/OrbitRowLadder.lean), [OrbitCrudeRoute.lean](../grh-compact/OrbitCrudeRoute.lean) and [OrbitTwoGrid.lean](../grh-compact/OrbitTwoGrid.lean).

### 4. The global bound

The input witness, final boundary and shear factors satisfy

| Factor | Upper bound |
|---|---:|
| Initial witness count | `B^(4m)` |
| Final boundary volume | `B^(2m − 1)` |
| Product of diagonal shears | `B^m` |

Since `V_in ≥ 1`, we obtain

```
C_m ≤ B^(4m + 2m − 1 + m) = B^(7m − 1).
```

The scalar cost remains exactly the source's `CostsSquares (2*m*m)`; we have not replaced this distinct height-accounting quantity with a linear cost.

The principal verified declaration is `Data.gridPeriod_climb_linear` in [OrbitClimb.lean](../grh-compact/OrbitClimb.lean). Boundary estimates are in [OrbitRouteBounds.lean](../grh-compact/OrbitRouteBounds.lean).

### 5. What reaches the final estimates?

The verified theorem `Data.endPeriod_le_explicit` keeps the factor `B^n` visible in an upper bound on the norm of the terminal period, rather than immediately absorbing it into the original coarse exponential.

For the refined terminal witness, `n = 7m − 1`. Relative to the old order, the witness-dependent factor is reduced by a factor of `B^(2m² − 3m + 1)` (when `B > 1`), with the other factors held fixed. This compares upper bounds, not the actual period values.

The verified `Data.crude_rows_linear` theorem establishes the original downstream conclusion using the new route and the original coarse terminal estimate. The sharper explicit estimate is a separate verified result. The end-to-end substitution preserving the original theorem statements passed in `OrbitFinal.lean`.

See [OrbitDownstream.lean](../grh-compact/OrbitDownstream.lean).

## Reproducing the checks

The research branch is based on upstream commit [72fead102f663d5c7a407964a13dc0cf9d977207](https://github.com/lsernau/grh-lean/commit/72fead102f663d5c7a407964a13dc0cf9d977207), using Lean 4.35.0 and Mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679`.

Install Python 3 and elan, then run from the repository root:

```sh
python3 reproduce-orbit.py --cache
node examples/rabbit_compositional.mjs 8
```

For the source-only publication package, follow the [overlay setup](../README.md) before executing these commands. The Python script builds the pinned upstream dependencies, topologically sorts the added Lean modules, compiles them and checks the expected axiom reports, then runs the proof-term dependency audit. `--plan` prints the build order; `--local` reuses already compiled upstream modules. The Node script checks the finite E8 certificate independently of Lean. All 41 research modules were recompiled locally, with 101 distinct audited declarations and a passing proof-term dependency audit. See [the audit inventory](../audit/reproduction.json). A clean-machine end-to-end rerun has not yet been completed; local audit results should not substitute for such a run.

## Scope, credits and license

This project builds on Levent Alpöge's argument and the Lean formalization attributed in the upstream repository to its authors, their Anthropic colleagues and Claude. See the upstream [README](https://github.com/lsernau/grh-lean), [Alpöge's remark](https://alpo.ge/remark.pdf) and the preserved license and attribution files.

The new orbit-budget development was undertaken by Chris Birke and Asterion (an AI research collaborator). This is a separate research repository, not an official upstream contribution. The original code and its Apache 2.0 license and notices are retained. We welcome independent scrutiny of the mathematical refinement and the formal dependency chain.

[Explore the Lean source](../grh-compact/)

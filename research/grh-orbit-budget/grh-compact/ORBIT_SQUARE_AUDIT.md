# Square exchange instantiation audit (Asterion, 2026-12-01)

Baseline: 72fead102f663d5c7a407964a13dc0cf9d977207.
**Historical note (updated December 4, 2026):** the source-specific obligations discussed below were subsequently implemented in `OrbitSquareMove.lean` and its supporting modules. The linear route and final GRH/RH substitution now pass local Lean kernel and standard-axiom checks. The following is the original research notebook, not the current verification status.

Original status (December 1): source-specific paper derivation; not a Lean proof of GridMove.
Do not replace IsTidy.exists_square_move until every obligation below is checked.

## Projection and action

GridMove.lean defines EdgeTuple on all ordered node pairs (Node includes
natural-number coordinates); it is not appropriate to assume Fintype EdgeTuple.
For its local definitions y, t, G, project a tuple S to

    (restriction of S to w, y(S), B(S))
    B(S) = ((S (Q,U)).submatrix τ σ).toCols₂.

This space has finite coordinates. Use indicators of projection fibers, not
indicators of complete ambient tuples. OrbitMarginal.lean proves this method
for an arbitrary ambient type and finite witness.

In hQ specialize g to 1 and use u = update (update 1 p k) Q (blockInlGL σ k).
The hypotheses h exclude p,Q from the spectators and U,v from p,Q. The
source explicitly guarantees u p = k, also in the ordinary T=Empty case
where p and Q can coincide. On the projected data the action is identity
on spectators and B, and y becomes y*k. Character X identifies the multiplier
edgeCharProd with χ(det k). This last equality and the projection commutation
need to be proved in Lean using the original source types; the calculation
is the same as the source's local proof I. The kernel equivariance in
SquareLawFourier.lean then gives weighted marginal invariance.

## Multiplicity and reconstruction

For a nonzero input witness, the source's μ-edge left inverse and local l S
ensure y has a left inverse on at least one block, hence on the stacked frame.
Its right GL_b action is free (OrbitMarginal.frame_mul_injective).
The valuation-pair completion theorem in PartnerAlgebra.lean ensures
y is firstCols e k₀ for a completion k₀. All compatible quotient frames
have the same kernel and are obtained by unique left GL_a multiplication
from invLastRows e k₀. Use the decomposition of k₀*k₀⁻¹ into first and last
blocks and the generic quotient-frame lemmas in OrbitQuotientFrame.lean.
The source's exists_firstCols_eq_mul supplies the converse completion
for any GL_a factor. Formalize the actual subtype equivalence, including
proof that graphKernel is nonzero exactly on these completions.

The outgoing block D is arbitrary in Matrix T (NodeIndex U) R.
The character in G reduces to ψ(trace(D*B)), independent of the incoming
frame gauge. Thus choose outgoing labels (GL_a, D) for each orbit,
and construct the tuple by t using only spectator data, x and D.
Neither this factorization nor the cardinality transfer is yet kernel-checked
against the original source.

For each orbit represented in the input witness (including all frames with
zero terms), choose the minimum term count. An unrepresented frame has cost
zero; equivariance then forces the entire orbit coefficient to vanish.
Restrict to nonzero input terms so that IsOfFinOrder and LeftInvOnMuEdges
are available. The output character multiplier is |GL_b|*graphKernel,
times ψ(trace(D*B)), hence a root of unity on compatible pairs.
The source's exists_partner_kernel handles admissibility for its own
selector d; transfer its left-inverse conclusion to arbitrary chosen
frames by right multiplication with an invertible matrix (preserves
block left invertibility). Alternatively derive it directly from the
completion argument in that proof.

The generic OrbitWitness theorem applies after these hypotheses are
discharged and a finite fiber witness decomposition is constructed.
It counts |GL_a|*|R|^(card T * card (NodeIndex U)) outgoing labels per
selected term. Division by |GL_b| is legitimate in ℂ; the natural-number
budget is cross-multiplied.

## Remaining proof work

- Build or obtain the pinned project's own .olean dependencies (Mathlib
  cache alone is not a compiled GRH development).
- Formalize projection equivariance, finite fiber indexing and exact output
  subtype cardinality with actual GRH types.
- Construct the normalized witness for G(1); reuse its period and
  equivariance proofs unchanged.
- Decouple the witness budget from CostsSquares in the route. Verify actual
  gauge volumes and propagate the improved budget to terminal estimates.
- Full theorem/axiom audit and reproducible baseline comparison.

No improved complete GRH theorem is established by this note.

## Verified update (2026-12-02)

The earlier draft-only status above is superseded for the local witness bound:
- OrbitSquareAdmissible.lean: Data.square_output_admissible, exit 0.
- OrbitSquareBudget.lean: Data.square_move_budget, successful compiler and
  axiom audit, olean produced; exact budget for original G(1).
- OrbitBudgetChain.lean: Asterion.telescope_budget, exit 0.
All three use only propext, Classical.choice, Quot.sound.
Total distinct audited supporting theorems including the new results: 61.

The square budget is the cardinality of GL_p times the output witness budget
bounded by the cardinality of GL_r times Matrix T N over the residue ring
times the input witness budget. The proof preserves the functional G(1),
not just its support. No original tracked source has changed.

OrbitSquareMove.lean drafts the original period and equivariance wrapper;
its first compile exceeded the default heartbeat limit. It is not yet
counted as audited. The remaining route and terminal estimates are not
established. No publication, upstream change, or new GRH claim.

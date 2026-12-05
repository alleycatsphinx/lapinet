# Symmetry-aware compositional verification

A research framework for replacing redundant global enumeration with local certificates. Two case studies: the existing Lean GRH argument and the reversible E8 rabbit automaton.

## Common principle

Keep exact interface information until composition. Do not discard symmetry factors, phase information, spectator state, or boundary conditions prematurely.

Two distinct tools follow:

1. **Multiplicity accounting.** For local counts C_j, prove S_j C_(j+1) ≤ T_j Q_j C_j. If the product identity (∏S_j)V_out = (∏T_j)V_in holds and incoming volumes are positive, cancellation gives V_in C_n ≤ V_out (∏Q_j) C_0. The GRH example instantiates this using finite matrix group cardinalities.
2. **Compositional certificates.** For a deterministic block-local update that fixes empty blocks, independent components evolve as their union if their occupied block supports are disjoint. Verify the separation of the unions of supports over all permitted alternatives (envelopes), not just one selected run. At stage boundaries require agreement of the entire encoded state, including spectator components. Local commuting diagrams then compose by induction.

A quotient of states is valid only if transition and decoding commute. Equality of a final logical bit is not enough if the discarded microscopic state can affect future interactions.

The new Lean file `grh-compact/OrbitCompositional.lean` formalizes these abstract implications. All six declarations passed the Lean kernel and standard-axiom audit on December 4, 2026; the geometric certificates below are executable checks, not Lean-verified geometric theorems.

## Case study: native E8 collision dynamics

Tessera discovered native reversible CNOT and Toffoli collisions in a scheduled E8 lattice automaton. The rules are local permutations of occupancy masks on four-site blocks; no external Hadamard or amplitude rule is required in this example.

The translation lattice matters: in doubled coordinates L = 2E8, translations in 4L preserve all microscopic partitions. The quotient L/4L has 65,536 phase classes. Observed one-period glider drift need not be a symmetry of every partition. The tested twelve-period gate spacing does preserve the partition phase.

For a fixed first control and a target, six relative second-control placements can encounter the active subsystem in a 2880-tick stage. Five have the same complete final state as independent propagation; one changes the logical output. A distant placement is a seventh alternative. The target bit is either 0 or 1. These seven alternatives are not seven identical microscopic states: the second control keeps its own placement, and the certificate retains it.

Two consecutive stages were exhaustively replayed for 98 combinations, including both input bits. All endpoint checks, exact reversals and factorized full-trajectory comparisons passed.

For eight stages, verify 14 local active-component cases per stage and pairwise disjoint envelopes of all other freely propagating controls at every tick. Verify every boundary against the independently predicted rail positions. The resulting certificate covers 2·7^8 = 11,529,602 distinct input assignments without directly replaying every complete history.

| Quantity | Result |
|---|---:|
| Stages | 8 |
| Local cases | 112 |
| Free-control boundary checks | 512 |
| Occupied-block visits | 4,496,448 |
| Cross-component block conflicts | 0 |

The number of local active cases is 14n, while this implementation also checks O(n²) free-control visits (fixed stage duration and alternative count). This is a finite certificate for this specific geometry, not an asymptotic claim that every n works, a wall-clock benchmark, or a general circuit compiler.

Replay from the repository root:

```sh
node examples/rabbit_compositional.mjs 8
```

The verifier rejects cross-component blocks, duplicate occupied sites, incorrect endpoints and population changes. It does not perform exhaustive global reversal tests; the local rule is an involution and the reverse schedule is the exact inverse. Prior two-stage replay tested actual reverse runs.

## Open directions

- Native routing, reusable controls, arbitrary targets and compositional certificates for wider circuits.
- Stabilizer-weighted multiplicity estimates for non-free actions.
- A generic Lean interface for finite geometry, certificates and independently checkable generated proof data.
- Characterize when interacting histories give identical future behavior, rather than merely equal decoded endpoints.
- Measure actual computational savings separately from combinatorial reductions.

This work builds on Tessera's E8 collision templates and the Asterion orbit-budget formalization. The original GRH source and attribution remain unchanged. No claim of a new independent GRH proof or a physical quantum computation is made.

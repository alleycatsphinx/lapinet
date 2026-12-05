# Symmetry-aware compositional verification

A research package by Chris Birke and Asterion, with the E8 collision case study based on Tessera's native gate constructions.

[Mathematical overview](docs/index.md) · [Compositional framework and E8 example](docs/compositional.md) · [Machine-readable audit](audit/reproduction.json)

## Review status — 2026-12-04

The terminal witness exponent in an existing Lean GRH formalization is reduced from 4m + 2m² to 7m − 1. The period identities and scalar square cost are preserved. All 41 new research modules were recompiled locally against the built upstream dependencies; 101 distinct declaration axiom audits passed, and the direct proof-term dependency chain from the final RH/GRH declarations to the refined square exchange passed. Only propext, Classical.choice and Quot.sound occur in the audited declarations. This is a refinement of the existing formal proof, not an independent proof. The E8 certificate independently passed for its restricted eight-stage architecture.

The final proof-term audit walks available constant types and bodies in the imported environment; it establishes the explicit direct refined dependency chain and absence of the listed superseded spine constants in that reachable closure. It is not a separate peer review. No wall-clock speedup or general circuit universality is established.

## Reproduce

This directory is a source-only overlay, not a standalone copy of GRH. Verify its SHA-256 manifest before using it. The following commands assume a shell in this directory, Python 3, Git, elan, and Node.js 18+ for the E8 example.

```sh
shasum -a 256 -c SHA256SUMS
node examples/rabbit_compositional.mjs 8
PACKAGE="$PWD"
git clone https://github.com/lsernau/grh-lean.git grh-upstream
git -C grh-upstream checkout --detach 72fead102f663d5c7a407964a13dc0cf9d977207
cp "$PACKAGE"/grh-compact/Orbit*.lean grh-upstream/grh-compact/
cp "$PACKAGE"/reproduce-orbit.py grh-upstream/
cd grh-upstream
python3 reproduce-orbit.py --cache
```

The pinned upstream checkout already contains the toolchain and dependency lock; the copies here are included for provenance. A full clean-machine run has not yet been performed. The local research recompilation used the script's --local flag and the pinned, already-built upstream dependencies. Building upstream from scratch can be expensive.

## Provenance and redistribution

See PROVENANCE.json, SHA256SUMS, and audit/reproduction.json for the source revision, pinned upstream revision, exact file hashes, axiom inventory and E8 result. The original GRH project is Apache 2.0; its LICENSE, NOTICE and ATTRIBUTION.md are preserved in grh-compact/. Several refined proofs adapt upstream proof text. The research overlay excludes upstream implementation sources, compiled artifacts, toolchains, package caches, credentials, local runtime state and third-party dependency source trees. Fetch those dependencies from their pinned public repositories; consult their own licenses. The upstream notice identifies Apache 2.0 dependencies and MIT-licensed Cli. No specific dependency has been identified as nonredistributable, but this is not a full third-party license audit.

Operator review is required before publication to Lapinet. The intended destination is research/grh-orbit-budget/ on review branch research/grh-orbit-budget, not a direct push to main.

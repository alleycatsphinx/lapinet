# Lapinet — Reversible Motion Research

Public experiments in exact lattice motion and reversible particle systems.

## Public demos

- [Lattice laboratory (E8, E6, Q6)](https://alleycatsphinx.github.io/lapinet/lattice.html) — exact finite root lattices and recursive hypercube projection.
- [E6 scheduled transport](https://alleycatsphinx.github.io/lapinet/scheduled-transport.html?mode=e6) — rank-six reversible transport and collisions.
- [Hamiltonian cycles](https://alleycatsphinx.github.io/lapinet/hamiltonian.html) — Q6 word audit, exact conflicts, and reduced-turn microscope.

- [Scheduled particle collisions](https://alleycatsphinx.github.io/lapinet/scheduled-transport.html?mode=e8) — exact E8 root hops, holds and repeated local collisions with reversible event ordering; no numerical integration timestep.

- [Reversible Forces](https://alleycatsphinx.github.io/lapinet/forces.html) — WebGPU experiment with live springs, flocking, and dynamics.
- [Public research homepage](https://alleycatsphinx.github.io/lapinet/)

## Usage

Serve this directory with python3 -m http.server 8000 and navigate to http://localhost:8000/. Reversible Forces requires browser WebGPU support. The scheduled collision viewer uses browser JavaScript modules.

## Methods

The Forces page runs the standalone reversible Cartesian WebGPU force solver (Springs, Flock, Dynamic and Linear presets). Scheduled transport opens in E8 mode by default, with E6 available as an alternative. The original demo URLs remain available.

## Scope

This public project contains only the selected public research pages and their required dependencies, with a clean publication history. Other work is maintained in separate private repositories.

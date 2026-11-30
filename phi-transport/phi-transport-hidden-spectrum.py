"""Inspect the low-energy modes of the toy phason lift; requires numpy/scipy/node.

Run from this directory: python phi-transport-hidden-spectrum.py

The input graph is emitted by the same JS code used for the two-body test, so
spectral comparisons never silently substitute a different cut/project graph.
These are one-body graph-Laplacian eigenmodes, not hydrogen orbital energies.
"""
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
D_PHI = 0.624


def graph(radius, lifted):
    result = subprocess.run(
        ["node", str(HERE / "phi-transport-joint-constraints.mjs"),
         "--graph", str(radius), str(lifted).lower()],
        capture_output=True, text=True, check=True,
    )
    return json.loads(result.stdout)


def laplacian(g, vertical_weight=1):
    n = len(g["vertices"])
    endpoints = np.asarray([[edge["u"], edge["v"]] for edge in g["edges"]], dtype=int)
    u, v = endpoints[:, 0], endpoints[:, 1]
    base = np.array([v["baseIndex"] for v in g["vertices"]], dtype=int)
    weights = np.where(base[u] == base[v], vertical_weight, 1.0)
    degree = np.bincount(np.r_[u, v], weights=np.r_[weights, weights], minlength=n)
    rows = np.r_[u, v, np.arange(n)]
    cols = np.r_[v, u, np.arange(n)]
    data = np.r_[-weights, -weights, degree]
    return coo_matrix((data, (rows, cols)), shape=(n, n)).tocsr()


def fiber_basis(g):
    n = len(g["vertices"])
    b = g["baseSites"]
    base = np.array([v["baseIndex"] for v in g["vertices"]], dtype=int)
    layer = np.array([v["layer"] for v in g["vertices"]], dtype=int)
    copies = np.bincount(base, minlength=b)
    row = np.arange(n)
    s = coo_matrix((1 / np.sqrt(copies[base]), (row, base)), shape=(n, b)).tocsr()
    double = np.flatnonzero(copies == 2)
    idx = np.full(b, -1, dtype=int)
    idx[double] = np.arange(len(double))
    sign = np.where(layer == 0, 1, -1)
    keep = copies[base] == 2
    a = coo_matrix((sign[keep] / np.sqrt(2), (row[keep], idx[base[keep]])),
                   shape=(n, len(double))).tocsr()
    assert np.allclose((s.T @ s).toarray(), np.eye(b))
    assert np.allclose((s.T @ a).toarray(), 0)
    return s, a


def small_eigenvalues(H, k=12, vectors=False):
    vals, vecs = eigsh(H, k=min(k, H.shape[0]-2), which="SA", tol=2e-10)
    order = np.argsort(vals)
    vals = vals[order]
    vecs = vecs[:, order]
    assert vals[0] > -1e-8
    return (vals, vecs) if vectors else vals


def study(radius, lifted, vertical_rule="lattice"):
    g = graph(radius, lifted)
    # The lattice rule weights a zero-physical-length vertical bridge the same
    # as a horizontal edge.  The fixed-energy alternative scales its weight
    # as (a/2)^2, holding t*bridge_strength constant under spatial refinement.
    vw = 1.0 if vertical_rule == "lattice" else (g["scale"] / 2)**2
    H = laplacian(g, vw)
    comps, _ = connected_components(H, directed=False)
    assert comps == 1, f"Unexpected disconnected lifted graph: {comps} components"
    vals, vecs = small_eigenvalues(H, vectors=True)
    assert abs(vals[0]) < 2e-8
    scale = g["scale"]
    t = 1 / (2 * D_PHI * scale * scale)
    record = {
        "radius": radius, "lifted": lifted, "verticalRule": vertical_rule,
        "verticalWeight": vw, "baseSites": g["baseSites"],
        "states": len(g["vertices"]), "edges": len(g["edges"]),
        "transportMultiplier": t,
        "energies1to6": [float(x*t) for x in vals[1:7]],
        "firstGap": float(vals[1]*t),
    }
    if lifted:
        sym, anti = fiber_basis(g)
        # These are orthogonal local fiber channels, but the actual graph
        # Hamiltonian mixes them where sheet occupancy varies with position.
        antisym_weights = np.sum((anti.T @ vecs)**2, axis=0)
        sym_weights = np.sum((sym.T @ vecs)**2, axis=0)
        assert np.max(np.abs(sym_weights+antisym_weights-1)) < 1e-9
        purely_anti = (anti.T @ H @ anti).tocsr()
        anti_low = small_eigenvalues(purely_anti, 3)
        # For a strict antisymmetric internal state, the quotient gives
        # a lower edge of the odd-channel *restricted* spectrum, not an exact
        # excitation threshold once even/odd boundary mixing is allowed.
        record.update({
            "oddSubspaceFloor": float(anti_low[0]*t),
            "first12OddWeight": [float(v) for v in antisym_weights[:12]],
            "largestFirst12OddWeight": float(np.max(antisym_weights[:12])),
            "lowestOddWeight": float(antisym_weights[0]),
            "highestFirst12EvenWeight": float(np.max(sym_weights[:12])),
        })
    return record


def main():
    for radius in (1.6, 2, 2.4, 3.2):
        for lifted in (False, True):
            print(json.dumps(study(radius, lifted), separators=(",", ":")), flush=True)
            if lifted:
                print(json.dumps(study(radius, True, "fixed-energy"),
                                 separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()

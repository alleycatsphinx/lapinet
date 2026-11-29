#!/usr/bin/env python3
"""
q6_exact_phi.py

Independent exact geometry and Q6 edge-word validator.

This module is intentionally small and proof-facing:
- exact arithmetic in Q(φ), represented as a+bφ with φ²=φ+1
- literal φ projection of Q6 vertices
- exact static projected edge-intersection table
- edge-word -> vertex path -> Hamiltonian + noncrossing validation

It does not import any prior oracle/search module.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Any

ALL64 = (1 << 64) - 1

@dataclass(frozen=True)
class QPhi:
    a: Fraction
    b: Fraction

    def __init__(self, a=0, b=0):
        object.__setattr__(self, "a", Fraction(a))
        object.__setattr__(self, "b", Fraction(b))

    def __add__(self, other):
        other = to_qphi(other)
        return QPhi(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        other = to_qphi(other)
        return QPhi(self.a - other.a, self.b - other.b)

    def __neg__(self):
        return QPhi(-self.a, -self.b)

    def __mul__(self, other):
        other = to_qphi(other)
        # (a+bφ)(c+dφ) = ac + bdφ² + (ad+bc)φ
        # φ² = φ+1
        a,b,c,d = self.a, self.b, other.a, other.b
        return QPhi(a*c + b*d, a*d + b*c + b*d)

    def inv(self):
        # conjugate of a+bφ is (a+b)-bφ; norm = a²+ab-b²
        n = self.a*self.a + self.a*self.b - self.b*self.b
        if n == 0:
            raise ZeroDivisionError(self)
        return QPhi((self.a+self.b)/n, -self.b/n)

    def __truediv__(self, other):
        return self * to_qphi(other).inv()

    def __eq__(self, other):
        other = to_qphi(other)
        return self.a == other.a and self.b == other.b

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def sign(self) -> int:
        # a+bφ = (2a+b + b√5)/2. Determine sign of r+s√5.
        r = 2*self.a + self.b
        s = self.b
        if s == 0:
            return (r > 0) - (r < 0)
        if r == 0:
            return (s > 0) - (s < 0)
        if r > 0 and s > 0:
            return 1
        if r < 0 and s < 0:
            return -1
        lhs = r*r
        rhs = 5*s*s
        if r > 0 and s < 0:
            return (lhs > rhs) - (lhs < rhs)
        return (rhs > lhs) - (rhs < lhs)

    def __lt__(self, other):
        return (self - to_qphi(other)).sign() < 0

    def __le__(self, other):
        return (self - to_qphi(other)).sign() <= 0

    def __gt__(self, other):
        return (self - to_qphi(other)).sign() > 0

    def __ge__(self, other):
        return (self - to_qphi(other)).sign() >= 0

    def __repr__(self):
        return f"QPhi({self.a},{self.b})"

def to_qphi(x) -> QPhi:
    return x if isinstance(x, QPhi) else QPhi(x, 0)

ZERO = QPhi(0,0)
ONE = QPhi(1,0)
Vec = tuple[QPhi, QPhi, QPhi]

def project(mask: int) -> Vec:
    x = 1 if mask & 1 else 0
    y = 1 if mask & 2 else 0
    z = 1 if mask & 4 else 0
    u = 1 if mask & 8 else 0
    v = 1 if mask & 16 else 0
    w = 1 if mask & 32 else 0
    return (
        QPhi(x-u, y+v-1),
        QPhi(z-w, x+u-1),
        QPhi(y-v, z+w-1),
    )

def vsub(a: Vec, b: Vec) -> Vec:
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])

def vadd(a: Vec, b: Vec) -> Vec:
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])

def vmul(s: QPhi, v: Vec) -> Vec:
    return (s*v[0], s*v[1], s*v[2])

def static_edges() -> tuple[list[tuple[int,int,int]], dict[tuple[int,int], int]]:
    edges = []
    idmap = {}
    for u in range(64):
        for ax in range(6):
            v = u ^ (1 << ax)
            if u < v:
                eid = len(edges)
                edges.append((u, v, ax))
                idmap[(u,v)] = eid
                idmap[(v,u)] = eid
    return edges, idmap

STATIC_EDGES, EDGE_ID_MAP = static_edges()

def edge_id(u: int, v: int) -> int:
    return EDGE_ID_MAP[(u, v)]

def onehot(x: int) -> bool:
    return x != 0 and (x & (x - 1)) == 0

def axis_of_delta(d: int) -> int:
    return d.bit_length() - 1

def strict_between01(x: QPhi) -> bool:
    return x > ZERO and x < ONE

def segment_strict_intersect(e1: tuple[int,int,int], e2: tuple[int,int,int]) -> bool:
    u1, v1, _ = e1
    u2, v2, _ = e2

    # Nonadjacent static cube edges only.
    if len({u1, v1, u2, v2}) < 4:
        return False

    P = project(u1)
    P2 = project(v1)
    Q = project(u2)
    Q2 = project(v2)
    D = vsub(P2, P)
    E = vsub(Q2, Q)
    R = vsub(Q, P)

    # Solve P+sD = Q+tE using any nonzero 2x2 coordinate determinant.
    for i, j in [(0,1), (0,2), (1,2)]:
        det = E[i]*D[j] - D[i]*E[j]
        if det.is_zero():
            continue
        s = (E[i]*R[j] - R[i]*E[j]) / det
        t = (D[i]*R[j] - R[i]*D[j]) / det
        if not (strict_between01(s) and strict_between01(t)):
            return False
        return vadd(P, vmul(s, D)) == vadd(Q, vmul(t, E))

    # Parallel/collinear overlaps are not counted as strict point crossings here.
    return False

def build_conflict_masks() -> tuple[list[int], list[tuple[int,int]]]:
    masks = [0] * len(STATIC_EDGES)
    pairs = []
    for i in range(len(STATIC_EDGES)):
        for j in range(i+1, len(STATIC_EDGES)):
            if segment_strict_intersect(STATIC_EDGES[i], STATIC_EDGES[j]):
                masks[i] |= 1 << j
                masks[j] |= 1 << i
                pairs.append((i,j))
    return masks, pairs

CONFLICT_MASKS, CONFLICT_PAIRS = build_conflict_masks()

def path_from_edge_word(edge_word: str) -> list[int]:
    """Decode the first 63 ordinary steps of a full 64-symbol edge word.

    The 64th symbol is the claimed closing axis and is checked by
    verify_edge_word/edge_word_matches_path. Keeping decode and validation
    separate lets W63-style callers reconstruct paths without silently
    accepting a wrong close symbol.
    """
    if len(edge_word) != 64 or any(c not in "012345" for c in edge_word):
        raise ValueError("edge word must be length 64 over digits 0..5")
    v = 0
    path = [v]
    for c in edge_word[:63]:
        v ^= 1 << int(c)
        path.append(v)
    return path

def edge_word_matches_path(edge_word: str, path: list[int]) -> bool:
    """Return True iff all 64 symbols, including the closing symbol, match path."""
    try:
        return edge_word_from_path(path) == edge_word
    except Exception:
        return False

def edge_word_from_path(path: list[int]) -> str:
    if len(path) != 64:
        raise ValueError("path must have 64 vertices")
    out = []
    for i in range(64):
        u = path[i]
        v = path[(i+1) & 63] if i < 63 else 0
        d = u ^ v
        if not onehot(d):
            raise ValueError(f"non-edge step at {i}: {u}->{v}")
        out.append(str(axis_of_delta(d)))
    return "".join(out)

def rows_from_path(path: list[int]) -> list[str]:
    return ["".join("1" if (v >> ax) & 1 else "0" for v in path) for ax in range(6)]

def selected_static_edges_from_path(path: list[int]) -> int:
    selected = 0
    for i in range(64):
        u = path[i]
        v = path[(i+1) & 63] if i < 63 else 0
        selected |= 1 << edge_id(u, v)
    return selected

def phi_conflicts_for_path(path: list[int]) -> list[tuple[int,int]]:
    selected = 0
    conflicts = []
    for i in range(64):
        u = path[i]
        v = path[(i+1) & 63] if i < 63 else 0
        eid = edge_id(u, v)
        bad = CONFLICT_MASKS[eid] & selected
        while bad:
            lsb = bad & -bad
            other = lsb.bit_length() - 1
            conflicts.append((other, eid))
            bad ^= lsb
        selected |= 1 << eid
    return conflicts

def verify_edge_word(edge_word: str) -> dict[str, Any]:
    try:
        path = path_from_edge_word(edge_word)
    except Exception as e:
        return {"ok": False, "error": str(e)}

    step_ok = []
    for i in range(64):
        u = path[i]
        v = path[(i+1) & 63] if i < 63 else 0
        step_ok.append(onehot(u ^ v))
    edge_word_roundtrip_ok = edge_word_matches_path(edge_word, path)
    hamiltonian_ok = (
        len(path) == 64
        and path[0] == 0
        and len(set(path)) == 64
        and all(step_ok)
        and onehot(path[-1])  # closing to 0
        and edge_word_roundtrip_ok
    )
    conflicts = phi_conflicts_for_path(path) if hamiltonian_ok else []
    return {
        "ok": hamiltonian_ok and len(conflicts) == 0,
        "hamiltonian_ok": hamiltonian_ok,
        "edge_word_roundtrip_ok": edge_word_roundtrip_ok,
        "phi_ok": len(conflicts) == 0,
        "phi_conflict_count": len(conflicts),
        "phi_conflicts": conflicts[:64],
        "path": path,
        "rows": rows_from_path(path),
        "selected_static_edges": selected_static_edges_from_path(path).bit_count() if hamiltonian_ok else 0,
        "static_conflict_pair_count": len(CONFLICT_PAIRS),
    }

def can_add_edge(u: int, v: int, selected_static: int) -> tuple[bool, int, int]:
    eid = edge_id(u, v)
    bad = CONFLICT_MASKS[eid] & selected_static
    return bad == 0, eid, bad

def main():
    import argparse, json
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge-word", required=True)
    args = ap.parse_args()
    print(json.dumps(verify_edge_word(args.edge_word), indent=2))

if __name__ == "__main__":
    main()

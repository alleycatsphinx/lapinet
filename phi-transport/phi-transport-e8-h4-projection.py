"""E8 -> H4 Coxeter-eigenplane projection and acceptance-window test.

Run: python phi-transport-e8-h4-projection.py

Uses the EXACT E8 simple-root coefficient embedding from the sibling Node
script. No numerical fitting of phi, projection axes, or root lengths.
The E8 Coxeter exponents split as H4 {1,11,19,29} plus {7,13,17,23}.
"""
import json
import math
import subprocess
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
raw = subprocess.run(
    ['node', str(HERE / 'phi-transport-e8-hamming.mjs')],
    capture_output=True, text=True, check=True,
).stdout
source = json.loads(raw.removeprefix('E8_HAMMING '))
simple = np.array(source['simpleRootDoubledCoordinates'], dtype=float) / 2
assert simple.shape == (8, 8)
assert np.allclose(simple @ simple.T, source['simpleRootGram'], atol=1e-13)


def all_e8_roots():
    roots = []
    for i in range(8):
        for j in range(i + 1, 8):
            for a in (-1., 1.):
                for b in (-1., 1.):
                    v = np.zeros(8)
                    v[i], v[j] = a, b
                    roots.append(v)
    for mask in range(256):
        if mask.bit_count() % 2 == 0:
            roots.append(np.array([
                -.5 if mask & (1 << j) else .5 for j in range(8)
            ]))
    return np.array(roots)


roots = all_e8_roots()
assert roots.shape == (240, 8)
assert np.max(np.abs(np.sum(roots * roots, axis=1) - 2)) < 1e-14


def coxeter():
    w = np.eye(8)
    for a in simple:
        reflection = np.eye(8) - np.outer(a, a)  # |a|^2 = 2
        w = w @ reflection
    assert np.max(np.abs(w.T @ w - np.eye(8))) < 1e-12
    assert np.max(np.abs(np.linalg.matrix_power(w, 30) - np.eye(8))) < 2e-11
    return w


def projector_from_coxeter(element):
    values, vectors = np.linalg.eig(element)
    integer_modes = np.rint(
        np.mod(np.angle(values) / (2 * np.pi) * 30, 30)
    ).astype(int)
    assert sorted(integer_modes.tolist()) == [1, 7, 11, 13, 17, 19, 23, 29]
    chosen = vectors[:, [i for i, m in enumerate(integer_modes)
                          if m in {1, 11, 19, 29}]]
    plane = np.real(chosen @ chosen.conj().T)
    return (plane + plane.T) / 2


w = coxeter()
eigenvalues, eigenvectors = np.linalg.eig(w)
orders = np.mod(np.angle(eigenvalues) / (2 * np.pi) * 30, 30)
exponents = np.rint(orders).astype(int)
assert sorted(exponents.tolist()) == [1, 7, 11, 13, 17, 19, 23, 29]
assert np.max(np.abs(orders - exponents)) < 1e-10

H4_EXP = {1, 11, 19, 29}
selected = [i for i, m in enumerate(exponents) if m in H4_EXP]
assert len(selected) == 4

# Eigenvectors of a normal orthogonal matrix with nondegenerate eigenvalues
# span orthogonal complex eigenlines. Conjugate pairs give a real 4-plane.
v = eigenvectors[:, selected]
p_complex = v @ v.conj().T
p = np.real(p_complex)
p = (p + p.T) / 2
q = np.eye(8) - p
assert np.max(np.abs(np.imag(p_complex))) < 2e-12
assert np.max(np.abs(p @ p - p)) < 2e-12
assert np.max(np.abs(p @ q)) < 2e-12
assert np.count_nonzero(np.linalg.eigvalsh(p) > 1e-9) == 4
assert np.count_nonzero(np.linalg.eigvalsh(q) > 1e-9) == 4

# Independent controls: (a) reorder the Coxeter reflections, preserving only
# the E8 root system, (b) use random unconstrained 4-dimensional subspaces.
# For each projector, compare sorted 120+120 physical squared root lengths
# against their own shell means; no golden ratio is supplied to this score.
def two_shell_error(projector):
    radii2 = np.sort(np.einsum('ni,ij,nj->n', roots, projector, roots))
    means = [float(np.mean(radii2[:120])), float(np.mean(radii2[120:]))]
    residual = np.r_[radii2[:120] - means[0], radii2[120:] - means[1]]
    return float(np.sqrt(np.mean(residual**2))), means


seed = np.random.default_rng(1818240)
coxeter_order_controls = []
for _ in range(12):
    altered = np.eye(8)
    for index in seed.permutation(8):
        a = simple[index]
        altered = altered @ (np.eye(8) - np.outer(a, a))
    alternate_p = projector_from_coxeter(altered)
    error, means = two_shell_error(alternate_p)
    coxeter_order_controls.append({
        'twoShellRmsDeviation': error,
        'outerInnerRadiusRatio': math.sqrt(means[1] / means[0]),
    })

random_four_plane_errors = []
for _ in range(128):
    haar, _ = np.linalg.qr(seed.standard_normal((8, 4)))
    random_p = haar @ haar.T
    random_four_plane_errors.append(two_shell_error(random_p)[0])

actual_shell_error, _ = two_shell_error(p)


def shells(points, projector, precision=10):
    length2 = np.einsum('ni,ij,nj->n', points, projector, points)
    bins = Counter(np.round(length2, precision))
    return length2, sorted((float(value), count) for value, count in bins.items())


root_phys2, phys_shells = shells(roots, p)
root_hidden2, hidden_shells = shells(roots, q)
assert np.max(np.abs(root_phys2 + root_hidden2 - 2)) < 1e-11

phis = (1 + math.sqrt(5)) / 2
radial_ratio = None
if len(phys_shells) == 2:
    radial_ratio = math.sqrt(phys_shells[1][0] / phys_shells[0][0])


def shell_validation():
    """Verify whether each projected shell is a scaled H4 root system."""
    if len(phys_shells) != 2:
        return {'status': 'More than two physical radii; not a two-shell H4 projection'}
    classes = []
    for value, count in phys_shells:
        indices = np.where(np.abs(root_phys2 - value) < 1e-8)[0]
        points = roots[indices] @ p
        normalized = points * math.sqrt(2 / value)
        tree = cKDTree(normalized)
        max_error = 0.
        for r in normalized:
            reflected = normalized - (normalized @ r)[:, None] * r[None, :]
            dist, _ = tree.query(reflected)
            max_error = max(max_error, float(dist.max()))
        classes.append({'size': count, 'reflectionClosureError': max_error})
    return {'status': 'two shells', 'classes': classes}


closure = shell_validation()

direction_alignment = None
if len(phys_shells) == 2:
    inner = roots[np.abs(root_phys2 - phys_shells[0][0]) < 1e-8] @ p
    outer = roots[np.abs(root_phys2 - phys_shells[1][0]) < 1e-8] @ p
    inner /= math.sqrt(phys_shells[0][0])
    outer /= math.sqrt(phys_shells[1][0])
    dist, _ = cKDTree(outer).query(inner)
    direction_alignment = {
        'maxDistanceBetweenNormalizedShellDirections': float(dist.max()),
        'meanNearestDirectionDistance': float(dist.mean()),
        'same120Directions': bool(dist.max() < 1e-8),
    }

# Rebuild all 256 bit-coefficient vertices from the same simple-root basis.
masks = np.array([[int(bool(mask & (1 << i))) for i in range(8)]
                  for mask in range(256)], dtype=float)
xyz = masks @ simple
assert len({tuple(row) for row in xyz}) == 256
# Centering changes no root differences but avoids choosing the cube's 0 mask
# as an arbitrary hidden-space window center.
centered = (masks - .5) @ simple
v_phys2, _ = shells(centered, p)
v_hidden2, _ = shells(centered, q)

edges = []
for a in range(256):
    for b in range(a + 1, 256):
        diff = xyz[a] - xyz[b]
        if abs(diff @ diff - 2) < 1e-10:
            edges.append((a, b, float(diff @ p @ diff), float(diff @ q @ diff),
                          (a ^ b).bit_count()))
assert len(edges) == source['inducedE8RootNeighborEdges'] == 1883
edge_len2, edge_shells = shells(
    np.array([xyz[a] - xyz[b] for a, b, *_ in edges]), p
)
edge_length_split_error = max(abs(length_p2 + length_h2 - 2.)
                              for _, _, length_p2, length_h2, _ in edges)
assert edge_length_split_error < 1e-11

root_adjacency = [set() for _ in range(256)]
for a, b, *_ in edges:
    root_adjacency[a].add(b)
    root_adjacency[b].add(a)
triangles = [
    (a, b, c)
    for a in range(256)
    for b in root_adjacency[a] if b > a
    for c in root_adjacency[b] if c > b and c in root_adjacency[a]
]
assert len(triangles) == 3134
edge_type = {
    (a, b): ('S' if abs(length_p2 - phys_shells[0][0]) < 1e-8 else 'L')
    for a, b, length_p2, *_ in edges
}
assert len(edge_type) == len(edges)
triangle_types = [
    ''.join(sorted((edge_type[(a, b)], edge_type[(a, c)], edge_type[(b, c)]),
                   reverse=True))
    for a, b, c in triangles
]
assert all(t in {'SSS', 'SSL', 'SLL', 'LLL'} for t in triangle_types)


def components(keep, only_projected_edge_type=None):
    retained = set(np.flatnonzero(keep).tolist())
    adj = {u: [] for u in retained}
    kept_edges = []
    for a, b, len_p2, len_h2, h in edges:
        if only_projected_edge_type is not None and edge_type[(a, b)] != only_projected_edge_type:
            continue
        if a in retained and b in retained:
            adj[a].append(b)
            adj[b].append(a)
            kept_edges.append((a, b, len_p2, len_h2, h))
    groups = []
    unseen = set(retained)
    while unseen:
        start = unseen.pop()
        stack = [start]
        group = [start]
        while stack:
            for u in adj[stack.pop()]:
                if u in unseen:
                    unseen.remove(u)
                    stack.append(u)
                    group.append(u)
        groups.append(len(group))
    return kept_edges, sorted(groups, reverse=True)


def retained_root_distance(keep, start, finish):
    if not keep[start] or not keep[finish]:
        return None
    todo = deque([(start, 0)])
    seen = {start}
    while todo:
        u, distance = todo.popleft()
        if u == finish:
            return distance
        for v in root_adjacency[u]:
            if keep[v] and v not in seen:
                seen.add(v)
                todo.append((v, distance + 1))
    return None


acceptance = []
for percentile in [25, 50, 75, 100]:
    w2 = float(np.percentile(v_hidden2, percentile))
    keep = v_hidden2 <= w2 + 1e-11
    kept_edges, groups = components(keep)
    _, short_edge_components = components(keep, 'S')
    _, long_edge_components = components(keep, 'L')
    short = sum(1 for e in kept_edges if e[-1] > 1)
    face_triangles = sum(1 for a, b, c in triangles if keep[a] and keep[b] and keep[c])
    physical_short = sum(1 for e in kept_edges if abs(e[2] - phys_shells[0][0]) < 1e-8)
    physical_long = len(kept_edges) - physical_short
    accepted_triangle_types = Counter(
        triangle_types[i] for i, (a, b, c) in enumerate(triangles)
        if keep[a] and keep[b] and keep[c]
    )
    assert sum(accepted_triangle_types.values()) == face_triangles
    mixed_square_types = {
        'SS': physical_short**2,
        'SL': 2 * physical_short * physical_long,
        'LL': physical_long**2,
    }
    assert sum(mixed_square_types.values()) == len(kept_edges)**2
    factor_n = int(keep.sum())
    acceptance.append({
        'percentile': percentile,
        'perpendicularWindowRadius': math.sqrt(w2),
        'acceptedSites': factor_n,
        'survivingRootEdges': len(kept_edges),
        'survivingMultiBitRootShortcuts': short,
        'shortProjectedRootEdges': physical_short,
        'longProjectedRootEdges': physical_long,
        'survivingIntraE8Triangles': face_triangles,
        'triangleProjectedEdgePatterns': dict(sorted(accepted_triangle_types.items())),
        'connectedComponents': len(groups),
        'largestComponent': groups[0] if groups else 0,
        'shortEdgeOnlyComponents': len(short_edge_components),
        'shortEdgeOnlyLargestComponent': short_edge_components[0] if short_edge_components else 0,
        'longEdgeOnlyComponents': len(long_edge_components),
        'longEdgeOnlyLargestComponent': long_edge_components[0] if long_edge_components else 0,
        'sampleMasksAccepted': {
            'zero': bool(keep[0]),
            'allEight': bool(keep[255]),
            'firstFour': bool(keep[15]),
        },
        'sampleShortestRootPaths': {
            'zeroToAllEight': retained_root_distance(keep, 0, 255),
            'zeroToFirstFour': retained_root_distance(keep, 0, 15),
        },
        'twoLevelWindowedProduct': {
            'vertices': factor_n**2,
            'factorRootEdges': len(kept_edges),
            'rootNeighborEdges': 2 * len(kept_edges) * factor_n,
            'mixedFactorSquares': len(kept_edges)**2,
            'mixedSquareProjectedEdgeFamilies': mixed_square_types,
            'withinFactorTriangles': 2 * face_triangles * factor_n,
        },
    })


result = {
    'construction': 'E8 Coxeter element of explicit eight simple-root reflections; select eigenplanes m={1,11,19,29}',
    'coxeterNumber': 30,
    'e8Exponents': sorted(exponents.tolist()),
    'h4Exponents': sorted(H4_EXP),
    'physicalProjectorRank': 4,
    'hiddenProjectorRank': 4,
    'projectorOrthogonalityError': float(np.max(np.abs(p @ q))),
    'twoShellRmsDeviation': actual_shell_error,
    'coxeterOrderControl': {
        'trials': len(coxeter_order_controls),
        'worstTwoShellRmsDeviation': max(row['twoShellRmsDeviation'] for row in coxeter_order_controls),
        'maxAbsRadialRatioErrorAgainstPhi': max(abs(row['outerInnerRadiusRatio'] - phis)
                                             for row in coxeter_order_controls),
    },
    'randomFourPlaneControl': {
        'trials': len(random_four_plane_errors),
        'bestTwoShellRmsDeviation': min(random_four_plane_errors),
        'medianTwoShellRmsDeviation': float(np.median(random_four_plane_errors)),
    },
    'all240E8RootPhysicalSquaredRadii': phys_shells,
    'all240E8RootHiddenSquaredRadii': hidden_shells,
    'physicalShellRadialRatio': radial_ratio,
    'goldenRatio': phis,
    'ratioMinusPhi': None if radial_ratio is None else radial_ratio - phis,
    'h4ReflectionClosure': closure,
    'innerOuterH4Directions': direction_alignment,
    'inducedRootEdges': len(edges),
    'projectedRootEdgeSquaredLengthShells': edge_shells,
    'edgePhysicalPlusHiddenSquaredNormError': edge_length_split_error,
    'rootEdgesWithMoreThanOneBitChange': sum(1 for e in edges if e[-1] > 1),
    'acceptanceWindowAudit': acceptance,
    'limitation': 'Finite centered 0/1 simple-root cube is not Weyl-invariant nor a complete infinite E8 cut-and-project acceptance-window graph.',
}

if __name__ == '__main__':
    print('E8_H4_PROJECTION ' + json.dumps(result))

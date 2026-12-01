"""Equidistribution audit on accepted E8 -> H3 spatial multilattices.

Run: python phi-transport-e8-h3-equidistribution.py

Uses the existing exact E8 Coxeter -> H4 projector, then chooses one
antipodal H4 root axis as a *candidate* time direction. The remaining
orthogonal three-space has a 30-root H3 system. Time is counted among the
five acceptance-window coordinates; it is not inferred dynamically.

Three deliberately distinct controls are compared:
  1. The original finite 0/1 simple-root cube and its two-eight-bit product.
  2. Enlarging, non-Weyl-invariant simple-root coefficient boxes.
  3. Complete E8 integer/half-integer lattice points inside spherical
     physical-3D and perpendicular-5D acceptance windows (no coefficient
     truncation). Genuine E8 root-neighbor edges, multiplicities, and
     reversible undirected path pairs are retained.

The stochastic-walk marginal is detailed-balanced but not an individually
invertible microscopic update. None of these tests derives gravity.
"""

import json
import math
import runpy
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import null_space
from scipy.sparse.csgraph import connected_components


HERE = Path(__file__).resolve().parent
geo = runpy.run_path(str(HERE / 'phi-transport-e8-h4-projection.py'))
roots = geo['roots']
simple = geo['simple']

values, vectors = np.linalg.eigh(geo['p'])
h4_basis = vectors[:, values > .5]
outer_shell = abs(geo['root_phys2'] - geo['phys_shells'][-1][0]) < 1e-8
outer_h4 = roots[outer_shell] @ h4_basis
outer_h4 /= np.linalg.norm(outer_h4, axis=1)[:, None]
time_axis = outer_h4[0]
spatial = h4_basis @ null_space(time_axis[None, :])
internal = null_space(spatial.T)
assert spatial.shape == (8, 3) and internal.shape == (8, 5)
assert np.allclose(spatial @ spatial.T + internal @ internal.T, np.eye(8))

h3_roots = outer_h4[np.abs(outer_h4 @ time_axis) < 1e-9]
assert len(h3_roots) == 30

root_doubled = np.rint(2 * roots).astype(np.int16)
assert np.max(np.abs(2 * roots - root_doubled)) < 1e-13
root_coeff = np.rint(roots @ np.linalg.inv(simple)).astype(np.int16)
assert np.max(np.abs(root_coeff @ simple - roots)) < 1e-12
half_roots = [i for i, d in enumerate(root_doubled)
              if next(x for x in d if x) > 0]
assert len(half_roots) == 120


def angular_probes(count=240):
    k = np.arange(count) + .5
    z = 1 - 2 * k / count
    a = 2 * np.pi * k * ((1 + np.sqrt(5)) / 2)
    return np.column_stack((np.sqrt(1 - z*z) * np.cos(a),
                            np.sqrt(1 - z*z) * np.sin(a), z))


directions = angular_probes()


def stats_from_root_counts(root_indices, counts):
    """Exact edge-weighted spatial moments; directions with |dx|=0 excluded."""
    counts = np.asarray(counts, dtype=np.int64)
    dx = roots[root_indices] @ spatial
    total = int(counts.sum())
    raw = np.einsum('n,ni,nj->ij', counts, dx, dx) / total
    eig = np.linalg.eigvalsh(raw)
    length = np.linalg.norm(dx, axis=1)
    moving = length > 1e-9
    unit = dx[moving] / length[moving, None]
    mass = counts[moving]
    second = np.einsum('n,ni,nj->ij', mass, unit, unit) / mass.sum()
    unit_eig = np.linalg.eigvalsh(second)
    projection = directions @ unit.T
    m2 = (projection**2) @ mass / mass.sum()
    m4 = (projection**4) @ mass / mass.sum()
    m6 = (projection**6) @ mass / mass.sum()
    support = np.count_nonzero(root_coeff[root_indices], axis=1)
    support_counts = Counter()
    for h, n in zip(support, counts):
        support_counts[int(h)] += int(n)
    return {
        'edges': total,
        'zeroSpatialDisplacementEdges': int(counts[~moving].sum()),
        'rawStepCovarianceEigenvalues': eig.tolist(),
        'rawStepAnisotropyRatio': float(eig[-1] / eig[0]),
        'unitStepCovarianceEigenvalues': unit_eig.tolist(),
        'unitStepAnisotropyRatio': float(unit_eig[-1] / unit_eig[0]),
        'degree2MomentMaxDeviationFromSphere': float(np.max(np.abs(m2-1/3))),
        'degree4MomentMaxDeviationFromSphere': float(np.max(np.abs(m4-1/5))),
        'degree6MomentRange': [float(m6.min()), float(m6.max())],
        'degree6MomentMaxDeviationFromSphere': float(np.max(np.abs(m6-1/7))),
        'simpleRootCoordinateSupportDistanceCounts': dict(sorted(support_counts.items())),
    }


def native_factor(percentile):
    """Faithfully reuse the earlier 256-vertex cube and root-edge windows."""
    selected = geo['v_hidden2'] <= np.percentile(geo['v_hidden2'], percentile) + 1e-11
    ids = np.flatnonzero(selected)
    edges = [(a, b, h) for a, b, *_, h in geo['edges']
             if selected[a] and selected[b]]
    dx = np.array([geo['xyz'][b] - geo['xyz'][a] for a, b, _ in edges]) @ spatial
    covariance = (dx.T @ dx) / len(dx)
    eig = np.linalg.eigvalsh(covariance)

    # An authentic two-factor 8-bit x 8-bit product. Each factor separately
    # satisfies its original 4D H4 acceptance-window rule.
    binary = geo['masks'][ids].astype(np.int8)
    word_sums = (binary[:, None, :] + binary[None, :, :]).reshape(-1, 8)
    _, coefficient_counts = np.unique(word_sums, axis=0, return_counts=True)
    factor_positions = geo['xyz'][ids] @ spatial
    projected = (factor_positions[:, None, :] + factor_positions[None, :, :]).reshape(-1, 3)
    projected_unique, project_fiber, projected_counts = np.unique(
        np.round(projected, 9), axis=0, return_inverse=True, return_counts=True)
    factor_degrees = np.zeros(len(ids), dtype=np.int32)
    local = {int(original): i for i, original in enumerate(ids)}
    for a, b, _ in edges:
        factor_degrees[local[a]] += 1
        factor_degrees[local[b]] += 1
    joint_degrees = (factor_degrees[:, None]+factor_degrees[None, :]).ravel()
    degree_min = np.full(len(projected_counts), np.iinfo(np.int32).max, dtype=np.int32)
    degree_max = np.zeros(len(projected_counts), dtype=np.int32)
    np.minimum.at(degree_min, project_fiber, joint_degrees)
    np.maximum.at(degree_max, project_fiber, joint_degrees)
    varied = (projected_counts > 1) & (degree_min != degree_max)

    # Evolve the *actual* n^2 two-word product from the complement-pair
    # (00000000,11111111), whose total projected spatial coordinate is
    # the cube center. No quotient/lumpability assumption is made.
    a = np.array([local[u] for u, _, _ in edges] +
                 [local[v] for _, v, _ in edges], dtype=np.int32)
    b = np.array([local[v] for _, v, _ in edges] +
                 [local[u] for u, _, _ in edges], dtype=np.int32)
    graph = sparse.coo_matrix((np.ones(len(a)), (a,b)),
                              shape=(len(ids),len(ids))).tocsr()
    assert 0 in local and 255 in local
    center = (geo['xyz'][0]+geo['xyz'][255]) @ spatial
    norm = np.linalg.norm(projected_unique-center, axis=1)
    moving = norm > 1e-9
    unit = (projected_unique[moving]-center) / norm[moving, None]
    test_projections = unit @ directions.T
    second = test_projections**2
    sixth = test_projections**6
    probabilities = np.zeros((len(ids),len(ids)))
    probabilities[local[0],local[255]] = 1.
    product_walk = []
    for step in range(1,13):
        weighted = probabilities / (factor_degrees[:,None]+factor_degrees[None,:])
        probabilities = graph @ weighted + weighted @ graph
        if step in (1,2,4,8,12):
            fiber_mass = np.bincount(project_fiber, weights=probabilities.ravel(),
                                     minlength=len(projected_counts))
            w = fiber_mass[moving] / fiber_mass[moving].sum()
            m2, m6 = w @ second, w @ sixth
            product_walk.append({
                'steps': step,
                'degree2MaxDeviationFromSphere': float(np.max(np.abs(m2-1/3))),
                'degree6MomentSpan': float(m6.max()-m6.min()),
                'zeroSpatialPositionMass': float(fiber_mass[~moving].sum()),
                'totalProbability': float(probabilities.sum()),
            })
    hamming = Counter(h for _, _, h in edges)
    assert sum(hamming.values()) == len(edges)
    return {
        'hidden4WindowPercentile': percentile,
        'factor8BitStates': len(ids),
        'factorRootEdges': len(edges),
        'factorEdgeHamming8Counts': dict(sorted(hamming.items())),
        'factorSpatialCovarianceEigenvalues': eig.tolist(),
        'factorSpatialAnisotropyRatio': float(eig[-1] / eig[0]),
        'twoLevel16BitStates': len(ids)**2,
        'twoLevel16BitEdges': 2 * len(edges) * len(ids),
        'twoLevelCoefficientSumFibers': len(coefficient_counts),
        'twoLevelSpatialProjectionFibers': len(projected_counts),
        'twoLevelMaxSpatialMultiplicity': int(projected_counts.max()),
        'twoLevelMeanSpatialMultiplicity': float(projected_counts.mean()),
        'twoLevelSpatialFibersWithVariableMicroscopicDegree': int(varied.sum()),
        'twoLevelNativeProductOriginWalk': product_walk,
        'twoLevelStepAnisotropyEqualsFactor': True,
        'twoLevelHammingInterpretation':
            'Each undirected product edge changes one 8-bit word; its 16-bit '
            'Hamming distance equals that factor edge Hamming distance, and '
            'the other word has Hamming distance zero.',
    }


def coefficient_box(k, radius=3., window=2.):
    """Finite rectangular coefficient patch: diagnosed as a boundary control."""
    side = 2*k + 1
    total = side**8
    powers = side**np.arange(8, dtype=np.int64)
    sp = simple @ spatial
    perpendicular = simple @ internal
    selected_codes = []
    selected_coeff = []
    accepted = np.zeros(total, dtype=bool)
    for start in range(0, total, 200000):
        code = np.arange(start, min(start+200000, total), dtype=np.int64)
        coeff = ((code[:, None] // powers[None, :]) % side - k).astype(np.int16)
        inside = (np.sum((coeff @ sp)**2, axis=1) < radius**2-1e-9) & (
                  np.sum((coeff @ perpendicular)**2, axis=1) < window**2-1e-9)
        accepted[code[inside]] = True
        selected_codes.append(code[inside])
        selected_coeff.append(coeff[inside])
    codes = np.concatenate(selected_codes)
    coeff = np.concatenate(selected_coeff)
    counts = []
    for idx in half_roots:
        shift = root_coeff[idx]
        bound = np.all((coeff + shift >= -k) & (coeff + shift <= k), axis=1)
        dest = codes[bound] + shift @ powers
        counts.append(int(accepted[dest].sum()))
    return {
        'coefficientHalfWidth': k,
        'candidateCoefficientSites': total,
        'acceptedSites': len(codes),
        **stats_from_root_counts(half_roots, counts),
    }


def e8_doubled_sphere(radius_squared):
    """All E8 sites inside the given 8D sphere, including both E8 cosets.

    If y=2*x then all eight y coordinates have common parity and
    sum(y) is divisible by four. This is the exact E8 lattice.
    """
    bound = int(math.floor(4*radius_squared+1e-9))
    points = []

    def enumerate_coordinates(depth, length2, total, parity, current):
        if depth == 8:
            if total % 4 == 0:
                points.append(tuple(current))
            return
        max_abs = math.isqrt(bound-length2)
        for x in range(-max_abs, max_abs+1):
            if x % 2 != parity:
                continue
            current.append(x)
            enumerate_coordinates(depth+1, length2+x*x, total+x, parity, current)
            current.pop()

    for parity in (0, 1):
        enumerate_coordinates(0, 0, 0, parity, [])
    return np.asarray(points, dtype=np.int16)


def exact_sphere(radius, window, path_steps=(1,2,4,8,12)):
    """No coefficient-box truncation: full accepted 8D E8 lattice ball."""
    all_points = e8_doubled_sphere(radius**2+window**2)
    x = all_points / 2
    inside = (np.sum((x @ spatial)**2, axis=1) < radius**2-1e-9) & (
              np.sum((x @ internal)**2, axis=1) < window**2-1e-9)
    sites = all_points[inside]
    n = len(sites)
    max_coord = int(math.ceil(2*math.hypot(radius, window)))+2
    base = 2*max_coord+1
    powers = base**np.arange(8, dtype=np.int64)
    codes = (sites.astype(np.int64)+max_coord) @ powers
    order = np.argsort(codes)
    codes, sites = codes[order], sites[order]
    assert np.unique(codes).size == n
    # A root step changes each doubled coordinate by at most two. The +2
    # margin prevents a base-encoded neighbor from wrapping across digits.
    assert np.max(np.abs(sites)) <= max_coord-2

    counts, sources, destinations = [], [], []
    for i in half_roots:
        dest = codes + root_doubled[i] @ powers
        j = np.searchsorted(codes, dest)
        valid = j < n
        found = np.zeros(n, dtype=bool)
        found[valid] = codes[j[valid]] == dest[valid]
        sources.append(np.flatnonzero(found))
        destinations.append(j[found])
        counts.append(int(found.sum()))
    src, dst = np.concatenate(sources), np.concatenate(destinations)
    edge_count = len(src)
    assert edge_count == sum(counts)
    adj = sparse.coo_matrix((np.ones(2*edge_count, dtype=float),
                             (np.r_[src,dst], np.r_[dst,src])),
                            shape=(n,n)).tocsr()
    comps, labels = connected_components(adj, directed=False)
    degrees = np.asarray(adj.sum(axis=1)).ravel()
    assert np.min(degrees) > 0

    positions = (sites / 2) @ spatial
    rounded = np.round(positions, 9)
    _, fiber, multiplicities = np.unique(
        rounded, axis=0, return_inverse=True, return_counts=True)
    degree_min = np.full(len(multiplicities), np.inf)
    degree_max = np.zeros(len(multiplicities))
    np.minimum.at(degree_min, fiber, degrees)
    np.maximum.at(degree_max, fiber, degrees)
    varied = (multiplicities > 1) & (degree_min != degree_max)
    # Strong-lumpability check: two hidden lifts at the same projected point
    # must have identical probability distributions over destination fibers.
    # Test deterministic first-two-lift witnesses for up to 512 fibers; one
    # nonzero total-variation distance disproves exact quotient Markovicity.
    sort_fiber = np.argsort(fiber, kind='stable')
    group_starts = np.r_[0, np.cumsum(multiplicities)]
    tv_values = []
    for f in np.flatnonzero(multiplicities > 1)[:512]:
        a, b = sort_fiber[group_starts[f]:group_starts[f]+2]
        dist = []
        for u in (a,b):
            neighbor_fibers = fiber[adj.indices[adj.indptr[u]:adj.indptr[u+1]]]
            distinct, neighbor_counts = np.unique(neighbor_fibers, return_counts=True)
            dist.append({int(v): int(n)/float(degrees[u])
                         for v, n in zip(distinct, neighbor_counts)})
        tv_values.append(.5 * sum(abs(dist[0].get(k, 0)-dist[1].get(k, 0))
                                  for k in dist[0].keys() | dist[1].keys()))
    origin_matches = np.flatnonzero(np.all(sites == 0, axis=1))
    assert len(origin_matches) == 1
    origin = int(origin_matches[0])

    radii = np.linalg.norm(positions, axis=1)
    nonzero = radii > 1e-9
    unit_position = positions[nonzero] / radii[nonzero, None]
    angular_six = (unit_position @ directions.T)**6
    p = np.zeros(n)
    p[origin] = 1.
    path_results = []
    for step in range(1, max(path_steps)+1):
        # One unbiased neighbor choice per step. This Markov *marginal* is
        # detailed-balanced on the undirected accepted root graph; it is not
        # an individually reversible or causal microscopic update.
        p = adj @ (p / degrees)
        if step in path_steps:
            mass = float(p[nonzero].sum())
            moments = (p[nonzero] / mass) @ angular_six
            path_results.append({
                'steps': step,
                'angular6MomentSpan': float(moments.max()-moments.min()),
                'angular6MaxDeviationFromSphere': float(np.max(np.abs(moments-1/7))),
                'zeroSpatialPositionMass': float(1-mass),
                'totalProbability': float(p.sum()),
            })

    return {
        'physical3Radius': radius,
        'perpendicular5Radius': window,
        'fullE8SphereSitesBeforeWindows': len(all_points),
        'acceptedSites': n,
        'connectedComponents': int(comps),
        'largestComponentSites': int(np.bincount(labels).max()),
        'degreeMinimumMedianMaximum': np.percentile(degrees,[0,50,100]).tolist(),
        'projected3DFibers': int(len(multiplicities)),
        'projected3DFibersWithMultiplicity': int(np.sum(multiplicities>1)),
        'projected3DFibersWithVariableMicroscopicDegree': int(varied.sum()),
        'projected3DMeanMultiplicity': float(multiplicities.mean()),
        'projected3DMaxMultiplicity': int(multiplicities.max()),
        'projectedQuotientLumpabilitySamplePairs': len(tv_values),
        'projectedQuotientMaxTotalVariationOfSampledPair': float(max(tv_values)),
        'projectedQuotientSampledPairsFailingStrongLumpability': int(
            sum(tv > 1e-12 for tv in tv_values)),
        'endpointAngularTestProbeDirections': len(directions),
        'originPathWalk': path_results,
        **stats_from_root_counts(half_roots, counts),
    }


def benchmark():
    h3 = h3_roots @ null_space(time_axis[None,:])
    h3 /= np.linalg.norm(h3, axis=1)[:,None]
    proj = directions @ h3.T
    cubic = np.vstack((np.eye(3), -np.eye(3)))
    cubic_proj = directions @ cubic.T
    return {
        'H4RootCount': len(outer_h4),
        'perpendicularH3RootCount': len(h3),
        'spatialMoment2Error': float(np.max(np.abs(np.mean(proj**2,axis=1)-1/3))),
        'spatialMoment4Error': float(np.max(np.abs(np.mean(proj**4,axis=1)-1/5))),
        'spatialMoment6Error': float(np.max(np.abs(np.mean(proj**6,axis=1)-1/7))),
        'cubic6DirectionMoment2Error': float(np.max(np.abs(np.mean(
            cubic_proj**2,axis=1)-1/3))),
        'cubic6DirectionMoment4Error': float(np.max(np.abs(np.mean(
            cubic_proj**4,axis=1)-1/5))),
    }


if __name__ == '__main__':
    result = {
        'construction': 'Full E8 lattice; exact 4D H4 Coxeter projector; selected '
                        'H4 time axis; 3D H3 spatial projector; orthogonal '
                        '5D acceptance; 240 undirected E8 root hops.',
        'H3Benchmark': benchmark(),
        'native8BitAnd16BitFactor': [native_factor(x) for x in (25,50,75,100)],
        'biasedCoefficientBoxControl': [coefficient_box(k) for k in (1,2,3,4)],
        'exactSphericalWindows': [exact_sphere(*args) for args in
                                  ((2.,1.5),(2.5,1.75),(3.,2.))],
        'interpretation':
            'Exact H3 symmetry of spherical acceptance enforces isotropic '
            'second and fourth edge moments. It does NOT follow from the '
            'non-Weyl-invariant 8-bit cube or rectangular coefficient patches. '
            'The sixth angular moment and finite-domain path effects remain.',
        'limitations': [
            'Selected H4 time axis and acceptance rule are hypotheses, not dynamics.',
            'Finite sphere radii vary domain size, not lattice spacing or a continuum limit.',
            'Actual projected sites have multiple E8 lifts; the quotient is not automatically lumpable.',
            'The native 16-bit Hamming test is a finite two-8-bit-word product; '
            'the full E8 sphere reports changed simple-root coordinates, not binary Hamming.',
            'Unbiased Markov path marginals satisfy detailed balance but are not '
            'closed reversible microscopic source-plus-probe transport.',
            'Exact spatial isotropy does not derive causal signature, gravity, or G.',
        ],
    }
    print('E8_H3_EQUIDISTRIBUTION ' + json.dumps(result))

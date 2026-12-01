"""Reversible charged-transport control on a finite E8->H4 multilattice.

Run: python phi-transport-e8-multilattice-dynamics.py

This is a controlled Abelian field+charge benchmark, not a gravity derivation.
It compares (1) externally recorded discrete charge hops with a work ledger,
and (2) autonomous continuous matter motion on authentic E8 root edges under
an exactly conserved quadratic minimal-coupling Hamiltonian. The latter needs
no external hop coin or energy ledger, but vertex scattering is still missing.
All curvature uses E8 root-edge triangles and commuting E8xE8 squares under
a finite H4 hidden-space window.
"""
import argparse
import json
import math
import runpy
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg


cli = argparse.ArgumentParser()
cli.add_argument('--window', type=int, choices=(25, 50, 75, 100), default=25)
cli.add_argument('--h', type=float, default=.045)
cli.add_argument('--steps', type=int, default=12)
cli.add_argument('--post-hop-steps', type=int, default=6)
cli.add_argument('--matter-steps', type=int, default=24)
args = cli.parse_args()
assert (0 < args.h <= .1 and 0 < args.steps <= 100 and
        0 < args.post_hop_steps <= 100 and 0 < args.matter_steps <= 100)

geo = runpy.run_path(str(Path(__file__).resolve().with_name(
    'phi-transport-e8-h4-projection.py')))
hidden_r2 = geo['v_hidden2']
cutoff2 = float(np.percentile(hidden_r2, args.window))
keep = hidden_r2 <= cutoff2 + 1e-11
factor_masks = np.flatnonzero(keep).tolist()
n = len(factor_masks)
assert n == {25: 70, 50: 128, 75: 194, 100: 256}[args.window]
local = {original: i for i, original in enumerate(factor_masks)}
factor_edges = [(local[a], local[b], geo['edge_type'][(a, b)])
                for a, b, *_ in geo['edges'] if keep[a] and keep[b]]
factor_triangles = [(local[a], local[b], local[c])
                    for a, b, c in geo['triangles'] if keep[a] and keep[b] and keep[c]]
assert len(factor_edges) == {25: 355, 50: 813, 75: 1327, 100: 1883}[args.window]
assert len(factor_triangles) == {25: 604, 50: 1450, 75: 2308, 100: 3134}[args.window]

neighbors = [[] for _ in range(n)]
for a, b, kind in factor_edges:
    neighbors[a].append(b)
    neighbors[b].append(a)


def distances(start):
    d = [-1] * n
    d[start] = 0
    todo = deque([start])
    while todo:
        a = todo.popleft()
        for b in neighbors[a]:
            if d[b] < 0:
                d[b] = d[a] + 1
                todo.append(b)
    assert -1 not in d
    return d


# Pick two endpoints by graph distance rather than physical/bit-coordinate fit.
home = local[0]
distance_home = distances(home)
target = max(range(n), key=lambda i: (distance_home[i], -factor_masks[i]))
separation = distance_home[target]
assert separation >= 2
route = [home]
while route[-1] != target:
    current = route[-1]
    next_site = min((v for v in neighbors[current]
                     if distances(v)[target] == distances(current)[target] - 1),
                    key=lambda v: factor_masks[v])
    route.append(next_site)
assert len(route) == separation + 1

vertices = n * n


def point(a, b):
    return a * n + b


edges = []
lookup = {}


def add_edge(u, v, level, kind):
    assert u < v and (u, v) not in lookup
    lookup[(u, v)] = len(edges)
    edges.append((u, v, level, kind))


for a, b, kind in factor_edges:
    for k in range(n):
        add_edge(point(a, k), point(b, k), 0, kind)
for a, b, kind in factor_edges:
    for k in range(n):
        add_edge(point(k, a), point(k, b), 1, kind)
edge_n = len(edges)
assert edge_n == 2 * len(factor_edges) * n


def directed(u, v):
    a, b = min(u, v), max(u, v)
    idx = lookup[(a, b)]
    return idx, (1 if u < v else -1)


face_rows, face_cols, face_signs = [], [], []
face_info = []
row_bound = np.zeros(edge_n)


def add_face(cycle, family, cross_class):
    assert cycle[0] == cycle[-1]
    face_id = len(face_info)
    steps = [directed(cycle[i], cycle[i + 1])
             for i in range(len(cycle) - 1)]
    assert len(steps) in (3, 4)
    for e, sign in steps:
        face_rows.append(face_id)
        face_cols.append(e)
        face_signs.append(sign)
        row_bound[e] += len(steps)
    face_info.append((family, cross_class))


factor_edge_kind = {(a, b): kind for a, b, kind in factor_edges}
for a, b, c in factor_triangles:
    tri_kinds = [factor_edge_kind[(a, b)], factor_edge_kind[(a, c)],
                 factor_edge_kind[(b, c)]]
    cross = len(set(tri_kinds)) > 1
    for k in range(n):
        add_face([point(a, k), point(b, k), point(c, k), point(a, k)],
                 'triangle', cross)
        add_face([point(k, a), point(k, b), point(k, c), point(k, a)],
                 'triangle', cross)
for a, b, family_a in factor_edges:
    for c, d, family_b in factor_edges:
        add_face([point(a, c), point(b, c), point(b, d),
                  point(a, d), point(a, c)], 'crossLevelSquare',
                 family_a != family_b)

face_n = len(face_info)
assert face_n == 2 * len(factor_triangles) * n + len(factor_edges)**2
assert Counter(x[0] for x in face_info) == {
    'triangle': 2 * len(factor_triangles) * n,
    'crossLevelSquare': len(factor_edges)**2,
}
C_all = sparse.coo_matrix((face_signs, (face_rows, face_cols)),
                          shape=(face_n, edge_n), dtype=float).tocsr()
del face_rows, face_cols, face_signs

u = np.fromiter((e[0] for e in edges), dtype=np.int32)
v = np.fromiter((e[1] for e in edges), dtype=np.int32)
incidence = sparse.coo_matrix((np.r_[np.ones(edge_n), -np.ones(edge_n)],
                               (np.r_[u, v], np.r_[np.arange(edge_n),
                                                  np.arange(edge_n)])),
                              shape=(vertices, edge_n)).tocsr()
boundary_of_boundary = C_all @ incidence.T
boundary_of_boundary.eliminate_zeros()
assert boundary_of_boundary.nnz == 0

face_info_array = np.array(face_info, dtype=object)
all_rows = np.ones(face_n, dtype=bool)
controls = {
    'allFaces': all_rows,
    'noCrossLevelSquares': face_info_array[:, 0] == 'triangle',
    'noMixedGoldenFamilies': face_info_array[:, 1] == False,
}
H = args.h
operator_bound = float(row_bound.max())
assert H * H * operator_bound < 4

source = point(home, home)
sink = point(target, home)
initial_route = [point(a, home) for a in route]
initial_electric = np.zeros(edge_n)
for p0, p1 in zip(initial_route[:-1], initial_route[1:]):
    ei, sign = directed(p0, p1)
    initial_electric[ei] += sign
initial_position = (source, sink)


def expected_charges(position, charges=(1., -1.)):
    rho = np.zeros(vertices)
    for pos, charge in zip(position, charges):
        rho[pos] += charge
    return rho


def energy(connection, electric, C):
    curl_a, curl_e = C @ connection, C @ electric
    return float(electric @ electric + curl_a @ curl_a - H * (curl_e @ curl_a))


def forward(connection, electric, C):
    electric -= H * (C.T @ (C @ connection))
    connection += H * electric


def inverse(connection, electric, C):
    connection -= H * electric
    electric += H * (C.T @ (C @ connection))


def charge_hop(connection, electric, reservoir, position, particle,
               new_site, C, charges=(1., -1.)):
    positions = list(position)
    old_site = positions[particle]
    edge_id, direction = directed(old_site, new_site)
    q = charges[particle]
    delta = -q * direction
    # Exactly the change in I for E_e <- E_e+delta at fixed A.
    curvature_at_edge = (C.T @ (C @ connection))[edge_id]
    work = 2 * delta * electric[edge_id] + delta**2 - H * delta * curvature_at_edge
    electric[edge_id] += delta
    positions[particle] = new_site
    reservoir -= work
    assert reservoir > 0
    return reservoir, tuple(positions), float(work)


def candidate_work(connection, electric, C, charge_site, target_site):
    works = {'toward': [], 'away': [], 'lateral': []}
    ca = C.T @ (C @ connection)
    a, b = divmod(charge_site, n)
    target_a, target_b = divmod(target_site, n)
    old_distance = distances(a)[target_a] + distances(b)[target_b]
    near = [point(z, b) for z in neighbors[a]] + [point(a, z) for z in neighbors[b]]
    for site in near:
        z_a, z_b = divmod(site, n)
        new_distance = distances(z_a)[target_a] + distances(z_b)[target_b]
        edge_id, sign = directed(charge_site, site)
        delta = -sign
        work = float(2 * delta * electric[edge_id] + delta**2 -
                     H * delta * ca[edge_id])
        direction = ('toward' if new_distance < old_distance else
                     'away' if new_distance > old_distance else 'lateral')
        works[direction].append(work)
    return {label: {'count': len(values),
                    'mean': (float(np.mean(values)) if values else None),
                    'minimum': (min(values) if values else None)}
            for label, values in works.items()}


reports = []
for label, rows in controls.items():
    C = C_all[rows, :]
    A = np.zeros(edge_n)
    E = initial_electric.copy()
    pos = initial_position
    reservoir = 100.
    initial_I = energy(A, E, C)
    initial_total = initial_I + reservoir
    max_field_energy_error, max_gauss_error = 0., 0.
    assert np.max(np.abs(incidence @ E - expected_charges(pos))) < 1e-12
    at_start = candidate_work(A, E, C, source, sink)
    for _ in range(args.steps):
        forward(A, E, C)
        max_field_energy_error = max(max_field_energy_error,
                                     abs(energy(A, E, C) - initial_I))
        max_gauss_error = max(max_gauss_error,
                              float(np.max(np.abs(incidence @ E - expected_charges(pos)))))
    at_12 = candidate_work(A, E, C, source, sink)
    b_energy_before = float(np.sum(E[np.array([x[2] == 1 for x in edges])]**2))
    e_before = E.copy()
    a_before = A.copy()
    reservoir, pos, work = charge_hop(A, E, reservoir, pos, 0,
                                      point(route[1], home), C)
    hop_gauss = float(np.max(np.abs(incidence @ E - expected_charges(pos))))
    hop_total_error = abs(energy(A, E, C) + reservoir - initial_total)
    # Charge conjugation is a stringent signed-response control: reverse all
    # source charges and fields, while preserving the same geometric hop coin.
    bar_A, bar_E = -a_before, -e_before
    bar_reservoir, bar_pos, bar_work = charge_hop(
        bar_A, bar_E, 100., initial_position, 0, point(route[1], home), C,
        charges=(-1., 1.))
    charge_conjugation_error = max(
        abs(bar_work - work), abs(bar_reservoir - reservoir),
        float(np.max(np.abs(bar_E + E))),
        float(np.max(np.abs(bar_A + A))))
    assert bar_pos == pos and charge_conjugation_error < 1e-10
    # Advance the coupled field with the source genuinely at its new site,
    # then rewind the nontrivial field segment and the charge hop.
    moved_I = energy(A, E, C)
    moved_field_norm_error, moved_gauss_error = 0., 0.
    for _ in range(args.post_hop_steps):
        forward(A, E, C)
        moved_field_norm_error = max(moved_field_norm_error,
                                     abs(energy(A, E, C) - moved_I))
        moved_gauss_error = max(moved_gauss_error, float(np.max(
            np.abs(incidence @ E - expected_charges(pos)))))
    for _ in range(args.post_hop_steps):
        inverse(A, E, C)
    # The inverse hop has its own exact field-energy settlement.
    reservoir, pos, inverse_work = charge_hop(A, E, reservoir, pos, 0,
                                              source, C)
    inverse_hop_error = float(np.max(np.abs(E - e_before)))
    for _ in range(args.steps):
        inverse(A, E, C)
    rewind_error = float(max(np.max(np.abs(A)), np.max(np.abs(E-initial_electric)),
                             abs(reservoir - 100.), abs(work+inverse_work)))
    assert pos == initial_position
    assert max_field_energy_error < 1e-7
    assert max_gauss_error < 1e-8 and hop_gauss < 1e-8
    assert moved_gauss_error < 1e-8 and moved_field_norm_error < 1e-7
    assert hop_total_error < 1e-7 and rewind_error < 1e-8
    reports.append({
        'mode': label, 'activeFaces': int(C.shape[0]),
        'initialNorm': initial_I,
        'normDriftPreHop': max_field_energy_error,
        'maxPinnedGaussError': max_gauss_error,
        'sourceCandidateWorkAtTime0': at_start,
        'sourceCandidateWorkPreHop': at_12,
        'electricEnergyOnOtherFactorPreHop': b_energy_before,
        'chosenChargeHopWorkPreHop': work,
        'energyLedgerErrorAfterHop': hop_total_error,
        'mobileGaussErrorAfterHop': hop_gauss,
        'mobileNormDriftPostHop': moved_field_norm_error,
        'mobileGaussErrorPostHop': moved_gauss_error,
        'signedChargeConjugationError': charge_conjugation_error,
        'inverseHopFieldError': inverse_hop_error,
        'fullRewindError': rewind_error,
    })


# Static null: on an ordinary incidence graph the minimum-electric-field
# interaction between stationary charges depends on D D^T, not the curl faces.
# The Green response for one point with mean-zero background lets us read off
# the sign of the two-charge cross energy without inventing a pair potential.
laplacian = incidence @ incidence.T
rhs = np.full(vertices, -1. / vertices)
rhs[sink] += 1
potential, info = cg(laplacian, rhs, rtol=2e-10, atol=0., maxiter=20000)
assert info == 0
potential -= potential.mean()
laplacian_residual = float(np.max(np.abs(laplacian @ potential - rhs)))
assert laplacian_residual < 1e-7
base_cross = potential[source]
driving = []
start_a, start_b = divmod(source, n)
for candidate in [point(z, start_b) for z in neighbors[start_a]] + [
        point(start_a, z) for z in neighbors[start_b]]:
    old_dist = distances(start_a)[target] + distances(start_b)[home]
    next_a, next_b = divmod(candidate, n)
    new_dist = distances(next_a)[target] + distances(next_b)[home]
    driving.append({
        'relativeGraphDirection': ('toward' if new_dist < old_dist else
                                   'away' if new_dist > old_dist else 'lateral'),
        'likeChargeCrossEnergyChange': 2 * (potential[candidate] - base_cross),
        'oppositeChargeCrossEnergyChange': -2 * (potential[candidate] - base_cross),
    })
groups = {}
for name in ['toward', 'away', 'lateral']:
    subset = [x for x in driving if x['relativeGraphDirection'] == name]
    groups[name] = {
        'count': len(subset),
        'meanLikeChargeCrossEnergyChange': float(np.mean([x['likeChargeCrossEnergyChange']
                                                         for x in subset])) if subset else None,
        'meanOppositeChargeCrossEnergyChange': float(np.mean([x['oppositeChargeCrossEnergyChange']
                                                             for x in subset])) if subset else None,
    }


# Truly autonomous *within the selected edges*: minimal-coupling Hamiltonian
# H = (||E||² + ||C A||² + sum_i (P_i+q_i sigma_i A_ei)²)/2.
# x_i is a charge's continuous barycentric coordinate on an authentic root
# edge; rho(x)=rho_at_start-D sum_i(q_i sigma_i x_i e_i).
# The canonical equations give xdot_i=P_i+q_i sigma_i A_ei and
# Edot=-C.T C A-sum_i q_i sigma_i xdot_i e_i, preserving Gauss dynamically.
# Since H is quadratic while each particle stays on its chosen edge, the
# implicit midpoint map conserves H EXACTLY and is symmetric/reversible.
# There is no prescribed hop coin or energy ledger in this Hamiltonian test.
source_next = point(route[1], home)
sink_prev = point(route[-2], home)
sink_b_neighbor = point(target, min(neighbors[home], key=lambda a: factor_masks[a]))
matter_tests = []
matter_gauge_errors = []
for face_mode, face_rows_on in controls.items():
    C = C_all[face_rows_on, :]
    def curl_laplacian(z):
        return C.T @ (C @ z)

    for edge_geometry, pair_edges in {
        'AA_toward': [(source, source_next), (sink, sink_prev)],
        'AB_crossLevel': [(source, source_next), (sink, sink_b_neighbor)],
    }.items():
        for sink_charge in (-1., 1.):
            charges = np.array((1., sink_charge))
            selected_edges = [directed(*pair_edges[i]) for i in range(2)]
            selected_idx = np.array([e for e, _ in selected_edges])
            signed_q = charges * np.array([s for _, s in selected_edges])
            assert selected_idx[0] != selected_idx[1]

            def apply_s(vec):
                z = np.zeros(edge_n)
                z[selected_idx] = signed_q * vec
                return z

            def apply_st(vec):
                return signed_q * vec[selected_idx]

            rho_at_start = np.full(vertices, -float(charges.sum()) / vertices)
            rho_at_start[source] += charges[0]
            rho_at_start[sink] += charges[1]
            init_x = np.array((.5, .5))
            init_P = np.zeros(2)
            init_A = np.zeros(edge_n)
            # Relax the electric field for the *fractional* charge density,
            # rather than attaching a costly artificial localized string.
            # The discrete minimal-energy solution has E=D.T phi.
            fractional_rho = rho_at_start - incidence @ apply_s(init_x)
            phi, converged = cg(laplacian, fractional_rho,
                                rtol=2e-11, atol=0., maxiter=20000)
            assert converged == 0
            init_E = incidence.T @ phi

            def hamiltonian(A, E, P):
                f = C @ A
                velocity = P + apply_st(A)
                return float(.5 * (E @ E + f @ f + velocity @ velocity))

            def canonical_step(A, E, x, P, h):
                h24 = (h * h / 4.)
                rhs = A + .5 * h * E - h24 * apply_s(P)
                mat = LinearOperator((edge_n, edge_n), dtype=float,
                                     matvec=lambda z: z + h24 * (
                                         curl_laplacian(z) + apply_s(apply_st(z))))
                midpoint_A, ok = cg(mat, rhs, x0=A + .5*h*E,
                                    rtol=5e-13, atol=0., maxiter=150)
                assert ok == 0
                midpoint_v = P + apply_st(midpoint_A)
                return (2*midpoint_A-A,
                        E-h*(curl_laplacian(midpoint_A)+apply_s(midpoint_v)),
                        x+h*midpoint_v, P.copy())

            A, E, x, P = (init_A.copy(), init_E.copy(),
                          init_x.copy(), init_P.copy())
            initial_energy = hamiltonian(A, E, P)
            initial_gauss = float(np.max(np.abs(
                incidence @ E - (rho_at_start - incidence @ apply_s(x)))))
            assert initial_gauss < 3e-9
            initial_acceleration = apply_st(E)
            max_energy_drift, max_gauss_residual = 0., initial_gauss
            initial_b_norm = float(np.sum(E[[e[2] == 1 for e in edges]]**2))
            bounds = [float(x.min()), float(x.max())]
            for tick in range(args.matter_steps):
                A, E, x, P = canonical_step(A, E, x, P, H)
                bounds[0] = min(bounds[0], float(x.min()))
                bounds[1] = max(bounds[1], float(x.max()))
                max_energy_drift = max(max_energy_drift,
                                        abs(hamiltonian(A, E, P)-initial_energy))
                max_gauss_residual = max(max_gauss_residual, float(np.max(np.abs(
                    incidence @ E - (rho_at_start - incidence @ apply_s(x))))))
            final_x = x.copy()
            final_velocity = P + apply_st(A)
            final_b_norm = float(np.sum(E[[e[2] == 1 for e in edges]]**2))
            for _ in range(args.matter_steps):
                A, E, x, P = canonical_step(A, E, x, P, -H)
            max_reversal = max(float(np.max(np.abs(A-init_A))),
                               float(np.max(np.abs(E-init_E))),
                               float(np.max(np.abs(x-init_x))),
                               float(np.max(np.abs(P-init_P))))
            assert bounds[0] >= 0 and bounds[1] <= 1, (
                'A charge crossed an edge boundary: port scattering is not yet implemented',
                face_mode, edge_geometry, sink_charge, bounds)
            assert max_energy_drift < 1e-8 and max_gauss_residual < 1e-8
            assert max_reversal < 1e-8

            # Independent finite gauge shift. P transforms so P+qA remains
            # invariant; with C D^T=0 this checks the full coupled equations.
            if sink_charge == -1 and edge_geometry == 'AA_toward':
                theta = np.sin(.017*np.arange(vertices))
                gauge = incidence.T @ theta
                shifted_A = init_A + gauge
                shifted_P = init_P - apply_st(gauge)
                standard = canonical_step(init_A, init_E, init_x, init_P, H)
                transformed = canonical_step(shifted_A, init_E, init_x,
                                             shifted_P, H)
                err = max(float(np.max(np.abs(transformed[0]-standard[0]-gauge))),
                          float(np.max(np.abs(transformed[1]-standard[1]))),
                          float(np.max(np.abs(transformed[2]-standard[2]))),
                          abs(hamiltonian(shifted_A,init_E,shifted_P)-initial_energy))
                assert err < 1e-8
                matter_gauge_errors.append({'mode':face_mode,'error':err})
                # Conventional EM time reversal: A and canonical P are odd,
                # E and positions even. The midpoint map should obey
                # F_h R = R F_-h, independently of recorded route history.
                reflected = canonical_step(-init_A, init_E, init_x, -init_P, H)
                inverse_base = canonical_step(init_A, init_E, init_x, init_P, -H)
                trev = max(float(np.max(np.abs(reflected[0]+inverse_base[0]))),
                           float(np.max(np.abs(reflected[1]-inverse_base[1]))),
                           float(np.max(np.abs(reflected[2]-inverse_base[2]))),
                           float(np.max(np.abs(reflected[3]+inverse_base[3]))))
                assert trev < 1e-10
                matter_gauge_errors[-1]['timeReversalError'] = trev

            matter_tests.append({
                'faceMode': face_mode,
                'edges': edge_geometry,
                'charges': charges.tolist(),
                'initialParticleAcceleration': initial_acceleration.tolist(),
                'particlePositionAfterSteps': final_x.tolist(),
                'particleVelocityAfterSteps': final_velocity.tolist(),
                'particleBoundsThroughout': bounds,
                'initialHamiltonian': initial_energy,
                'maxHamiltonianDrift': max_energy_drift,
                'maxGaussResidual': max_gauss_residual,
                'rewindError': max_reversal,
                'bFieldNorm2Change': final_b_norm-initial_b_norm,
                'noExternalRouteChoice': True,
            })

print('E8_MULTILATTICE_DYNAMICS ' + json.dumps({
    'finiteWindowPercentile': args.window,
    'factorSites': n, 'factorRootEdges': len(factor_edges),
    'factorTriangles': len(factor_triangles),
    'productSites': vertices, 'productRootEdges': edge_n,
    'productFaces': face_n, 'mixedLevelSquares': len(factor_edges)**2,
    'faceBoundarySquaredZero': boundary_of_boundary.nnz == 0,
    'operatorRowBound': operator_bound,
    'h': H, 'steps': args.steps, 'postHopSteps': args.post_hop_steps,
    'stabilityProductH2Bound': H**2*operator_bound,
    'sourceMask': factor_masks[home], 'sinkMask': factor_masks[target],
    'factorRootSeparation': separation,
    'factorShortestRouteMasks': [factor_masks[a] for a in route],
    'reversibleChargeAndFieldTests': reports,
    'electrostaticNull': {
        'laplacianResidual': laplacian_residual,
        'crossEnergyByMoveDirection': groups,
        'faceIndependence': 'L=D D^T uses E8 root edges but not triangle/square face selection',
    },
    'autonomousEdgeMatterHamiltonian': {
        'steps': args.matter_steps,
        'kineticMomentum': 'v_i=P_i+q_i sigma_i A_ei',
        'hamiltonian': 'H=(||E||^2+||C A||^2+sum_i(P_i+q_i sigma_i A_ei)^2)/2',
        'integration': 'implicit midpoint solves the quadratic coupled equations; exactly energy-preserving and time-reversible',
        'results': matter_tests,
        'gaugeCovariance': matter_gauge_errors,
        'limitation': 'Charges move autonomously within their assigned E8 root edges; no rule yet continues them through graph vertices. Uniform neutralizing background is used for two like charges. Physical time and photon propagation speed remain unspecified.',
    },
    'interpretation': 'Recorded charge hops satisfy Gauss exactly, exchange the positive gauge shadow norm with an energy ledger, and reverse exactly. Route selection is external and ledger is not derived kinetic energy. Static pair signs are generic Abelian electrostatics and cannot establish emergent gravity.'
}))

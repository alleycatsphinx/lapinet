"""Exploratory force-sector metric on the existing icosahedral Z6 -> R3 phi projection.

Run: python phi-transport-force-norm.py

The geometry is exact up to floating-point arithmetic; the physics comparison
uses illustrative one-loop Standard Model running, not a validated new theory.
The assignment of four forces to four lattice axes is deliberately arbitrary.
"""
import itertools
import json
import math

import numpy as np

PHI = (1 + math.sqrt(5)) / 2
NORM = math.sqrt(2 * (1 + PHI**2))
AXES = np.array([
    [0, 1, PHI], [0, 1, -PHI], [1, PHI, 0],
    [1, -PHI, 0], [PHI, 0, 1], [PHI, 0, -1],
], dtype=float)
P_PHYSICAL = AXES.T / NORM  # 3x6: column vectors are six primitive edges
assert np.allclose(P_PHYSICAL @ P_PHYSICAL.T, np.eye(3), atol=1e-14)
Q_PHYSICAL = P_PHYSICAL.T @ P_PHYSICAL
Q_HIDDEN = np.eye(6) - Q_PHYSICAL
assert np.allclose(Q_HIDDEN @ Q_HIDDEN, Q_HIDDEN, atol=1e-14)
assert np.allclose(Q_PHYSICAL @ Q_HIDDEN, 0, atol=1e-14)

# Four postulated interaction channels attached to primitive e0...e3.
# These are *not* a physical identification of gauge fields with axes.
U = np.eye(6)[:, :4]
K_HIDDEN = U.T @ Q_HIDDEN @ U
EIG_HIDDEN = np.linalg.eigvalsh(K_HIDDEN)
assert np.linalg.matrix_rank(K_HIDDEN, tol=1e-11) == 3

# An exact golden-ratio null direction for this particular choice of axes:
# (1,1,phi,-phi) is in the PHYSICAL row-space and has zero hidden projection.
NULL = np.array([1, 1, PHI, -PHI], dtype=float)
NULL /= np.linalg.norm(NULL)
assert np.linalg.norm(K_HIDDEN @ NULL) < 1e-13

# Minimal one-channel completion. The added channel direction is forced by the
# null space, but its stiffness lambda is NOT fixed by lattice geometry.
LAMBDA = 1.0
K_COMPLETE = K_HIDDEN + LAMBDA * np.outer(NULL, NULL)
EIG_COMPLETE = np.linalg.eigvalsh(K_COMPLETE)
assert EIG_COMPLETE.min() > 1e-12

# A common microscopically local transport cone already follows from the
# orthogonal six-dimensional split, independently of which force labels are
# chosen. Physical and hidden projected edge lengths are both 1/sqrt(2).
physical_edge = np.linalg.norm(P_PHYSICAL, axis=0)
hidden_edge = np.sqrt(np.diag(Q_HIDDEN))
assert np.allclose(physical_edge, 1 / math.sqrt(2), atol=1e-13)
assert np.allclose(hidden_edge, 1 / math.sqrt(2), atol=1e-13)
assert np.allclose(physical_edge**2 + hidden_edge**2, 1, atol=1e-13)

# External numerical inputs: conventional illustrative M_Z values, in a
# consistent electroweak MSbar-style normalization. Uncertainties, thresholds,
# matching corrections and higher loop terms are deliberately omitted.
# alpha1=(5/3)*alpha_Y, not the post-EWSB electromagnetic alpha.
M_Z_GEV = 91.1876
PLANCK_GEV = 1.22089e19
ALPHA_EM_MZ = 1 / 127.95
SIN2_MZ = 0.23122
ALPHA_S_MZ = 0.118
ALPHA0 = np.array([
    (5 / 3) * ALPHA_EM_MZ / (1 - SIN2_MZ),
    ALPHA_EM_MZ / SIN2_MZ,
    ALPHA_S_MZ,
])
BETA = np.array([41/10, -19/6, -7], dtype=float)
ENERGIES = np.array([M_Z_GEV, 1e3, 1e6, 1e9, 1e12, 1e15, 1e18])

def four_strengths(e_gev):
    inverse_alpha = 1 / ALPHA0 - (BETA / (2 * math.pi)) * math.log(e_gev / M_Z_GEV)
    assert np.all(inverse_alpha > 0), 'One-loop approximation out of domain'
    # Alpha_G = G E^2/(hbar*c^5) = (E/M_Planck)^2.
    alphas = np.r_[1 / inverse_alpha, (e_gev / PLANCK_GEV)**2]
    return np.sqrt(alphas), alphas

def norm_series(K, vectors):
    return np.einsum('ni,ij,nj->n', vectors, K, vectors)

def relative_range(series):
    return float(np.ptp(series) / np.mean(series))

vectors = np.array([four_strengths(float(E))[0] for E in ENERGIES])
alphas = np.array([four_strengths(float(E))[1] for E in ENERGIES])
euclidean = norm_series(np.eye(4), vectors)
hidden = norm_series(K_HIDDEN, vectors)
complete = norm_series(K_COMPLETE, vectors)

# A fitted lambda is a diagnostic of flexibility, NOT a prediction.
base = hidden
addition = (vectors @ NULL)**2
lambda_fit = -float(np.cov(base, addition, bias=True)[0, 1]) / float(np.var(addition))
lambda_fit_nonnegative = max(0.0, lambda_fit)
fit_series = base + lambda_fit_nonnegative * addition

# Every possible arbitrary mapping of the four labels to the four primitive
# directions; report the entire spread to avoid cherry-picking a permutation.
permuted = []
for perm in itertools.permutations(range(4)):
    permuted.append({
        'axes_in_force_order': perm,
        'relative_norm2_range': relative_range(norm_series(K_COMPLETE, vectors[:, perm])),
    })
best = min(permuted, key=lambda p: p['relative_norm2_range'])

# Three standard gauge factors only; estimate distinct one-loop pair crossings.
crossings = []
for i, j in itertools.combinations(range(3), 2):
    t = (2 * math.pi) * (1 / ALPHA0[i] - 1 / ALPHA0[j]) / (BETA[i] - BETA[j])
    crossings.append({'pair': f'alpha{i+1}=alpha{j+1}', 'GeV': M_Z_GEV*math.exp(t)})

def fmt(a):
    return [float(x) for x in a]

result = {
    'projection': {
        'phi': PHI,
        'physical_projector_rank': int(np.linalg.matrix_rank(Q_PHYSICAL)),
        'hidden_projector_rank': int(np.linalg.matrix_rank(Q_HIDDEN)),
        'primitive_edge_physical_lengths': fmt(physical_edge),
        'primitive_edge_hidden_lengths': fmt(hidden_edge),
        'four_channel_hidden_gram': K_HIDDEN.tolist(),
        'four_channel_hidden_gram_eigenvalues': fmt(EIG_HIDDEN),
        'hidden_null_direction_unit': fmt(NULL),
        'golden_null_relation_coefficients': [1, 1, PHI, -PHI],
        'null_residual': float(np.linalg.norm(K_HIDDEN @ NULL)),
        'completed_eigenvalues_lambda_1': fmt(EIG_COMPLETE),
        'rank_one_completion': 'K_lambda=U.T Q_hidden U + lambda*n*n.T; lambda > 0',
        'integer_lattice_warning': 'Null relation uses irrational phi, so it is NOT an integer closed lattice loop',
    },
    'running': {
        'method': 'one-loop SM beta coefficients and illustrative MZ input; extrapolation, not precision physics',
        'coupling_order': ['U(1)_GUT', 'SU(2)_weak', 'SU(3)_strong', 'gravity_E_over_Mpl'],
        'energies_GeV': fmt(ENERGIES),
        'alpha_values': alphas.tolist(),
        'euclidean_norm_squared': fmt(euclidean),
        'hidden_norm_squared': fmt(hidden),
        'completed_norm_squared_lambda_1': fmt(complete),
        'euclidean_relative_range': relative_range(euclidean),
        'hidden_relative_range': relative_range(hidden),
        'completed_relative_range': relative_range(complete),
        'best_arbitrary_assignment': {'axes': best['axes_in_force_order'],
                                     'relative_range': best['relative_norm2_range']},
        'median_assignment_relative_range': float(np.median([p['relative_norm2_range'] for p in permuted])),
        'all_24_assignments_tested': len(permuted),
        'fitted_lambda_nonnegative': lambda_fit_nonnegative,
        'fitted_lambda_unconstrained': lambda_fit,
        'fitted_relative_range': relative_range(fit_series),
        'standard_gauge_pair_crossings_GeV': crossings,
    },
}

print('FORCE_NORM ' + json.dumps(result))

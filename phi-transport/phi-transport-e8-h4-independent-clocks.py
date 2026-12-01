"""Independent reversible site clocks, E8/H4 hidden-phase tests.

Run: python phi-transport-e8-h4-independent-clocks.py

There is a two-state quantum clock AND a separate 16-bit reversible Hamming
clock at each E8 lattice site. Neither requires a moving probe. A site clock
is an *additional internal register*, not itself an identified dimension of
the geometric H4-perpendicular four-space.

On-site phase rotations produce actual distinguishable quantum-state changes;
their angle is a MODEL PARAMETER, not seconds or a derived universal c.
The edge-phase orientation proxy is not a physical transport current until a
specific interacting Hamiltonian and continuity equation are supplied.

The finite H4 acceptance window can leave tiny mixed visible/hidden responses;
report those rather than assert exact symmetry on a finite truncation.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    'h4_information', HERE / 'phi-transport-e8-h4-total-information.py')
h4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(h4)

EVEN = np.uint16(0x5555)
ODD = np.uint16(0xAAAA)


def rotor_forward(word):
    """Eight independent 2-bit order-three GF(2) rotors, grouped 4+4."""
    word = np.asarray(word, dtype=np.uint16)
    a = word & EVEN
    b = (word & ODD) >> np.uint16(1)
    return (b | ((a ^ b) << np.uint16(1))).astype(np.uint16)


def rotor_inverse(word):
    word = np.asarray(word, dtype=np.uint16)
    ap = word & EVEN
    bp = (word & ODD) >> np.uint16(1)
    return ((ap ^ bp) | (ap << np.uint16(1))).astype(np.uint16)


def hamming_16(a, b):
    """Count actual changed bits in each local 8-bit domain and full word."""
    changes = np.bitwise_xor(a, b).astype(np.uint16)
    low = np.bitwise_count((changes & np.uint16(0x00ff)).astype(np.uint16))
    high = np.bitwise_count((changes >> np.uint16(8)).astype(np.uint16))
    return np.stack((low, high, low + high), axis=-1)


def initial_words(n):
    # Same patterned word at every site: no initial spatial clock direction.
    rotor_states = (1, 2, 3, 1, 2, 3, 1, 2)
    word = sum(v << (2 * i) for i, v in enumerate(rotor_states))
    return np.full(n, word, dtype=np.uint16)


def initial_qubits(phi):
    q = np.empty((len(phi), 2), dtype=complex)
    q[:, 0] = 1 / np.sqrt(2)
    q[:, 1] = np.exp(1j * phi) / np.sqrt(2)
    return q


def z_rotate_inplace(qubits, angles, inverse=False):
    sign = -1 if inverse else +1
    qubits[:, 0] *= np.exp(-1j * sign * angles / 2)
    qubits[:, 1] *= np.exp(+1j * sign * angles / 2)


def x_rotate_site_inplace(qubits, site, theta, inverse=False):
    theta = -theta if inverse else theta
    c = np.cos(theta)
    s = -1j * np.sin(theta)
    a, b = qubits[site].copy()
    qubits[site, 0] = c * a + s * b
    qubits[site, 1] = s * a + c * b


def forward(qubits, words, source_bit, angles, origin, source_angle=0.):
    z_rotate_inplace(qubits, angles)
    if source_bit and source_angle:
        x_rotate_site_inplace(qubits, origin, source_angle)
        words[origin] ^= np.uint16(1)
    words[:] = rotor_forward(words)
    return 1 - source_bit


def reverse(qubits, words, source_bit, angles, origin, source_angle=0.):
    source_bit = 1 - source_bit
    words[:] = rotor_inverse(words)
    if source_bit and source_angle:
        words[origin] ^= np.uint16(1)
        x_rotate_site_inplace(qubits, origin, source_angle, inverse=True)
    z_rotate_inplace(qubits, angles, inverse=True)
    return source_bit


def projective_site_distance(before, after):
    """Fubini--Study distance of each local 2-state clock, in radians."""
    overlap = np.sum(np.conj(before) * after, axis=1)
    norms = np.linalg.norm(before, axis=1) * np.linalg.norm(after, axis=1)
    return np.arccos(np.clip(abs(overlap) / norms, 0., 1.))


def geometric_edge_data(graph):
    roots = h4.base.roots[h4.base.half_roots]
    dx = roots @ h4.H4
    du = roots @ h4.H4_HIDDEN
    counts = np.array([sum(len(a) for a, b in family)
                       for family in graph['groups']])
    assert counts.sum() == graph['edges']
    return dx, du, counts


def phase_orientation(qubits, graph, edge_data):
    """E8 edge-coherence response vector; not a conserved physical current."""
    dx, du, _ = edge_data
    z = 2 * np.conj(qubits[:, 0]) * qubits[:, 1]
    weights = np.zeros(len(graph['groups']))
    for i, family in enumerate(graph['groups']):
        for a, b in family:
            if len(a):
                weights[i] += np.imag(np.conj(z[a]) * z[b]).sum()
    return weights @ dx / graph['edges'], weights @ du / graph['edges']


def profile(graph, edge_data, name, steps, base_angle=.31):
    dx, du, _ = edge_data
    visible = graph['positions']
    hidden = (graph['sites'] / 2) @ h4.H4_HIDDEN
    n = dx[0] / np.linalg.norm(dx[0])
    m = du[0] / np.linalg.norm(du[0])
    phi = np.zeros(graph['n'])
    angles = np.full(graph['n'], base_angle)
    if name == 'prepared_hidden_gradient':
        phi = .8 * (hidden @ m)
    elif name == 'hidden_rate_gradient':
        angles = base_angle + .04 * (hidden @ m)
    elif name == 'visible_rate_gradient':
        angles = base_angle + .04 * (visible @ n)
    elif name != 'synchronized':
        raise ValueError(name)
    assert angles.min() > 0
    qubits = initial_qubits(phi)
    words = initial_words(graph['n'])
    q0, w0 = qubits.copy(), words.copy()
    v0, u0 = phase_orientation(qubits, graph, edge_data)
    source_bit = 0
    local_distances = np.zeros(graph['n'])
    three_hamming = []
    for it in range(steps):
        old_q, old_w = qubits.copy(), words.copy()
        source_bit = forward(qubits, words, source_bit, angles,
                             graph['origin'])
        local_distances += projective_site_distance(old_q, qubits)
        if it < 3:
            three_hamming.append(hamming_16(old_w, words)[0].tolist())
    v1, u1 = phase_orientation(qubits, graph, edge_data)
    assert source_bit == 0
    for _ in range(steps):
        source_bit = reverse(qubits, words, source_bit, angles,
                             graph['origin'])
    invert_error = float(np.max(abs(qubits - q0)))
    assert invert_error < 1e-13
    assert np.array_equal(words, w0) and source_bit == 0
    assert np.allclose(np.linalg.norm(qubits, axis=1), 1., atol=1e-13)
    if name == 'synchronized':
        assert np.linalg.norm(v0) < 1e-13 and np.linalg.norm(v1) < 1e-13
        assert np.linalg.norm(u0) < 1e-13 and np.linalg.norm(u1) < 1e-13
        assert np.max(abs(local_distances - steps * base_angle / 2)) < 1e-10
    if name == 'hidden_rate_gradient':
        # Hidden clocks changed locally in time but the projected response is
        # orders of magnitude smaller than the hidden-sector orientation.
        assert np.linalg.norm(v1) < 1e-4 * np.linalg.norm(u1)
    return {'profile':name,
            'initialVisibleOrientationProxyNorm':float(np.linalg.norm(v0)),
            'initialHiddenOrientationProxyNorm':float(np.linalg.norm(u0)),
            'finalVisibleOrientationProxyNorm':float(np.linalg.norm(v1)),
            'finalHiddenOrientationProxyNorm':float(np.linalg.norm(u1)),
            'finalVisibleOrientationAxisProjection':float(v1 @ n),
            'finalHiddenOrientationAxisProjection':float(u1 @ m),
            'meanLocalQubitFSClockLength':float(np.mean(local_distances)),
            'minLocalQubitFSClockLength':float(local_distances.min()),
            'maxLocalQubitFSClockLength':float(local_distances.max()),
            'meanLocalQubitFSClockLengthAtOrigin':float(
                local_distances[graph['origin']]),
            'threeStepOriginHammingLow8High8Whole16':three_hamming,
            'quantumInverseMaxAmplitudeError':invert_error,
            'hammingInverseExact':True}


def source_test(graph, steps=12, angle=.31, coupling=.17):
    """Independent toggling source bit, coupled only to origin site clocks."""
    angles = np.full(graph['n'], angle)
    outcomes = {}
    for name, kappa in [('uncoupled', 0.), ('source_at_origin', coupling)]:
        q = initial_qubits(np.zeros(graph['n']))
        words = initial_words(graph['n'])
        q0, w0 = q.copy(), words.copy()
        source_bit = 0
        distances = np.zeros(graph['n'])
        changed_words = np.zeros(graph['n'], dtype=int)
        for _ in range(steps):
            before, wb = q.copy(), words.copy()
            source_bit = forward(q, words, source_bit, angles,
                                 graph['origin'], kappa)
            distances += projective_site_distance(before, q)
            changed_words += hamming_16(wb, words)[:, 2]
        origin = graph['origin']
        remote = np.arange(graph['n']) != origin
        outcomes[name] = {
            'originQubitFSClockLength':float(distances[origin]),
            'meanRemoteQubitFSClockLength':float(distances[remote].mean()),
            'origin16bitCumulativeHamming':int(changed_words[origin]),
            'meanRemote16bitCumulativeHamming':float(changed_words[remote].mean()),
        }
        for _ in range(steps):
            source_bit = reverse(q, words, source_bit, angles,
                                 graph['origin'], kappa)
        assert source_bit == 0 and np.array_equal(w0, words)
        assert np.max(abs(q - q0)) < 1e-13
    free, coupled = outcomes['uncoupled'], outcomes['source_at_origin']
    assert abs(free['originQubitFSClockLength'] -
               coupled['originQubitFSClockLength']) > 1e-4
    assert abs(free['meanRemoteQubitFSClockLength'] -
               coupled['meanRemoteQubitFSClockLength']) < 1e-10
    return {'cases':outcomes,
            'originMinusUncoupledLocalFSClockLength':(
                coupled['originQubitFSClockLength']-
                free['originQubitFSClockLength']),
            'remoteEffectWithoutNeighborCoupling':'exactly zero',
            'interpretation':'reversible source-bit gate is not positive rest mass'}


def exact_hamming_audit():
    sample = np.arange(65536, dtype=np.uint16)
    one = rotor_forward(sample)
    assert np.array_equal(rotor_inverse(one), sample)
    assert np.array_equal(rotor_forward(rotor_forward(one)), sample)
    active = np.uint16(0x5555)
    a, b, c = active, rotor_forward(active), rotor_forward(rotor_forward(active))
    assert rotor_forward(c) == a
    lengths = [hamming_16(np.array([v]), np.array([w]))[0].tolist()
               for v, w in [(a,b),(b,c),(c,a)]]
    assert sum(item[2] for item in lengths) == 32
    return {'wordsExhaustivelyTested':65536,
            'inverseExactOnAll16BitWords':True,
            'threeForwardStepsReturnEvery16BitWord':True,
            'homogeneousWordThreeCycle8BitAnd16BitLengths':lengths}


def arbitrary_axis_stress_test(graph, edge_data):
    """Independent non-root directions, both channels and same E8 edge set."""
    dx, du, counts = edge_data
    rng = np.random.default_rng(1207)
    axes = rng.standard_normal((16, 4))
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    outputs = {}
    for active, passive, label in [(du, dx, 'hidden_to_visible'),
                                   (dx, du, 'visible_to_hidden')]:
        cross = []
        aligned = []
        for axis in axes:
            weights = counts * np.sin(.48 * (active @ axis))
            primary = weights @ active
            secondary = weights @ passive
            norm = np.linalg.norm(primary)
            cross.append(float(np.linalg.norm(secondary) / norm))
            aligned.append(float((primary @ axis) / norm))
        assert max(cross) < 1e-6
        assert min(aligned) > .999
        outputs[label] = {
            'maxCrossToPrimaryOrientationRatio':max(cross),
            'minPrimaryAlignmentWithPreparedAxis':min(aligned)}
    return {'seed':1207,'independentUnitAxes':16,
            'phaseGradientMagnitude':.48,'channels':outputs}


def run():
    hamming = exact_hamming_audit()
    windows = []
    for radius, hidden_window in [(1.5,1.5), (2.,1.5)]:
        graph = h4.h4_graph(radius, hidden_window)
        edges = geometric_edge_data(graph)
        tests = [profile(graph, edges, name, steps=12)
                 for name in ('synchronized', 'prepared_hidden_gradient',
                              'hidden_rate_gradient','visible_rate_gradient')]
        windows.append({'visibleRadius':radius,'hiddenWindow':hidden_window,
                        'sites':graph['n'],'undirectedEdges':graph['edges'],
                        'profiles':tests,
                        'nonRootAxisStressTest':arbitrary_axis_stress_test(graph, edges),
                        'sourceBitLocalIntervention':source_test(graph)})
    return {'model':'independent reversible E8-site quantum and hierarchical Hamming clocks',
            'clockQubitAnglePerStep':.31,
            'profilesUsePreparedGradientDirection':True,
            'sourceAngle':.17,
            'forwardAndBackwardSteps':12,
            '16bitHammingRotor':hamming,
            'acceptanceWindows':windows,
            'claimsExcluded':[
                'No elapsed physical seconds have been derived from local FS clock length.',
                'A local internal qubit is not geometrically identified with hidden H4-perpendicular space.',
                'Edge-coherence orientation is a static diagnostic, not physical force or conserved current.',
                'No preferred causal time orientation, Lorentz metric, universal c, source mass, or gravitational G has been derived.'
            ]}


if __name__ == '__main__':
    print('E8_H4_INDEPENDENT_CLOCKS ' + json.dumps(run()))

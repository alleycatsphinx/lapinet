"""Autonomous-driver time-crystal SOURCE test and reversible E8 clock relay.

Run: python phi-transport-e8-h4-time-crystal-source.py

Two logically separate benchmarks:
  1. A small interacting quantum Ising Floquet source (10 spins), with a
     reversible internal period-three driver register. Test the late-time
     period-doubled magnetization under pulse imperfections against an
     uncoupled-spin control. This is a finite-size *time-crystal diagnostic*,
     NOT a proven thermodynamic DTC phase or equilibrium time crystal.
  2. A CLASSICAL reversible binary source order bit, controlled by the same
     period-three rotor, coupled by GF(2) local shears to the full accepted
     E8 graph. The relay changes local independent qubit-clock paths and
     rewinds exactly. Its source bit is engineered, not obtained by measuring
     the quantum source; feedback is NOT a unified quantum Hamiltonian.

All steps count group actions, not physical seconds. A local Bures/FS clock
length cannot yet be identified with proper time or gravitational redshift.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    'rest_clocks', HERE/'phi-transport-e8-h4-independent-clocks.py')
rest_clocks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rest_clocks)
h4 = rest_clocks.h4


def driver_forward(rotor):
    # Internal 3-state reversible clock, implemented by GF(2) two-bit rotor.
    assert rotor in (1, 2, 3)
    return (2 if rotor == 1 else 3 if rotor == 2 else 1)


def driver_inverse(rotor):
    assert rotor in (1, 2, 3)
    return (3 if rotor == 1 else 1 if rotor == 2 else 2)


class QuantumSource:
    """Product x rotations and a diagonal disordered Ising interaction."""

    def __init__(self, n=10, interaction=1., error=.08, seed=471):
        self.n = n
        self.error = error
        rng = np.random.default_rng(seed)
        bit_index = np.arange(1 << n, dtype=np.uint16)
        bits = ((bit_index[:,None] >> np.arange(n)) & 1).astype(int)
        z = 1 - 2*bits
        self.z_mean = np.mean(z, axis=1)
        self.angle = .5*math.pi*(1-error)
        self.phase = np.exp(-1j*(
            interaction*np.sum((.85+.3*rng.random(n-1))*z[:,:-1]*z[:,1:],axis=1)
            + np.sum((rng.random(n)-.5)*.8*z,axis=1)))
        self.pairs = []
        for i in range(n):
            inds = np.flatnonzero(((bit_index >> i) & 1) == 0)
            self.pairs.append((inds,(inds|(1<<i)).astype(int)))

    def xrotate(self, psi, inverse=False):
        theta = -self.angle if inverse else self.angle
        c, s = math.cos(theta), -1j*math.sin(theta)
        for i0,i1 in self.pairs:
            a,b=psi[i0].copy(),psi[i1].copy()
            psi[i0]=c*a+s*b
            psi[i1]=s*a+c*b

    def floquet(self, psi, inverse=False):
        if inverse:
            psi *= np.conj(self.phase)
            self.xrotate(psi,inverse=True)
        else:
            self.xrotate(psi)
            psi *= self.phase

    def magnetization(self, psi):
        return float(np.abs(psi)**2@self.z_mean)


def quantum_source_test(interaction, error, cycles=96, initial_flip=None, seed=471):
    model=QuantumSource(interaction=interaction,error=error,seed=seed)
    psi=np.zeros(1<<model.n,dtype=complex)
    psi[0 if initial_flip is None else 1<<initial_flip]=1.
    initial=psi.copy()
    rotor=1
    mags=[model.magnetization(psi)]
    for _ in range(cycles*3):
        if rotor==3:
            model.floquet(psi)
            mags.append(model.magnetization(psi))
        rotor=driver_forward(rotor)
    assert rotor==1 and len(mags)==cycles+1
    assert abs(np.linalg.norm(psi)-1)<1e-12
    for _ in range(cycles*3):
        rotor=driver_inverse(rotor)
        if rotor==3:
            model.floquet(psi,inverse=True)
    err=float(np.max(abs(psi-initial)))
    assert err < 3e-12 and rotor==1
    signal=np.asarray(mags)
    sign_corrected=signal*((-1.)**np.arange(cycles+1))
    late=sign_corrected[cycles//2:]
    return {'interaction':interaction,'pulseFractionalError':error,
            'disorderSeed':seed,
            'initialSingleSpinFlip':initial_flip,
            'sourceModes':model.n,'internalDriverPeriod':3,
            'expectedOrderParameterPeriodInElementaryMaps':6,
            'staggeredLateMeanMagnetization':float(late.mean()),
            'staggeredLateRMSMagnetization':float(np.sqrt(np.mean(late**2))),
            'staggeredLateMinMagnetization':float(late.min()),
            'rawFirstEightFloquetMagnetizations':signal[:9].tolist(),
            'rawLastEightFloquetMagnetizations':signal[-8:].tolist(),
            'unitaryReverseMaxError':err}


def quantum_floquet_benchmark():
    cases=[]
    for interaction in (0., 1.):
        for error in (0., .06, .12):
            cases.append(quantum_source_test(interaction,error))
    defect=quantum_source_test(1.,.08,initial_flip=4)
    disorder_controls=[]
    for seed in (471,472,473,474,475):
        disorder_controls.append({
            'seed':seed,
            'freeSpinLateStaggeredMean':quantum_source_test(
                0.,.08,seed=seed)['staggeredLateMeanMagnetization'],
            'interactingLateStaggeredMean':quantum_source_test(
                1.,.08,seed=seed)['staggeredLateMeanMagnetization']})
    longer_time=[{'interaction':j,'pulseError':e,
                  'lateStaggeredMeanAfter384Cycles':quantum_source_test(
                      j,e,cycles=384)['staggeredLateMeanMagnetization']}
                 for j,e in ((0.,.08),(1.,.08),(1.,.12))]
    return {'finiteSpinSystem':10,'FloquetCycles':96,
            'autonomousDriverActionsPerFloquetCycle':3,
            'interactionsVsFreeSpinControls':cases,
            'independentDisorderRealizations':disorder_controls,
            'extended384CycleControl':longer_time,
            'oneSpinDefectInteractingCase':defect,
            'classification':'finite-size internally scheduled Floquet DTC diagnostic, not phase proof'}


def graph_edges(graph):
    a=np.concatenate([u for family in graph['groups'] for u,v in family])
    b=np.concatenate([v for family in graph['groups'] for u,v in family])
    assert len(a)==len(b)==graph['edges']
    return a,b


def neighbor_xor(bits,edges,n):
    """XOR all one-edge neighbors, with no nonlocal interactions."""
    a,b=edges
    out=np.zeros(n,dtype=np.uint8)
    np.bitwise_xor.at(out,a,bits[b])
    np.bitwise_xor.at(out,b,bits[a])
    return out


def neighbor_mod_sum(values,edges,n,modulus):
    """Preserve path multiplicities until reduction modulo the local alphabet."""
    if modulus==2:return neighbor_xor(values,edges,n)
    ea,eb=edges
    out=np.zeros(n,dtype=np.int32)
    np.add.at(out,ea,values[eb])
    np.add.at(out,eb,values[ea])
    return (out%modulus).astype(np.uint8)


def ca_forward(a,b,source_order,edges,origin,modulus):
    a[origin]=(int(a[origin])+int(source_order))%modulus
    a[:]=(a+neighbor_mod_sum(b,edges,len(a),modulus))%modulus
    b[:]=(b+neighbor_mod_sum(a,edges,len(a),modulus))%modulus


def ca_reverse(a,b,source_order,edges,origin,modulus):
    b[:]=(b.astype(np.int16)-neighbor_mod_sum(a,edges,len(a),modulus))%modulus
    a[:]=(a.astype(np.int16)-neighbor_mod_sum(b,edges,len(a),modulus))%modulus
    a[origin]=(int(a[origin])-int(source_order))%modulus


def relay_step(qubits,a,b,rotor,order,edges,origin,kappa,
               modulus=2,source_relay_enabled=True,reverse=False):
    base=.31
    if reverse:
        active=((a!=0)|(b!=0)).astype(float)
        rest_clocks.z_rotate_inplace(qubits,base+kappa*active,inverse=True)
        ca_reverse(a,b,order if source_relay_enabled else 0,
                   edges,origin,modulus)
        rotor=driver_inverse(rotor)
        if rotor==3:order ^= np.uint8(1)
    else:
        if rotor==3:order ^= np.uint8(1)
        rotor=driver_forward(rotor)
        ca_forward(a,b,order if source_relay_enabled else 0,
                   edges,origin,modulus)
        active=((a!=0)|(b!=0)).astype(float)
        rest_clocks.z_rotate_inplace(qubits,base+kappa*active)
    return rotor,order


def relay_case(graph,edges,kappa=.08,source_enabled=True,steps=36,
               hop_distance=None,modulus=2):
    n=graph['n'];origin=graph['origin']
    a=np.zeros(n,dtype=np.uint8);b=a.copy()
    q=rest_clocks.initial_qubits(np.zeros(n))
    q0=q.copy();a0=a.copy();b0=b.copy()
    order=np.uint8(0);rotor=1
    clock_length=np.zeros(n)
    first_changed=None
    all_hamming_events=[]
    furthest_active_hops=[]
    for i in range(steps):
        old=q.copy()
        rotor,order=relay_step(q,a,b,rotor,order,edges,origin,
                               kappa,modulus=modulus,
                               source_relay_enabled=source_enabled)
        clock_length+=rest_clocks.projective_site_distance(old,q)
        changed=int(np.count_nonzero((a!=0)|(b!=0)))
        all_hamming_events.append(changed)
        active=(a!=0)|(b!=0)
        furthest=int(np.max(hop_distance[active])) if active.any() else None
        if furthest is not None:
            # One step has two neighbor XOR shears; each shear has support
            # at most one E8 graph hop beyond its input support.
            assert furthest<=2*max(i-1,0)
        furthest_active_hops.append(furthest)
        if first_changed is None and changed:
            first_changed=i+1
    assert rotor==1
    for _ in range(steps):
        rotor,order=relay_step(q,a,b,rotor,order,edges,origin,
                               kappa,modulus=modulus,
                               source_relay_enabled=source_enabled,
                               reverse=True)
    invert=float(np.max(abs(q-q0)))
    assert invert < 3e-13 and np.array_equal(a,a0) and np.array_equal(b,b0)
    assert rotor==1 and order==0
    d=graph['projectedRadius']
    shells={
      'origin':d<1e-9,
      'near':(d>1e-9)&(d<1.),
      'middle':(d>=1.)&(d<1.5),
      'outer':d>=1.5,
    }
    rates={name:{'sites':int(mask.sum()),
                  'meanLocalFSClockLength':float(clock_length[mask].mean()) if mask.any() else None}
           for name,mask in shells.items()}
    return {'sourceRelayEnabled':source_enabled,
            'modularLocalRegisterAlphabet':modulus,
            'sourceClockRateCoupling':kappa,
            'firstNonzeroRelayFieldAction':first_changed,
            'registerSupportAfterEachAction':all_hamming_events,
            'furthestActiveGraphHopsAfterEachAction':furthest_active_hops,
            'clockLengthByH4Shell':rates,
            'maxQuantumInverseError':invert,'modularCAInverseExact':True}


def nonuniform_inverse_stress_test(graph,edges):
    """Exclude the possibility that only the vacuum/radial case rewinds."""
    rng=np.random.default_rng(20162)
    reports=[]
    for p in (2,3,5,7,11):
        a=rng.integers(0,p,size=graph['n'],dtype=np.uint8)
        b=rng.integers(0,p,size=graph['n'],dtype=np.uint8)
        q=rest_clocks.initial_qubits(rng.uniform(-math.pi,math.pi,graph['n']))
        q0,a0,b0=q.copy(),a.copy(),b.copy()
        rotor,order=2,np.uint8(1)
        for _ in range(12):
            rotor,order=relay_step(q,a,b,rotor,order,edges,graph['origin'],
                                   .06,modulus=p)
        for _ in range(12):
            rotor,order=relay_step(q,a,b,rotor,order,edges,graph['origin'],
                                   .06,modulus=p,reverse=True)
        error=float(np.max(abs(q-q0)))
        assert np.array_equal(a,a0) and np.array_equal(b,b0)
        assert rotor==2 and order==1 and error<1e-13
        reports.append({'modulus':p,'maxQubitInverseError':error,
                        'registersAndDriverRewindExact':True})
    return reports


def reversible_e8_relay_benchmark():
    graph=h4.h4_graph(2.,1.5)
    edges=graph_edges(graph)
    ea,eb=edges
    adj=csr_matrix((np.ones(2*len(ea),dtype=np.uint8),
                    (np.r_[ea,eb],np.r_[eb,ea])),shape=(graph['n'],graph['n']))
    hops=shortest_path(adj,directed=False,unweighted=True,
                       indices=graph['origin'])
    assert np.all(np.isfinite(hops))
    hops=hops.astype(int)
    delta=np.zeros(graph['n'],dtype=np.int32)
    delta[graph['origin']]=1
    once=np.zeros_like(delta)
    np.add.at(once,ea,delta[eb]);np.add.at(once,eb,delta[ea])
    twice=np.zeros_like(delta)
    np.add.at(twice,ea,once[eb]);np.add.at(twice,eb,once[ea])
    path_counts={
        'origin':{'sites':int(np.sum(hops==0)),
                  'uniqueTwoEdgePathsPerSite':int(twice[graph['origin']])},
        'firstShell':{'sites':int(np.sum(hops==1)),
                      'uniqueTwoEdgePathsPerSite':int(np.unique(twice[hops==1])[0])},
        'secondShell':{'sites':int(np.sum(hops==2)),
                       'uniqueTwoEdgePathsPerSite':int(np.unique(twice[hops==2])[0])}}
    assert path_counts=={
        'origin':{'sites':1,'uniqueTwoEdgePathsPerSite':240},
        'firstShell':{'sites':240,'uniqueTwoEdgePathsPerSite':56},
        'secondShell':{'sites':1440,'uniqueTwoEdgePathsPerSite':14}}
    probes=[relay_case(graph,edges,kappa=k,source_enabled=enabled,
                       modulus=p,hop_distance=hops)
            for p,enabled,k in [(2,False,0.),(2,True,.08),(2,True,-.08),
                                (3,True,.08),(5,True,.08),(7,True,.08),
                                (11,True,.08)]]
    return {'sites':graph['n'],'E8RootNeighborEdges':graph['edges'],
            'sourceOrderPeriodInElementaryMaps':6,
            'graphMaximumShortestPathHops':int(hops.max()),
            'exactOriginTwoEdgePathMultiplicity':path_counts,
            'reversibleLocalFieldUpdate':'a_origin += source_order; a += adjacency(b); b += adjacency(a), all mod p, reversed in opposite order',
            'sourceIsClassicallyEngineeredNotQuantumMeasured':True,
            'clockBuresFSPathLengthInDimensionlessRadians':True,
            'nonuniformFieldInverseStressTest':nonuniform_inverse_stress_test(graph,edges),
            'cases':probes}


def run():
    quantum=quantum_floquet_benchmark()
    relay=reversible_e8_relay_benchmark()
    return {'model':'non-equilibrium internally driven time-crystal-style matter and clock source',
            'quantumFiniteSizeSource':quantum,
            'reversibleE8SignalAndLocalClockRelay':relay,
            'limitations':[
                'The external-drive Floquet DTC literature motivates the source control; promoting the drive to a local rotor is an extra model choice.',
                'A period-6 reversible rotor-controlled bit is an engineered oscillator, not spontaneous broken time-translation symmetry.',
                'Quantum source and classical relay are separate benchmarks, not a single closed-system unitary joint model.',
                'Source bit, relay coupling and clock response sign are imposed; neither positive mass nor a gravitational potential is derived.',
                'Clock path length is not identified with proper time; no universal c, G or metric is obtained.'
            ]}


if __name__=='__main__':
    print('E8_H4_TIME_CRYSTAL_SOURCE '+json.dumps(run()))

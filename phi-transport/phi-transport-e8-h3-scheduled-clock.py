"""Scheduled reversible transport and causal-clock null on E8->H3 acceptance.

Run: python phi-transport-e8-h3-scheduled-clock.py

Uses the actual undirected 240-root accepted graph and resolves every E8 root
family into two disjoint edge matchings. One matching layer is one locality-
bounded causal micro-operation; no stochastic jump or physical seconds/tick
are introduced. A two-bit internal register encounter swaps a source-label bit
and a routing bit at a fixed origin. Every operation is a permutation. This is
one mobile excitation with an internal register, NOT an autonomous two-body
source/probe system or a backreacting gravitational field.

No external 1/r profile, attractive potential, local lapse, statistical reward,
or terminal-state selection is applied. The source bit is NOT rest energy, and
the routing-bit choice is an explicit control, not derived from E8 geometry.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    'e8_h3_equidistribution', HERE/'phi-transport-e8-h3-equidistribution.py')
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def accepted_graph(radius, window):
    points = base.e8_doubled_sphere(radius**2+window**2)
    x = points/2
    keep = ((np.sum((x @ base.spatial)**2, axis=1) < radius**2-1e-9) &
            (np.sum((x @ base.internal)**2, axis=1) < window**2-1e-9))
    sites = points[keep]
    n = len(sites)
    margin = math.ceil(2*math.hypot(radius,window))+2
    radix = 2*margin+1
    powers = radix**np.arange(8,dtype=np.int64)
    codes = (sites.astype(np.int64)+margin) @ powers
    order = np.argsort(codes)
    codes,sites = codes[order],sites[order]
    assert len(np.unique(codes)) == n
    assert np.max(np.abs(sites)) <= margin-2
    origin = int(np.flatnonzero(np.all(sites == 0, axis=1))[0])
    positions=(sites/2) @ base.spatial
    radius3 = np.linalg.norm(positions,axis=1)
    groups = []
    matched = 0
    for root in base.half_roots:
        delta = base.root_doubled[root]
        dest = codes + delta @ powers
        j = np.searchsorted(codes, dest)
        valid = j<n
        hit = np.zeros(n,dtype=bool)
        hit[valid] = codes[j[valid]]==dest[valid]
        u=np.flatnonzero(hit);v=j[hit]
        scalar = (sites[u].astype(np.int32) @ delta.astype(np.int32))
        assert np.all(scalar%4 == 0)
        color = ((scalar//4)//2)&1
        families=[]
        for c in (0,1):
            a=u[color==c];b=v[color==c]
            assert len(np.unique(np.r_[a,b])) == 2*len(a)
            families.append((a,b))
            matched+=len(a)
        groups.append(families)
    assert len(groups)==120
    return {'n':n,'radius':radius,'window':window,'sites':sites,
            'positions':positions,'radius3':radius3,'origin':origin,'groups':groups,
            'edges':matched}


def site_index(site, coin, source):
    return 4*site+2*coin+source


def schedule(g, reversed_root_order=False):
    """Each family: local register exchange, then coin-controlled matching.

    Direct bijective register exchange (coin,sourceBit)->(sourceBit,coin)
    at the origin. It changes routing only on later matching gates.
    """
    order = list(range(120))
    if reversed_root_order:
        order.reverse()
    matchings=[]
    for family in order:
        a,b=[],[]
        for coin,(u,v) in enumerate(g['groups'][family]):
            for source in (0,1):
                a.append(4*u+2*coin+source)
                b.append(4*v+2*coin+source)
        matchings.append((np.concatenate(a).astype(np.int32),
                          np.concatenate(b).astype(np.int32)))
    o=g['origin']
    exchange=(site_index(o,0,1),site_index(o,1,0))
    return matchings,exchange


def swap(x,a,b):
    """Disjoint transpositions; supports any number of ensemble rows."""
    temp=x[...,a].copy()
    x[...,a]=x[...,b]
    x[...,b]=temp


def evolve_one(x, matchings, exchange, coupled, sign=+1):
    if sign>0:
        for a,b in matchings:
            if coupled:swap(x,*exchange)
            swap(x,a,b)
    else:
        for a,b in reversed(matchings):
            swap(x,a,b)
            if coupled:swap(x,*exchange)


def prepare(g, shell, source_bit):
    sites = np.flatnonzero((g['radius3']>=shell[0]) &
                           (g['radius3']<shell[1]))
    assert len(sites)>2
    state = np.zeros(4*g['n'])
    for coin in (0,1):
        state[4*sites+2*coin+source_bit] = 1/(2*len(sites))
    assert abs(state.sum()-1)<1e-14
    return state,len(sites)


def physical_stats(g,state):
    by_site=state.reshape(g['n'],4).sum(axis=1)
    r=g['radius3']
    p=g['positions']
    centroid=by_site @ p
    centered=p-centroid
    covariance=(centered.T*by_site) @ centered
    eigen=np.linalg.eigvalsh(covariance)
    return {'meanRadius':float(r@by_site),
            'nearSourceMass':float(by_site[r<.6].sum()),
            'exactOriginMass':float(by_site[g['origin']]),
            'centroidNorm':float(np.linalg.norm(centroid)),
            'spatialCovarianceRatio':float(eigen[-1]/max(eigen[0],1e-20)),
            'norm':float(state.sum())}


def experiment(g, shell=(.8,1.25), reversed_root_order=False, sweeps=(1,2,4,8)):
    matchings,exchange=schedule(g,reversed_root_order)
    # A permutation of all four internal states at each lattice site must
    # rewind exactly, not just preserve probabilities approximately.
    identity=np.arange(4*g['n'],dtype=np.int32)
    permutation=identity.copy()
    for _ in range(max(sweeps)):
        evolve_one(permutation,matchings,exchange,True)
    for _ in range(max(sweeps)):
        evolve_one(permutation,matchings,exchange,True,-1)
    inverse_errors=int(np.count_nonzero(permutation!=identity))
    assert inverse_errors==0

    # Uniform phase-space occupancy is invariant under any bijection.
    uniform=np.ones(4*g['n'])/(4*g['n'])
    evolve_one(uniform,matchings,exchange,True)
    invariant=float(np.max(np.abs(uniform-1/(4*g['n']))))
    assert invariant==0

    prep=[prepare(g,shell,s)[0] for s in (0,1)]
    size=prepare(g,shell,0)[1]
    coupled=[p.copy() for p in prep]
    free=[p.copy() for p in prep]
    results=[]
    for step in range(1,max(sweeps)+1):
        for i in (0,1):
            evolve_one(coupled[i],matchings,exchange,True)
            evolve_one(free[i],matchings,exchange,False)
        if step not in sweeps:continue
        obs=[]
        for s in (0,1):
            c=physical_stats(g,coupled[s]);f=physical_stats(g,free[s])
            assert abs(c['norm']-1)<2e-13 and abs(f['norm']-1)<2e-13
            obs.append({'sourceBit':s,
                        'meanRadialShift':c['meanRadius']-f['meanRadius'],
                        'sourceMassShift':c['nearSourceMass']-f['nearSourceMass'],
                        'coupledMeanRadius':c['meanRadius'],
                        'freeMeanRadius':f['meanRadius'],
                        'freeSpatialCovarianceRatio':f['spatialCovarianceRatio'],
                        'coupledSpatialCovarianceRatio':c['spatialCovarianceRatio'],
                        'freeCentroidNorm':f['centroidNorm']})
        results.append({'sweeps':step,'matchingFamiliesApplied':120*step,
                        'sourcePreparedCases':obs})
    return {'radius':g['radius'],'window':g['window'],'sites':g['n'],
            'acceptedUndirectedRootEdges':g['edges'],
            'matchingFamiliesPerSweep':len(matchings),
            'maxSingleLayerSpatialStep':float(max(np.linalg.norm(
                base.roots[base.half_roots] @ base.spatial,axis=1))),
            'sourceProbeRegisterStates':4,
            'sourcePreparationRadiusRange':list(shell),
            'sourcePreparationSites':size,
            'reverseRootOrder':reversed_root_order,
            'exactInverseFailures':inverse_errors,
            'uniformMicrostateMaximumChange':invariant,
            'results':results}


if __name__=='__main__':
    all_results=[]
    for rad,win in ((2.,1.5),(2.5,1.75),(3.,2.)):
        graph=accepted_graph(rad,win)
        all_results.append(experiment(graph))
        if rad==2.:
            all_results.append(experiment(graph,reversed_root_order=True))
            all_results.append(experiment(graph,shell=(1.25,1.65)))
    print('E8_H3_SCHEDULED_CLOCK '+json.dumps({
        'model':'Full E8 root-neighbor schedule, source/probe-bit reversible '
                'exchange, coin-controlled matching parity. No physical time '
                'assigned per matching layer, no force law inserted.',
        'reports':all_results,
        'limitations':[
            'Choosing a time axis and routing bit is an additional hypothesis.',
            'A prepared source register is not positive rest energy.',
            'A selected deterministic matching order is not a Lorentz-invariant causal clock.',
            'Uniform phase-space preservation forbids stationary attraction from a full uniform ensemble.',
            'Finite-domain source scattering is not an Einstein lapse or gravity.',
        ]}))

"""Palindromic *unitary* scheduled E8/H3 transport with local source exchange.

Run: python phi-transport-e8-h3-coherent-clock.py

This supplements the exact full-swap scheduled control. Each disjoint E8 root
matching applies the same local unitary edge gate. The second half of a sweep
repeats the spatial layers in reverse order with the SAME signed gate angle,
so the sweep is nontrivial and its inverse uses the negated angle.

At the midpoint a probe/source two-register exchange Hamiltonian acts ONLY at
the source. All four joint internal states persist; no postselection,
nonlocal field, force or clock lapse is inserted. Its angle is a hypothesis,
not a derived gravitational constant or physical energy.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np


HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('scheduled',
    HERE/'phi-transport-e8-h3-scheduled-clock.py')
scheduled=importlib.util.module_from_spec(spec)
spec.loader.exec_module(scheduled)


def build_layers(graph,reverse_root_order=False):
    order=list(range(120))
    if reverse_root_order:order.reverse()
    layers=[]
    for family in order:
        for u,v in graph['groups'][family]:
            offsets=np.arange(4,dtype=np.int32)
            ia=(4*u[:,None]+offsets).reshape(-1).astype(np.int32)
            ib=(4*v[:,None]+offsets).reshape(-1).astype(np.int32)
            layers.append((ia,ib))
    return layers


def spatial_gate(re,im,a,b,angle):
    c=math.cos(2*angle);s=math.sin(2*angle)
    ar=re[a].copy();br=re[b].copy()
    ai=im[a].copy();bi=im[b].copy()
    mr=(ar+br)/2;mi=(ai+bi)/2
    dr=(ar-br)/2;di=(ai-bi)/2
    nr=c*dr+s*di;ni=c*di-s*dr
    re[a]=mr+nr;re[b]=mr-nr
    im[a]=mi+ni;im[b]=mi-ni


def encounter_gate(re,im,origin,angle):
    """exp(-i angle X) on internal (coin=0,source=1)<->(coin=1,source=0)."""
    if angle==0:return
    a=4*origin+1;b=4*origin+2
    ar,ai,br,bi=re[a],im[a],re[b],im[b]
    c=math.cos(angle);s=math.sin(angle)
    re[a]=c*ar+s*bi;im[a]=c*ai-s*br
    re[b]=c*br+s*ai;im[b]=c*bi-s*ar


def sweep(re,im,layers,origin,theta,kappa):
    for a,b in layers:spatial_gate(re,im,a,b,theta/2)
    encounter_gate(re,im,origin,kappa)
    for a,b in reversed(layers):spatial_gate(re,im,a,b,theta/2)


def initial_state(g,source_bit,shell=(.8,1.25)):
    sites=np.flatnonzero((g['radius3']>=shell[0])&
                         (g['radius3']<shell[1]))
    assert len(sites)>2
    re=np.zeros(4*g['n']);im=np.zeros_like(re)
    for coin in (0,1):
        re[4*sites+2*coin+source_bit] = 1/math.sqrt(2*len(sites))
    return re,im,len(sites)


def measure(g,re,im):
    masses=(re*re+im*im).reshape(g['n'],4).sum(axis=1)
    radius=g['radius3']
    pos=g['positions']
    centroid=masses@pos
    centered=pos-centroid
    covariance=(centered.T*masses)@centered
    eig=np.linalg.eigvalsh(covariance)
    return {'norm':float(masses.sum()),
            'meanRadius':float(masses@radius),
            'originMass':float(masses[g['origin']]),
            'spatialCovarianceEigenvalueRatio':float(eig[-1]/max(eig[0],1e-20))}


def run(g,theta=.045,kappa=.45,sweeps=(1,2,4,8),reverse_order=False):
    layers=build_layers(g,reverse_order)
    cases=[]
    for source in (0,1):
        for k in (0.,kappa,-kappa):
            re,im,sites=initial_state(g,source)
            cases.append({'source':source,'kappa':k,'re':re,'im':im})
    results=[]
    for t in range(1,max(sweeps)+1):
        for case in cases:
            sweep(case['re'],case['im'],layers,g['origin'],theta,case['kappa'])
        if t not in sweeps:continue
        by_source=[]
        for source in (0,1):
            src_cases=[c for c in cases if c['source']==source]
            ref=measure(g,src_cases[0]['re'],src_cases[0]['im'])
            rows=[]
            for case in src_cases:
                obs=measure(g,case['re'],case['im'])
                assert abs(obs['norm']-1)<2e-10
                rows.append({'couplingAngle':case['kappa'],
                             'meanRadiusDifference':obs['meanRadius']-ref['meanRadius'],
                             'sourceMassDifference':obs['originMass']-ref['originMass'],
                             'spatialCovarianceEigenvalueRatio':obs['spatialCovarianceEigenvalueRatio'],
                             'normError':obs['norm']-1})
            by_source.append({'sourceBit':source,'cases':rows})
        results.append({'sweeps':t,'unitaryMatchingLayers':2*len(layers)*t,
                        'byPreparedSource':by_source})

    # Algebraic inverse: palindromic signed-gate order is its own reversal,
    # so negating both angles rewinds the entire scheduled sequence.
    chosen=cases[1]
    initial_re,initial_im,_=initial_state(g,chosen['source'])
    for t in range(max(sweeps)):
        sweep(chosen['re'],chosen['im'],layers,g['origin'],-theta,-chosen['kappa'])
    error=float(max(np.max(np.abs(chosen['re']-initial_re)),
                    np.max(np.abs(chosen['im']-initial_im))))
    assert error<2e-10
    return {'physicalRadius':g['radius'],'perpendicularWindow':g['window'],
            'sites':g['n'],'rootEdges':g['edges'],'sourcePreparationSites':sites,
            'sourceGate':'unitary two-register exchange at origin',
            'matchingLayersPerHalfSweep':len(layers),
            'theta':theta,'kappaMagnitude':kappa,'reverseRootOrder':reverse_order,
            'inverseMaximumError':error,'results':results}


if __name__=='__main__':
    reports=[]
    for r,w in ((2.,1.5),(2.5,1.75)):
        g=scheduled.accepted_graph(r,w)
        reports.append(run(g))
        if r==2.:reports.append(run(g,reverse_order=True))
    print('E8_H3_COHERENT_CLOCK '+json.dumps({
        'model':'Exactly reversible palindromic unitary matching gates and '
                'a local, explicitly assumed source/probe exchange angle.',
        'reports':reports,
        'limitations':[
            'No causal lapse, positive-energy coupling, field backreaction, or gravity follows from norm preservation.',
            'The source gate angle and ordered matching schedule are chosen, not dynamically derived.',
            'A finite-time interference shift is not a universal acceleration.',
        ]}))

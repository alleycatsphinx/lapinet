"""Full E8 -> H4 geometry and information metric without choosing a time axis.

Run: python phi-transport-e8-h4-total-information.py

H4 is the complete 4D Coxeter projection of E8, with a perpendicular hidden
4-space. Compare H4 and H3 observation algebras on the SAME joint state,
and examine root angular equidistribution, hidden multiplicities and the
whole-state FS information norm under reversible scheduled transport.

An H4 visible 4D Euclidean space is NOT automatically Lorentzian spacetime.
The evolution action parameter is not a seconds-per-gate clock.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('information',
    HERE/'phi-transport-e8-h3-total-information.py')
information=importlib.util.module_from_spec(spec)
spec.loader.exec_module(information)
coherent=information.coherent
scheduled=coherent.scheduled
base=scheduled.base
clock_spec=importlib.util.spec_from_file_location('state_clock',
    HERE/'phi-transport-e8-h3-state-clock.py')
state_clock=importlib.util.module_from_spec(clock_spec)
clock_spec.loader.exec_module(state_clock)
H4=base.h4_basis
H4_HIDDEN=null_space(H4.T)
assert H4.shape==(8,4) and H4_HIDDEN.shape==(8,4)
assert np.max(np.abs(H4@H4.T+H4_HIDDEN@H4_HIDDEN.T-np.eye(8)))<1e-12


def h4_graph(radius=2.,window=1.5):
    """Fully E8-root-connected spherical H4/perpendicular4 cut-and-project."""
    doubled=base.e8_doubled_sphere(radius**2+window**2)
    x=doubled/2
    keep=((np.sum((x@H4)**2,axis=1)<radius**2-1e-9)&
          (np.sum((x@H4_HIDDEN)**2,axis=1)<window**2-1e-9))
    sites=doubled[keep]
    n=len(sites)
    margin=math.ceil(2*math.hypot(radius,window))+2
    radix=2*margin+1
    powers=radix**np.arange(8,dtype=np.int64)
    codes=(sites.astype(np.int64)+margin)@powers
    order=np.argsort(codes)
    codes,sites=codes[order],sites[order]
    assert len(np.unique(codes))==n
    origin=int(np.flatnonzero(np.all(sites==0,axis=1))[0])
    positions=(sites/2)@H4
    projected_radius=np.linalg.norm(positions,axis=1)
    groups=[]
    total_edges=0
    for root_index in base.half_roots:
        delta=base.root_doubled[root_index]
        dest=codes+delta@powers
        j=np.searchsorted(codes,dest)
        valid=j<n
        hit=np.zeros(n,dtype=bool)
        hit[valid]=codes[j[valid]]==dest[valid]
        u=np.flatnonzero(hit);v=j[hit]
        scalar=sites[u].astype(np.int32)@delta.astype(np.int32)
        assert np.all(scalar%4==0)
        colors=((scalar//4)//2)&1
        family=[]
        for c in (0,1):
            a=u[colors==c];b=v[colors==c]
            assert len(np.unique(np.r_[a,b]))==2*len(a)
            family.append((a,b))
            total_edges+=len(a)
        groups.append(family)
    assert len(groups)==120
    # The old name radius3 is kept only for compatibility with an existing
    # generic radial shell preparation; this norm is genuinely FOUR-dimensional.
    return {'radius':radius,'window':window,'n':n,'sites':sites,
            'positions':positions,'projectedRadius':projected_radius,
            'radius3':projected_radius,'origin':origin,
            'groups':groups,'edges':total_edges}


def projection_groups(positions,decimals=9):
    rounded=np.round(positions,decimals)
    unique,inverse,counts=np.unique(rounded,axis=0,return_inverse=True,
                                    return_counts=True)
    return inverse,len(unique),int(np.max(counts))


def double_factorial_odd(k):
    return math.prod(range(1,2*k,2))


def sphere_even_moment(dim,k):
    return double_factorial_odd(k)/math.prod(dim+2*i for i in range(k))


def angular_moments(graph,dim=4,probes=128,basis=None):
    if basis is None:basis=H4
    roots=base.roots[base.half_roots]
    projected=roots@basis
    lengths=np.linalg.norm(projected,axis=1)
    counts=np.array([sum(len(u) for u,v in family)
                     for family in graph['groups']],dtype=np.int64)
    assert counts.sum()==graph['edges']
    active=lengths>1e-10
    directions=projected[active]/lengths[active,None]
    counts=counts[active]
    rng=np.random.default_rng(120411)
    probes4=rng.normal(size=(probes,dim))
    probes4/=np.linalg.norm(probes4,axis=1)[:,None]
    dot=directions@probes4.T
    results=[]
    for k in (1,2,3,4,5,6):
        target=sphere_even_moment(dim,k)
        weighted=(counts@(dot**(2*k)))/counts.sum()
        results.append({'evenMoment':2*k,'sphereReference':target,
                        'maxDirectionalError':float(np.max(abs(weighted-target)))})
    covariance=(directions.T*counts)@directions/counts.sum()
    vals=np.linalg.eigvalsh(covariance)
    return {'acceptedEdgeCountsByRootFamily':counts.tolist(),
            'covarianceEigenvalueRatio':float(vals[-1]/vals[0]),
            'moments':results}


def root_geometry():
    roots=base.roots[base.half_roots]
    p2=np.sum((roots@H4)**2,axis=1)
    h2=np.sum((roots@H4_HIDDEN)**2,axis=1)
    assert np.max(abs(p2+h2-2))<1e-12
    values=np.round(p2,10)
    shells=[{'visibleSquaredStep':float(q),
             'hiddenSquaredStep':2-float(q),
             'rootFamilies':int(np.count_nonzero(values==q))}
            for q in np.unique(values)]
    assert len(shells)==2 and all(c['rootFamilies']==60 for c in shells)
    return {'rootSquaredNorm':2.,
            'maxRoot3Plus5Or4Plus4NormError':float(np.max(abs(p2+h2-2))),
            'shells':shells,
            'outerInnerVisibleLengthRatio':float(math.sqrt(
                shells[1]['visibleSquaredStep']/shells[0]['visibleSquaredStep']))}


def same_state_projection_audit(graph,kappa=.45):
    """Compare H3 and H4 observation maps without altering microscopic state."""
    coords4=graph['positions']
    coords3=(graph['sites']/2)@base.spatial
    mappings={}
    for label,coords in (('H3',coords3),('H4',coords4)):
        ids,n,m=projection_groups(coords)
        mappings[label]=(ids,n,m)
    rng=np.random.default_rng(20261201)
    psi=(rng.standard_normal(4*graph['n'])+
         1j*rng.standard_normal(4*graph['n']))
    psi/=np.linalg.norm(psi)
    layers=coherent.build_layers(graph)
    cases={}
    for coupling_label,angle in (('free',0.),('source_coupled',kappa)):
        tangent=-1j*information.generator_action(
            psi,layers,graph['origin'],kappa=angle)
        splits={}
        for key,(ids,n,m) in mappings.items():
            splits[key]={'visibleProjectedSites':n,'maxHiddenLiftMultiplicity':m,
                         **information.decompose_fs_metric(psi,tangent,ids,n)}
        assert abs(splits['H3']['globalFSMetric']-
                   splits['H4']['globalFSMetric'])<1e-12
        cases[coupling_label]=splits
    return cases


def coherent_transport_audit(graph,refinements=(1,4,16),kappa=.45):
    layers=coherent.build_layers(graph)
    psi=coherent.initial_state(graph,0)[0].astype(complex)
    shell_sites=int(np.count_nonzero((graph['projectedRadius']>=.8)&
                                     (graph['projectedRadius']<1.25)))
    free=information.generator_stats(psi,layers,graph['origin'],0.)
    coupled=information.generator_stats(psi,layers,graph['origin'],kappa)
    assert free['globalFSActionSpeed']==coupled['globalFSActionSpeed']
    results=[]
    for m in refinements:
        cases=[]
        for angle in (0.,kappa):
            measured=information.fs_path_in_symmetric_schedule(
                psi,layers,graph['origin'],angle,m)
            measured['sourceAngle']=angle
            cases.append(measured)
        results.append({'refinement':m,'cases':cases})
    return {'shellSites':shell_sites,
            'sourceFreePredictedWholeStateFSLength':free['predictedFSPathLength'],
            'sourceOnPredictedWholeStateFSLength':coupled['predictedFSPathLength'],
            'palindromicRefinement':results}


def local_state_clock_audit(graph,refinements=(4,16)):
    masks,counts=state_clock.regions(graph)
    layers=coherent.build_layers(graph)
    reports=[]
    for m in refinements:
        free=state_clock.one_history(graph,layers,m,False,masks)
        coupled=state_clock.one_history(graph,layers,m,True,masks)
        reports.append({'refinement':m,
                        'sourceMinusFreeRegionClockLengths':{
                            key:coupled['clockLengths'][key]-free['clockLengths'][key]
                            for key in masks},
                        'freeWholeStateClock':free['clockLengths']['whole'],
                        'coupledWholeStateClock':coupled['clockLengths']['whole'],
                        'sourceMinusFreeMeanRadius':coupled['meanRadius']-free['meanRadius']})
    return {'regionSiteCounts':counts,'reports':reports}


def h4_spatial_dynamics(graph,refinements=(1,4,16),source_angle=.45):
    layers=coherent.build_layers(graph)
    reports=[]
    for m in refinements:
        rows=[]
        for kappa in (0.,source_angle):
            re,im,_=coherent.initial_state(graph,0)
            for _ in range(8*m):
                coherent.sweep(re,im,layers,graph['origin'],.045/m,kappa/m)
            mass=(re*re+im*im).reshape(graph['n'],4).sum(axis=1)
            center=mass@graph['positions']
            centered=graph['positions']-center
            covariance=(centered.T*mass)@centered
            eig=np.linalg.eigvalsh(covariance)
            rows.append({'sourceAngle':kappa,
                         'fourDimensionalCovarianceEigenvalueRatio':float(eig[-1]/eig[0]),
                         'meanH4Radius':float(mass@graph['projectedRadius'])})
        reports.append({'refinement':m,'cases':rows,
                        'sourceMinusFreeMeanH4Radius':(
                            rows[1]['meanH4Radius']-rows[0]['meanH4Radius'])})
    return reports


def exact_reversal_check(graph,sweeps=8):
    matchings,exchange=scheduled.schedule(graph)
    initial=np.arange(4*graph['n'],dtype=np.int32)
    states=initial.copy()
    for _ in range(sweeps):
        scheduled.evolve_one(states,matchings,exchange,True)
    for _ in range(sweeps):
        scheduled.evolve_one(states,matchings,exchange,True,-1)
    failures=int(np.count_nonzero(states!=initial))
    assert failures==0
    return {'sourceAndRoutingBasisStates':4*graph['n'],
            'forwardAndReverseSweeps':sweeps,
            'inverseFailures':failures}


def run():
    geometry=root_geometry()
    graph=h4_graph(2.,1.5)
    fibers4,n4,max4=projection_groups(graph['positions'])
    assert n4==graph['n'] and max4==1
    moments=angular_moments(graph)
    h3_control=angular_moments(graph,dim=3,basis=base.spatial)
    projection=same_state_projection_audit(graph)
    coherent_audit=coherent_transport_audit(graph)
    local_clocks=local_state_clock_audit(graph)
    spatial_dynamics=h4_spatial_dynamics(graph)
    inverse=exact_reversal_check(graph)
    windows=[]
    for r,w in ((1.5,1.5),(2.,1.5),(2.,2.)):
        g=graph if (r,w)==(2.,1.5) else h4_graph(r,w)
        ids,num,maxmult=projection_groups(g['positions'])
        windows.append({'R':r,'W':w,'sites':g['n'],
                        'undirectedE8RootEdges':g['edges'],
                        'distinctH4ProjectedPositions':num,
                        'maximumExactProjectedMultiplicity':maxmult})
    return {'model':'H4 4D visible +4D hidden, scheduled E8 transport and joint information geometry',
            'rootGeometry':geometry,
            'acceptedWindows':windows,
            'h4RootAngularEquidistribution':{
                'covarianceEigenvalueRatio':moments['covarianceEigenvalueRatio'],
                'moments':moments['moments']},
            'h3ProjectionOfSameEdgesAngularControl':{
                'covarianceEigenvalueRatio':h3_control['covarianceEigenvalueRatio'],
                'moments':h3_control['moments']},
            'sameMicrostateH3VersusH4InformationSplit':projection,
            'h4CoherentTransport':coherent_audit,
            'h4StateDefinedLocalClocks':local_clocks,
            'h4SpatialCovarianceUnderScheduleRefinement':spatial_dynamics,
            'h4FullSwapReversalCheck':inverse,
            'limitations':[
                'H4 is a Euclidean four-plane, not a derived Minkowski metric.',
                'Injectivity is tested for finite windows and numeric projection tolerance, not proved for the entire infinite lattice.',
                'No H4 coordinate is assigned seconds or a physical time arrow.',
                'The local source is an imposed exchange for one excitation, not independently conserved positive mass.',
                'Changing R,W enlarges the cut domain; it is not physical lattice-spacing refinement.',
            ]}


if __name__=='__main__':
    print('E8_H4_TOTAL_INFORMATION '+json.dumps(run()))

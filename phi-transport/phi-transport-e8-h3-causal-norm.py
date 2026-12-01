"""Joint spatial/hidden norm and causal-axis audit on scheduled E8/H3 paths.

Run: python phi-transport-e8-h3-causal-norm.py

Tests an exact orthogonal E8 decomposition against the much stronger claim
that projected hidden motion is a universal local clock. Every root has fixed
8D Euclidean norm, but it does not imply a Lorentzian causal speed. A fully
reversible matching permutation transports explicit basis-state cohorts; its
two internal source/routing bits give a minimal, explicitly incomplete
hierarchical Hamming control. No rates, lapse, metric or potential are added.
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
base=scheduled.base


def root_norms():
    roots=base.roots[base.half_roots]
    t=base.h4_basis @ base.time_axis
    p=roots @ base.spatial
    z=roots @ base.internal
    s2=np.einsum('ij,ij->i',p,p)
    h2=np.einsum('ij,ij->i',z,z)
    t2=(roots @ t)**2
    q4=h2-t2
    total=np.einsum('ij,ij->i',roots,roots)
    invariant_error=float(np.max(np.abs(s2+h2-total)))
    assert invariant_error<1e-12
    assert np.max(np.abs(total-2))<1e-12
    assert np.min(q4)>-1e-12
    time_zero=t2<1e-16
    space_zero=s2<1e-16
    finite=(~time_zero)
    ratios=np.sqrt(s2[finite]/t2[finite])
    speed_bound=float(np.max(ratios))
    trial_minkowski=speed_bound**2*t2-s2
    cone_types={
        'spacelike':int(np.count_nonzero(trial_minkowski< -1e-9)),
        'null':int(np.count_nonzero(np.abs(trial_minkowski)<=1e-9)),
        'timelike':int(np.count_nonzero(trial_minkowski>1e-9)),
    }
    # This split is an exact norm of R8, not a Lorentzian interval.
    assert np.count_nonzero(time_zero & ~space_zero)==30
    lengths=np.round(s2,8)
    clusters=[{'projectedSpatialStepSquared':float(v),
               'rootFamilies':int(np.count_nonzero(lengths==v))}
              for v in np.unique(lengths)]
    orthogonal_bures=math.pi/2
    return {'rootPairs':len(roots),'rootSquaredLength':2.,
            'orthogonal3Plus5NormError':invariant_error,
            'threeSpacePlusCandidateTimePlusOtherFourError':float(
                np.max(np.abs(s2+t2+q4-2.))),
            'candidateTimeZeroDirections':int(np.count_nonzero(time_zero)),
            'candidateTimeZeroWithSpatialMotion':int(np.count_nonzero(
                time_zero & ~space_zero)),
            'visibleSpatialZeroDirections':int(np.count_nonzero(space_zero)),
            'finiteSpeedBoundOnAllRootDirections':False,
            'largestVisibleOverCandidateTimeRatioExcludingZeroTime':float(
                np.max(ratios)),
            'trialCFromTimeProgressingRoots':speed_bound,
            'trialMinkowskiClassesAtThatC':cone_types,
            'finiteVisibleOverCandidateTimeRatios':sorted(set(
                np.round(ratios,8).tolist())),
            'spatialStepSquaredClusters':clusters,
            'fullBasisHopBuresAngle':orthogonal_bures,
            'internalTwoBitRegisterBuresAngleOnPureRootHop':0.,
            'unitSpatialScaleNaiveJointSquaredNormRange':[
                orthogonal_bures**2,
                orthogonal_bures**2+float(np.max(s2))],
            's2':s2,'h2':h2,'t2':t2}


def perm_maps(graph,reverse=False):
    layers,exchange=scheduled.schedule(graph,reverse)
    p=[]
    for a,b in layers:
        layer=np.arange(4*graph['n'],dtype=np.int32)
        layer[a]=b;layer[b]=a
        assert np.all(layer[layer]==np.arange(len(layer)))
        p.append(layer)
    return p,exchange


def local_exchange(states,exchange):
    a,b=exchange
    return np.where(states==a,b,np.where(states==b,a,states))


def cohort(graph,source_bit):
    r=graph['radius3']
    sites=np.flatnonzero((r>=.8)&(r<1.25))
    assert len(sites)>0
    return np.concatenate([4*sites+2*coin+source_bit for coin in (0,1)]).astype(np.int32)


def history(graph,geometry,source_bit=0,coupled=True,sweeps=8,reverse=False):
    maps,exchange=perm_maps(graph,reverse)
    order=list(range(120))
    if reverse:order.reverse()
    states=cohort(graph,source_bit)
    initial=states.copy()
    total_moves=0
    time_zero_moves=0
    candidate_time_forward_moves=0
    candidate_time_backward_moves=0
    source_register_exchanges=0
    spatial2sum=0.
    hidden2sum=0.
    root_classes={float(q):0 for q in np.unique(np.round(geometry['s2'],8))}
    candidate_time_positions=(graph['sites']/2)@(base.h4_basis@base.time_axis)
    for _ in range(sweeps):
        for i,p in enumerate(maps):
            if coupled:
                next_state=local_exchange(states,exchange)
                # (coin,source) = (01) <-> (10): two Hamming bit changes.
                source_register_exchanges+=int(np.count_nonzero(next_state!=states))
                states=next_state
            new=p[states]
            moved=int(np.count_nonzero(new!=states))
            dt=candidate_time_positions[new//4]-candidate_time_positions[states//4]
            candidate_time_forward_moves+=int(np.count_nonzero(dt>1e-9))
            candidate_time_backward_moves+=int(np.count_nonzero(dt< -1e-9))
            family=order[i]
            q3=float(geometry['s2'][family]);q5=float(geometry['h2'][family])
            total_moves+=moved
            spatial2sum+=moved*q3
            hidden2sum+=moved*q5
            root_classes[round(q3,8)]+=moved
            if geometry['t2'][family]<1e-16:time_zero_moves+=moved
            # Matching edges move only site; source and coin labels are fixed.
            assert np.all((new%4)==(states%4))
            states=new
    # Inverse of each forward sweep reverses root-family order and places the
    # origin register exchange AFTER the corresponding edge transposition.
    for _ in range(sweeps):
        for p in reversed(maps):
            states=p[states]
            if coupled:states=local_exchange(states,exchange)
    errors=int(np.count_nonzero(states!=initial))
    assert errors==0
    assert abs(spatial2sum+hidden2sum-2*total_moves)<1e-7
    assert (candidate_time_forward_moves+candidate_time_backward_moves+
            time_zero_moves)==total_moves
    return {'sourceRegisterLabel':source_bit,'sourceGateEnabled':coupled,
            'rootOrderReversed':reverse,'initialBasisStates':len(initial),
            'sweeps':sweeps,'activeRootTraversals':total_moves,
            'candidateTimeZeroButSpaceMovingTraversals':time_zero_moves,
            'candidateTimeForwardTraversals':candidate_time_forward_moves,
            'candidateTimeBackwardTraversals':candidate_time_backward_moves,
            'originRegisterExchanges':source_register_exchanges,
            'HammingChangesPerRegisterExchange':{'routeBit':1,'sourceBit':1,
                                                  'joint':2},
            'HammingChangesPerRootTraversal':{'routeBit':0,'sourceBit':0},
            'meanSpatialStepSquared':spatial2sum/max(total_moves,1),
            'meanHiddenStepSquared':hidden2sum/max(total_moves,1),
            'meanTotalStepSquared':(spatial2sum+hidden2sum)/max(total_moves,1),
            'activeTraverseBySpatialStepSquared':[
                {'spatialStepSquared':key,'count':value}
                for key,value in sorted(root_classes.items())],
            'exactInverseFailures':errors}


def run():
    root=root_norms()
    graphs=[scheduled.accepted_graph(r,w) for r,w in (
        (2.,1.5),(2.5,1.75),(3.,2.))]
    graph=graphs[0]
    graph_geometry=[]
    for graph_window in graphs:
        counts=np.asarray([sum(len(a) for a,b in family)
                           for family in graph_window['groups']])
        assert int(counts.sum())==graph_window['edges']
        q3=float(counts@root['s2']/counts.sum())
        q5=float(counts@root['h2']/counts.sum())
        graph_geometry.append({
            'R':graph_window['radius'],'W':graph_window['window'],
            'microscopicSites':graph_window['n'],
            'undirectedRootEdges':graph_window['edges'],
            'edgesWithCandidateTimeZero':int(counts[root['t2']<1e-16].sum()),
            'meanSpatialSquaredStep':q3,
            'meanHiddenSquaredStep':q5,
            'normSum':q3+q5,
        })
    reports=[]
    for order in (False,True):
        for source in (0,1):
            for coupled in (False,True):
                reports.append(history(graph,root,source,coupled,8,order))
    display={k:v for k,v in root.items() if k not in ('s2','h2','t2')}
    return {'model':'Unchanged Euclidean E8 root norm vs a candidate causal/time norm',
            'graphSites':graph['n'],'graphUndirectedEdges':graph['edges'],
            'rootGeometry':display,'acceptedWindowAudit':graph_geometry,
            'preparedHistoryReports':reports,
            'interpretation':[
                'The exact 3+5 Pythagorean identity follows from orthogonal projection of E8 and does not establish a Lorentzian signature.',
                'The chosen H4 time coordinate assigns zero delta-time to 30 space-moving roots, so it is not a universal causal clock.',
                'Route/source-bit Hamming remains unchanged during active root traversal, so this two-bit register is not a proper clock for free movement.',
                'An eight-dimensional hidden displacement is not identical to distinguishable evolution of an independent clock subsystem.',
                'The source bit is a label of the mobile excitation; a second independent source has not been introduced.',
                'The full one-particle Bures angle between distinct basis sites is pi/2 for every root move and includes spatial relocation; it cannot independently serve as internal proper time.',
                'This model does not yet implement the requested two-level 16-bit local clock address map or derive a Lorentzian norm.',
            ]}


if __name__=='__main__':
    print('E8_H3_CAUSAL_NORM '+json.dumps(run()))

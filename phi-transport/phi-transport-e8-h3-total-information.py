"""Total informational path length versus local clocks in E8/H3 transport.

Run: python phi-transport-e8-h3-total-information.py

For a time-independent Hermitian generator G, global pure-state Fubini--Study
speed is exactly the state-dependent generator standard deviation Delta G.
Tests the previous shell result analytically, falsifies its universality with
other preparations, and verifies a positive quantum information-metric split
by physically projected H3 sites (keeping all hidden E8 lifts).

The accumulated group-action parameter is NOT assigned physical seconds.
No metric, mass, external H profile or causal speed is inserted.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np


HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('coherent',
    HERE/'phi-transport-e8-h3-coherent-clock.py')
coherent=importlib.util.module_from_spec(spec)
spec.loader.exec_module(coherent)


def generator_action(psi,layers,origin,theta=.045,kappa=0.):
    """G|psi> with G=theta sum_edge L_edge + kappa X_origin.

    The link operator L_edge= (|u>-|v>)(<u|-<v|) is Hermitian.
    Each root matching acts on all four persistent internal labels.
    """
    hpsi=np.zeros_like(psi)
    for a,b in layers:
        d=theta*(psi[a]-psi[b])
        hpsi[a]+=d
        hpsi[b]-=d
    u=4*origin+1;v=4*origin+2
    hpsi[u]+=kappa*psi[v]
    hpsi[v]+=kappa*psi[u]
    return hpsi


def generator_stats(psi,layers,origin,kappa,action=8):
    hpsi=generator_action(psi,layers,origin,kappa=kappa)
    norm=float(np.vdot(psi,psi).real)
    assert abs(norm-1)<1e-12
    energy=float(np.vdot(psi,hpsi).real)
    variance=float(np.vdot(hpsi,hpsi).real-energy*energy)
    assert variance>=-1e-10
    speed=math.sqrt(max(0.,variance))
    u=4*origin+1;v=4*origin+2
    return {'originExchangeSubspaceProbability':float(abs(psi[u])**2+abs(psi[v])**2),
            'meanGenerator':energy,'generatorVariance':variance,
            'globalFSActionSpeed':speed,'predictedFSPathLength':action*speed}


def initial_preparations(g):
    shell=coherent.initial_state(g,0)[0].astype(complex)
    u=4*g['origin']+1
    origin=np.zeros_like(shell);origin[u]=1.
    mixed=(shell+origin)/math.sqrt(2)
    assert abs(np.vdot(mixed,mixed).real-1)<1e-12
    return {'shell':shell,'origin_01':origin,'half_shell_half_origin':mixed}


def fs_path_in_symmetric_schedule(psi,layers,origin,kappa,refinement,action=8):
    re=psi.real.copy();im=psi.imag.copy()
    length=0.
    for _ in range(action*refinement):
        old=re+1j*im
        coherent.sweep(re,im,layers,origin,.045/refinement,kappa/refinement)
        new=re+1j*im
        fidelity=abs(np.vdot(old,new))/math.sqrt(
            np.vdot(old,old).real*np.vdot(new,new).real)
        length+=math.acos(min(1.,max(0.,float(fidelity))))
    end_fidelity=float(abs(np.vdot(psi,new))/math.sqrt(
        np.vdot(psi,psi).real*np.vdot(new,new).real))
    net_angle=math.acos(min(1.,max(0.,end_fidelity)))
    return {'refinement':refinement,'estimatedFSPathLength':length,
            'initialFinalFSAngle':net_angle,
            'finalNormError':float(np.vdot(new,new).real-1.)}


def projected_fibers(g,decimals=9):
    positions=np.round(g['positions'],decimals)
    distinct,inverse,counts=np.unique(positions,axis=0,return_inverse=True,
                                       return_counts=True)
    assert len(distinct)>0 and int(np.sum(counts))==g['n']
    return inverse,len(distinct),int(np.max(counts))


def decompose_fs_metric(psi,tangent,fiber_ids,fiber_count):
    """Exact FS tangent split into visible, hidden/internal, and phase sectors.

    For each *projected H3 site* X, let its unnormalized state vector psi_X
    span all of its hidden E8 lifts and all four registers. Then

      ds_FS^2 = (1/4) sum_X dp_X^2/p_X
                + sum_X p_X ds_FS^2(chi_X)
                + Var_p(A_X),

    where chi_X=psi_X/sqrt(p_X) and A_X=Im<chi_X|dchi_X>.
    Positive p_X is ensured by using a reproducible full-support probe;
    support birth requires a careful limiting definition not invoked here.
    """
    psi=psi.reshape(-1,4);tangent=tangent.reshape(-1,4)
    norm_sites=np.sum(abs(psi)**2,axis=1)
    dot_sites=np.sum(np.conj(psi)*tangent,axis=1)
    tangent_norm_sites=np.sum(abs(tangent)**2,axis=1)
    p=np.bincount(fiber_ids,weights=norm_sites,minlength=fiber_count)
    dp=np.bincount(fiber_ids,weights=2*dot_sites.real,minlength=fiber_count)
    imdot=np.bincount(fiber_ids,weights=dot_sites.imag,minlength=fiber_count)
    tan2=np.bincount(fiber_ids,weights=tangent_norm_sites,minlength=fiber_count)
    assert np.min(p)>0 and abs(float(np.sum(p))-1)<1e-12
    assert abs(float(np.sum(dp)))<1e-9
    fisher=float(np.sum(dp*dp/(4*p)))
    within=float(np.sum(tan2-dp*dp/(4*p)-imdot*imdot/p))
    phase=float(np.sum(imdot*imdot/p)-np.sum(imdot)**2)
    global_metric=float(np.vdot(tangent,tangent).real
                        -abs(np.vdot(psi.reshape(-1),tangent.reshape(-1)))**2)
    error=abs(fisher+within+phase-global_metric)
    assert error<1e-9
    assert min(fisher,within,phase)>-1e-10
    return {'projectedSiteOccupancyFisher':fisher,
            'conditionalHiddenLiftAndRegisterFS':within,
            'relativeFiberPhaseVariance':phase,
            'sumComponents':fisher+within+phase,
            'globalFSMetric':global_metric,'absoluteResidual':error}


def run(action=8,kappa=.45,refinements=(1,4,16)):
    g=coherent.scheduled.accepted_graph(2.,1.5)
    layers=coherent.build_layers(g)
    assert sum(len(a) for a,b in layers)==4*g['edges']
    preparations=initial_preparations(g)
    reports=[]
    for name,psi in preparations.items():
        free=generator_stats(psi,layers,g['origin'],0.,action)
        coupled=generator_stats(psi,layers,g['origin'],kappa,action)
        sampled=[]
        for m in refinements:
            for interaction_angle in (0.,kappa):
                sample=fs_path_in_symmetric_schedule(
                    psi,layers,g['origin'],interaction_angle,m,action)
                sample['sourceAngle']=interaction_angle
                sample['predictedLimit']=coupled['predictedFSPathLength'] if interaction_angle else free['predictedFSPathLength']
                sampled.append(sample)
        reports.append({'preparation':name,'free':free,'coupled':coupled,
                        'totalInfoLengthDifferenceLimit':(
                            coupled['predictedFSPathLength']-free['predictedFSPathLength']),
                        'sampledPalindromicSchedules':sampled})
    # Algebraic proof-control: for the initial shell V|psi>=0 exactly.
    shell=preparations['shell']
    hfree=generator_action(shell,layers,g['origin'],kappa=0.)
    hc=generator_action(shell,layers,g['origin'],kappa=kappa)
    shell_source_annihilation=float(np.max(abs(hc-hfree)))
    assert shell_source_annihilation==0.
    # Information metric split by physically projected XYZ, with each
    # projected site retaining its many microscopic E8/hidden lifts.
    fibers,num_fibers,max_multiplicity=projected_fibers(g)
    rng=np.random.default_rng(20261201)
    probe=(rng.standard_normal(4*g['n'])+1j*rng.standard_normal(4*g['n']))
    probe/=np.linalg.norm(probe)
    metric={}
    for label,angle in (('free',0.),('source_coupled',kappa)):
        tangent=-1j*generator_action(probe,layers,g['origin'],kappa=angle)
        metric[label]=decompose_fs_metric(probe,tangent,fibers,num_fibers)
    return {'model':'Global informational FS displacement vs projected-local components',
            'graphSites':g['n'],'graphEdges':g['edges'],
            'projectedSpatialSites':num_fibers,
            'maximumHiddenFiberMultiplicity':max_multiplicity,
            'actionParameter':action,'edgeGeneratorAngle':.045,
            'sourceGeneratorAngle':kappa,
            'initialShellSourceAnnihilationError':shell_source_annihilation,
            'generatorAndSampleReports':reports,
            'exactInformationMetricDecomposition':metric,
            'limitations':[
                'A fixed generator has a constant FS path speed for each initial state, but its speed is not universal across preparations.',
                'The shell equality occurs because the source operator annihilates the initial shell state.',
                'Projective Hilbert-state distance is not by itself gravitational proper time, nor is the E8 Euclidean root norm its metric.',
                'The generator action parameter is not physical seconds.',
                'A 3+hidden information decomposition is not identical to the Euclidean E8 3+5 norm; relative phases and fiber correlations contribute.',
                'The source is a prescribed single-excitation interaction, not independent stress energy.',
            ]}


if __name__=='__main__':
    print('E8_H3_TOTAL_INFORMATION '+json.dumps(run()))

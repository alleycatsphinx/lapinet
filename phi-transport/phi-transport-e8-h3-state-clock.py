"""State-evolution clocks for exactly reversible scheduled E8/H3 transport.

Run: python phi-transport-e8-h3-state-clock.py

Gate count is NOT a local clock. For each spatial region A, trace the rest of
the one-excitation system out and measure the Bures angle between successive
reduced states. The clock is the accumulated distinguishable-state path length.
No increment occurs for a mathematically unchanged state. Trotter refinement
tests that the same state history yields the same accumulated clock despite
different numbers of scheduled sweeps.

This is one possible operational clock functional, not a unique derivation of
proper time. The excitation is still a probe with a source-state *label*, not
an autonomous positive-energy source or a stationary reference clock.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('coherent',
    HERE/'phi-transport-e8-h3-coherent-clock.py')
coherent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(coherent)


def local_bures_angle(old_re,old_im,new_re,new_im,region):
    """Bures angle of local vacuum+4|A| one-excitation reduced states.

    Given normalized global pure states |psi>,|phi>, the region reduced state
    is (1-p)|vac><vac| + |psi_A><psi_A|. Its root fidelity is exactly
      sqrt((1-p)(1-q)) + abs(<psi_A|phi_A>).
    This avoids constructing huge local density matrices. Norm factors only
    correct floating-point drift in observation; the evolving arrays are NOT
    renormalized and no information or outcomes are discarded.
    """
    if np.array_equal(old_re,new_re) and np.array_equal(old_im,new_im):
        return 0.
    norm1=float(np.dot(old_re,old_re)+np.dot(old_im,old_im))
    norm2=float(np.dot(new_re,new_re)+np.dot(new_im,new_im))
    ar=old_re[region];ai=old_im[region]
    br=new_re[region];bi=new_im[region]
    p=float((np.dot(ar,ar)+np.dot(ai,ai))/norm1)
    q=float((np.dot(br,br)+np.dot(bi,bi))/norm2)
    inner_re=float((np.dot(ar,br)+np.dot(ai,bi))/math.sqrt(norm1*norm2))
    inner_im=float((np.dot(ar,bi)-np.dot(ai,br))/math.sqrt(norm1*norm2))
    root_fidelity=(math.sqrt(max(0.,1.-p)*max(0.,1.-q))
                   +math.hypot(inner_re,inner_im))
    return math.acos(min(1.,max(0.,root_fidelity)))


def regions(g):
    r=g['radius3']
    selections={
        'core':r<.45,
        'inner':r<.8,
        'launch_shell':(r>=.8)&(r<1.25),
        'outer':r>=1.25,
        'whole':np.ones(g['n'],dtype=bool),
    }
    assert sum(selections[k].sum() for k in ('inner','launch_shell','outer'))==g['n']
    return {key:np.repeat(mask,4) for key,mask in selections.items()},\
           {key:int(mask.sum()) for key,mask in selections.items()}


def one_history(g,layers,m,coupling,region_masks,source_label=0,
                physical_action=8,theta=.045,kappa=.45):
    re,im,_=coherent.initial_state(g,source_label)
    lengths={key:0. for key in region_masks}
    incremental_max={key:0. for key in region_masks}
    for _ in range(physical_action*m):
        old_re,old_im=re.copy(),im.copy()
        coherent.sweep(re,im,layers,g['origin'],theta/m,
                       kappa/m if coupling else 0.)
        for key,region in region_masks.items():
            angle=local_bures_angle(old_re,old_im,re,im,region)
            lengths[key]+=angle
            incremental_max[key]=max(incremental_max[key],angle)
    observables=coherent.measure(g,re,im)
    return {'clockLengths':lengths,'maxStepAngles':incremental_max,
            'meanRadius':observables['meanRadius'],
            'normError':observables['norm']-1.}


def reversal_check(g,region_masks,refinement=4,physical_action=8,
                   theta=.045,kappa=.45):
    """Same intrinsic path length in reverse; orientation is separately signed."""
    layers=coherent.build_layers(g)
    re,im,_=coherent.initial_state(g,0)
    initial_re,initial_im=re.copy(),im.copy()
    totals=[]
    for sign in (1.,-1.):
        length={key:0. for key in region_masks}
        for _ in range(physical_action*refinement):
            old_re,old_im=re.copy(),im.copy()
            coherent.sweep(re,im,layers,g['origin'],
                           sign*theta/refinement,sign*kappa/refinement)
            for key,mask in region_masks.items():
                length[key]+=local_bures_angle(old_re,old_im,re,im,mask)
        totals.append(length)
    error=max(float(np.max(np.abs(re-initial_re))),
              float(np.max(np.abs(im-initial_im))))
    clock_error=max(abs(totals[0][key]-totals[1][key])
                    for key in region_masks)
    assert error<1e-10 and clock_error<1e-5
    return {'refinement':refinement,'inverseAmplitudeError':error,
            'forwardReverseClockLengthDifferenceMax':clock_error}


def run(radius=2.,window=1.5,refinements=(1,2,4,8,16),
        physical_action=8):
    g=coherent.scheduled.accepted_graph(radius,window)
    masks,counts=regions(g)
    reports=[]
    for reverse in (False,True):
        layers=coherent.build_layers(g,reverse)
        for m in refinements:
            free=one_history(g,layers,m,False,masks,
                             physical_action=physical_action)
            coupled=one_history(g,layers,m,True,masks,
                                physical_action=physical_action)
            reports.append({
                'reverseRootOrder':reverse,'refinement':m,
                'scheduleSweeps':physical_action*m,
                'localClockFree':free['clockLengths'],
                'localClockCoupled':coupled['clockLengths'],
                'localClockCoupledMinusFree':{
                    key:coupled['clockLengths'][key]-free['clockLengths'][key]
                    for key in masks},
                'meanRadiusCoupledMinusFree':coupled['meanRadius']-free['meanRadius'],
                'normErrorMax':max(abs(free['normError']),abs(coupled['normError'])),
            })
    # A no-op cannot create distinguishability or advance any local clock.
    probe_re,probe_im,_=coherent.initial_state(g,0)
    idle={key:local_bures_angle(probe_re,probe_im,probe_re,probe_im,mask)
          for key,mask in masks.items()}
    assert all(v==0. for v in idle.values())
    assert max(q['normErrorMax'] for q in reports)<1e-10
    return {'model':'Intrinsic local quantum-state path clock (Bures angle)',
            'sites':g['n'],'undirectedRootEdges':g['edges'],
            'regionalMicroscopicSiteCounts':counts,'idleClockLengths':idle,
            'reversalCheck':reversal_check(g,masks),
            'totalLinkAction':physical_action*.045,
            'totalLocalEncounterAction':physical_action*.45,
            'reports':reports,
            'limitations':[
                'Region choice and quantum distinguishability metric are modeling inputs.',
                'The local state belongs to a single transported excitation, not an independent reference clock.',
                'An intrinsic path-length ratio is not yet a universal gravitational lapse.',
                'Gate-step refinement is not refinement of E8 graph spacing.',
            ]}


if __name__=='__main__':
    print('E8_H3_INTRINSIC_STATE_CLOCK '+json.dumps(run()))

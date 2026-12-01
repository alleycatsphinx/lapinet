"""Fixed-action Trotter refinement of scheduled E8/H3 coherent transport.

Run: python phi-transport-e8-h3-schedule-refinement.py

Refine a palindromic root-matching schedule by dividing every link-gate angle
theta and source-gate angle kappa by m, and doing m times as many sweeps.
Thus each test has identical total signed link action and source action, not
an independently chosen stochastic clock. Test if root-family ordering bias
and source scattering converge as m increases. The source is an imposed
single-excitation internal register exchange, NOT a dynamical second body.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    'coherent', HERE/'phi-transport-e8-h3-coherent-clock.py')
coherent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(coherent)


def one_case(graph, matching_layers, refinement, initial_source_bit,
             source_angle, sweeps=8, link_angle=.045):
    real,imag,_ = coherent.initial_state(graph,initial_source_bit)
    for _ in range(refinement*sweeps):
        coherent.sweep(real,imag,matching_layers,graph['origin'],
                       link_angle/refinement,source_angle/refinement)
    return coherent.measure(graph,real,imag)


def run(radius=2.,window=1.5,sweeps=8,refinements=(1,2,4,8,16),
        link_angle=.045,source_angle=.45):
    graph=coherent.scheduled.accepted_graph(radius,window)
    data=[]
    for order_reversed in (False,True):
        layers=coherent.build_layers(graph,order_reversed)
        for m in refinements:
            outcomes=[]
            for bit in (0,1):
                free=one_case(graph,layers,m,bit,0.,sweeps,link_angle)
                coupled=one_case(graph,layers,m,bit,source_angle,
                                 sweeps,link_angle)
                outcomes.append({
                    'initialSourceLabel':bit,
                    'freeMeanRadius':free['meanRadius'],
                    'sourceMinusFreeMeanRadius':coupled['meanRadius']-free['meanRadius'],
                    'sourceMinusFreeOriginMass':coupled['originMass']-free['originMass'],
                    'freeCovarianceEigenvalueRatio':free['spatialCovarianceEigenvalueRatio'],
                    'coupledCovarianceEigenvalueRatio':coupled['spatialCovarianceEigenvalueRatio'],
                    'maxNormError':max(abs(free['norm']-1),
                                       abs(coupled['norm']-1)),
                })
            data.append({'reversedRootOrder':order_reversed,
                         'refinement':m,'physicalSweeps':sweeps*m,
                         'results':outcomes})
    results={
        'model':'Symmetric Trotter refinement of unitary E8 edge matching order; '
                'source is prescribed local register exchange, not stress energy.',
        'sites':graph['n'],'undirectedRootEdges':graph['edges'],
        'totalLinkAnglePerFamily':link_angle*sweeps,
        'totalSourceAngle':source_angle*sweeps,
        'totalSweepAction':sweeps,
        'reports':data,
        'limitations':[
            'Increasing m is gate-step/Trotter refinement, not E8 graph spacing refinement.',
            'No autonomous positive-energy source, gravitational lapse, metric or SI G.',
            'The size of a prepared-state coherent scattering fringe is not acceleration.',
        ],
    }
    # No postselection, absorption or renormalization is allowed anywhere.
    assert max(r['maxNormError'] for d in data for r in d['results'])<1e-10
    return results


if __name__=='__main__':
    print('E8_H3_TROTTER_SCHEDULE_REFINEMENT '+json.dumps(run()))

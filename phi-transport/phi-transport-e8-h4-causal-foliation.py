"""Conditional H4 -> H3 Lorentzian foliation and state-clock no-go audit.

Run: python phi-transport-e8-h4-causal-foliation.py

Compute all H4 root-reflection constraints on symmetric quadratic forms.
H4 admits only the Euclidean metric; choosing a root-aligned clock direction
reduces to H3, admitting a spatial coefficient and independent clock norm.
Lorentz signature follows ONLY after an additional causal-sign postulate.

Then test if an orientation can be extracted from actual reversible state
change rather than inserted: a spatial information-current direction exists
for phase-gradient preparations, but vanishes for a real symmetric shell even
though that shell has nonzero whole-state Fubini--Study action speed.

This proves exactly what can and cannot be obtained from the present E8/H4
data. It does not equate a current with proper-time flow, derive a physical
speed of light, or generate a source-dependent Einstein metric.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np


HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('h4_information',
    HERE/'phi-transport-e8-h4-total-information.py')
h4=importlib.util.module_from_spec(spec)
spec.loader.exec_module(h4)


def root_reflection_lines():
    projected=h4.base.roots@h4.H4
    norm=np.linalg.norm(projected,axis=1)
    projected=projected/norm[:,None]
    # Projective root lines identify antipodes and the two golden shells.
    # Round only to deduplicate; use the original full-precision representatives
    # for the reflection tests and singular-value computations.
    for i in range(len(projected)):
        j=int(np.flatnonzero(abs(projected[i])>1e-9)[0])
        if projected[i,j]<0:projected[i]*=-1
    _,ids=np.unique(np.round(projected,9),axis=0,return_index=True)
    lines=projected[ids]
    assert len(lines)==60
    n=h4.base.time_axis.astype(float)
    n/=np.linalg.norm(n)
    spatial=lines[abs(lines@n)<1e-9]
    assert len(spatial)==15
    return lines,spatial,n


def reflection(n):
    return np.eye(4)-2*np.outer(n,n)


def symmetric_basis():
    basis=[]
    for i in range(4):
        for j in range(i,4):
            a=np.zeros((4,4));a[i,j]=1.;a[j,i]=1.
            basis.append(a)
    assert len(basis)==10
    return basis


def invariant_forms(normals):
    basis=symmetric_basis()
    upper=np.triu_indices(4)
    constraints=[]
    for q in normals:
        R=reflection(q)
        constraints.append(np.stack([((R.T@b@R)-b)[upper] for b in basis],axis=1))
    M=np.concatenate(constraints,axis=0)
    s=np.linalg.svd(M,compute_uv=False)
    dimension=int(np.sum(s<1e-9))
    return {'numberRootLineReflections':len(normals),
            'matrixDimension':10,'invariantSymmetricFormDimension':dimension,
            'singularValues':s.tolist(),
            'smallestNonzeroSingularValue':float(s[-dimension-1])}


def symmetry_breaking_metric(all_lines,spatial_lines,n):
    e=np.eye(4)
    temporal=np.outer(n,n)
    transverse=e-temporal
    # Every H3-invariant symmetric form is a*transverse+b*temporal.
    h3_residual=max(float(np.max(abs(reflection(q).T@transverse@
                                      reflection(q)-transverse)))
                    for q in spatial_lines)
    time_residual=max(float(np.max(abs(reflection(q).T@temporal@
                                        reflection(q)-temporal)))
                      for q in spatial_lines)
    # Choosing b=-a is a causal-sign POSTULATE, not a theorem of H4.
    lorentz=transverse-temporal
    eig=np.linalg.eigvalsh(lorentz)
    h3_lorentz=max(float(np.max(abs(reflection(q).T@lorentz@
                                     reflection(q)-lorentz)))
                   for q in spatial_lines)
    full_h4_fixed_violation=max(float(np.max(abs(reflection(q).T@lorentz@
                                               reflection(q)-lorentz)))
                                for q in all_lines)
    # H4 maps between different observer metrics, not Lorentz boosts
    # preserving one fixed g_n.
    family_covariance=max(float(np.max(abs(reflection(q)@lorentz@
                              reflection(q).T-(e-2*np.outer(
                                  reflection(q)@n,reflection(q)@n)))))
                          for q in all_lines)
    assert np.max(abs(eig-np.array([-1.,1.,1.,1.])))<1e-12
    assert max(h3_residual,time_residual,h3_lorentz,family_covariance)<1e-12
    assert full_h4_fixed_violation>.1
    return {'H3InvariantSpatialProjectorResidual':h3_residual,
            'H3InvariantClockProjectorResidual':time_residual,
            'candidateLorentzMetricEigenvalues':eig.tolist(),
            'H3MetricInvarianceResidual':h3_lorentz,
            'H4FixedMetricInvarianceViolation':full_h4_fixed_violation,
            'H4CovarianceOfObserverMetricFamilyResidual':family_covariance,
            'freeMetricCoefficients':'a>0, b<0 are not determined by symmetry; c is uncalibrated',
            'clockDirection':'chosen root-aligned n; not generated by dynamics'}


def state_change_flow(graph,normals,n,theta=.045):
    layers=h4.coherent.build_layers(graph)
    psi0=h4.coherent.initial_state(graph,0)[0].astype(complex)
    positions=graph['positions']
    # The initial phase-gradient family differs in phase only, so its
    # projected-position probability and covariance are the same for every k.
    p0=np.sum(abs(psi0.reshape(-1,4))**2,axis=1)
    mean_x=p0@positions
    spatial_cov=((positions-mean_x).T*p0)@(positions-mean_x)
    inv_spatial_cov=np.linalg.inv(spatial_cov)
    report=[]
    for phase_k in (0.,.25,.5,.8,1.2):
        psi=(psi0.reshape(-1,4)*np.exp(1j*phase_k*(positions@n))[:,None]).reshape(-1)
        Hpsi=h4.information.generator_action(psi,layers,graph['origin'],theta=theta)
        tangent=-1j*Hpsi
        p_rate=2*np.real(np.sum(np.conj(psi.reshape(-1,4))*
                                 tangent.reshape(-1,4),axis=1))
        velocity=p_rate@positions
        speed=float(np.linalg.norm(velocity))
        information_speed=h4.information.generator_stats(
            psi,layers,graph['origin'],0.)['globalFSActionSpeed']
        mahalanobis_flow=float(math.sqrt(max(0.,velocity@inv_spatial_cov@velocity)))
        # Robertson/Cauchy--Schwarz for every linear combination a.X:
        # |a.v| <= 2 DeltaG sqrt(a^T Cov(X) a), hence
        # v^T Cov(X)^{-1} v <= 4 DeltaG^2 when Cov(X)>0.
        informational_spatial_rate=mahalanobis_flow/2
        beta=informational_spatial_rate/information_speed
        assert beta<=1+1e-12
        residual=math.sqrt(max(0.,information_speed**2-informational_spatial_rate**2))
        report.append({'statePhaseGradient':phase_k,
                       'visibleCentroidRateNorm':speed,
                       'totalFSInformationSpeed':information_speed,
                       'ratioVisibleFlowToInfoSpeed':speed/information_speed,
                       'whitenedInformationSpatialSpeed':informational_spatial_rate,
                       'dimensionlessInformationCausalFraction':beta,
                       'residualInformationSpeed':residual,
                       'alignmentWithPreparedAxis':float(
                           velocity@n/speed) if speed>1e-12 else None})
    # The same radial shell is an H4-symmetric preparation. A real initial
    # wavefunction has zero immediate probability current, even though its
    # evolution has a nonzero quantum information speed.
    assert report[0]['visibleCentroidRateNorm']<1e-13
    assert report[0]['totalFSInformationSpeed']>1.
    assert all(abs(r['alignmentWithPreparedAxis']-1)<1e-12
               for r in report[1:])
    # Directional flow is covariant *because the phase gradient prepared it*.
    controls=[]
    for axis in (normals[4],normals[21],normals[43]):
        k=.8
        psi=(psi0.reshape(-1,4)*np.exp(1j*k*(positions@axis))[:,None]).reshape(-1)
        Hpsi=h4.information.generator_action(psi,layers,graph['origin'],theta=theta)
        v=(2*np.real(np.sum(np.conj(psi.reshape(-1,4))*
                             (-1j*Hpsi).reshape(-1,4),axis=1)))@positions
        controls.append({'flowNorm':float(np.linalg.norm(v)),
                         'axisAlignment':float(v@axis/np.linalg.norm(v))})
    return {'preparedRootAxis':n.tolist(),
            'phaseGradientProbes':report,'otherRootAxisControls':controls,
            'initialH4PositionCovariance':spatial_cov.tolist(),
            'rigorousInformationFlowInequality':(
                'v^T Cov(X)^(-1) v <= 4 (Delta_G)^2, from Robertson; '
                'the normalized fraction is <=1 but is NOT physical v/c.'),
            'restClockObstruction':(
                'Zero spatial flow does not imply zero intrinsic information change; '
                'a current-based time axis fails for the symmetric rest state.')}


def information_phase_metric(graph):
    """FS metric of phase translations exp(i k . X)|Psi>: Cov_Psi(X)."""
    psi=h4.coherent.initial_state(graph,0)[0].astype(complex)
    p=np.sum(abs(psi.reshape(-1,4))**2,axis=1)
    x=graph['positions']
    centroid=p@x
    covariance=((x-centroid).T*p)@(x-centroid)
    eig=np.linalg.eigvalsh(covariance)
    assert eig[0]>0
    return {'phaseParameterFSMetric':covariance.tolist(),
            'eigenvalues':eig.tolist(),
            'allPositive':bool(np.all(eig>0)),
            'covarianceEigenvalueRatio':float(eig[-1]/eig[0]),
            'noLorentzianPullback':True}


def run():
    lines,spatial_lines,n=root_reflection_lines()
    generic=np.random.default_rng(20261201).standard_normal(4)
    generic/=np.linalg.norm(generic)
    generic_orth=int(np.count_nonzero(abs(lines@generic)<1e-9))
    assert generic_orth==0
    full=invariant_forms(lines)
    stabilizer=invariant_forms(spatial_lines)
    assert full['invariantSymmetricFormDimension']==1
    assert stabilizer['invariantSymmetricFormDimension']==2
    metric=symmetry_breaking_metric(lines,spatial_lines,n)
    graph=h4.h4_graph(2.,1.5)
    phase=information_phase_metric(graph)
    flow=state_change_flow(graph,lines,n)
    return {'model':'H4 symmetry no-go and conditional H3 clock-foliated Lorentz metric',
            'rootAlignedH3ProjectiveLines':len(spatial_lines),
            'genericDirectionPerpendicularRootLines':generic_orth,
            'h4InvariantSymmetricForms':full,
            'rootAlignedClockH3InvariantForms':stabilizer,
            'conditionalLorentzMetric':metric,
            'positivePureStateInformationMetric':phase,
            'stateDefinedSpatialFlowAttempt':flow,
            'necessaryMissingIngredients':[
                'A locally defined, independent clock state with an oriented gradient in H4; current from motion is not a rest clock.',
                'A dynamical causal-sign constraint; full H4 and FS geometry are positive definite and do not select Lorentz signature.',
                'A universal calibration of the clock/space ratio; H3 stabilizer leaves two independent metric coefficients.',
                'Transformation tests across generic observers, not only finite H4 root rotations.',
                'Physical matter source and clock backreaction before attempting gravity or SI c/G.',
            ]}


if __name__=='__main__':
    print('E8_H4_CAUSAL_FOLIATION '+json.dumps(run()))

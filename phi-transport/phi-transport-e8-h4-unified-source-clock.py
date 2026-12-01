"""Single closed quantum source + E8 carrier + two fixed local clocks.

Run: python phi-transport-e8-h4-unified-source-clock.py

The 16-site E8-induced cross polytope preserves ALL 14 microscopic paths
between a site and its opposite. A single time-independent Hermitian
Hamiltonian couples a ten-spin internal matter source, a mobile E8 carrier,
and two stationary quantum clocks attached to opposite E8 lattice sites.
The full system, including entangled clocks, is evolved jointly and exactly
reversed. Conservation of <H> is explicitly checked, not presumed.

An independently running time-crystal benchmark is NOT silently substituted
for this closed source: the *autonomous* conserved-energy Hamiltonian below
does not establish a robust time-crystalline phase. In particular, a driven
Floquet pulse needs a finite, energy-accounted work reservoir to be unified.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location(
    'source_bench', HERE/'phi-transport-e8-h4-time-crystal-source.py')
source_bench=importlib.util.module_from_spec(spec)
spec.loader.exec_module(source_bench)
h4=source_bench.h4


def cross_polytope_from_e8():
    graph=h4.h4_graph(2.,1.5)
    a,b=source_bench.graph_edges(graph)
    adjacency=np.zeros((graph['n'],graph['n']),dtype=bool)
    adjacency[a,b]=True;adjacency[b,a]=True
    origin=graph['origin']
    neighbors=adjacency[origin]
    potential=np.flatnonzero((~neighbors)&
             (np.arange(graph['n'])!=origin)&
             (graph['projectedRadius']>1.5))
    target=next(int(x) for x in potential
                if np.count_nonzero(adjacency[x]&neighbors)==14)
    bridge=np.flatnonzero(adjacency[target]&neighbors)
    ids=np.r_[origin,bridge,target]
    assert len(ids)==16
    A=adjacency[np.ix_(ids,ids)].astype(float)
    assert not A[0,-1] and np.all(A.sum(axis=0)==14)
    # The complement must consist of eight disjoint opposite pairs.
    missing=1-A-np.eye(16)
    assert np.all(missing.sum(axis=1)==1) and np.all(missing==missing.T)
    partners=np.argmax(missing,axis=1)
    assert np.array_equal(partners[partners],np.arange(16))
    pos=graph['sites'][ids]/2
    center=(pos[0]+pos[-1])/2
    rel=pos-center
    assert np.max(abs(pos+pos[partners]-2*center))<1e-12
    assert np.max(abs(np.sum(rel**2,axis=1)-1))<1e-12
    # Eight chosen half-axes are a Euclidean orthonormal frame in E8.
    representatives=np.flatnonzero(np.arange(16)<partners)
    axes=rel[representatives]
    assert len(axes)==8 and np.max(abs(axes@axes.T-np.eye(8)))<1e-12
    vals=np.linalg.eigvalsh(A)
    assert np.max(abs(vals-np.array([-2.]*7+[0.]*8+[14.])))<1e-12
    # Exact state transfer: origin -> opposite at group action pi/2.
    eig,v=np.linalg.eigh(A)
    U=(v*np.exp(-.5j*math.pi*eig))@v.T
    assert abs(U[-1,0]+1)<1e-12
    assert np.linalg.norm(U[:-1,0])<1e-12
    revival=(v*np.exp(-1j*math.pi*eig))@v.T
    assert np.max(abs(revival-np.eye(16)))<1e-12
    return graph,{'ids':ids,'adjacency':A,'E8Positions':pos,
                  'oppositePairs':partners,'center':center,
                  'sourceOriginIndex':0,'remoteClockIndex':15,
                  'rootEdges':int(A.sum()/2),
                  'maxAxisOrthogonalityError':float(np.max(abs(
                     axes@axes.T-np.eye(8)))),
                  'oppositeTransferFidelity':float(abs(U[-1,0])**2),
                  'revivalMaxAmplitudeError':float(np.max(abs(
                     revival-np.eye(16))))}


def source_hamiltonian(n=10,j=.95,transverse=.19):
    nstate=1<<n
    ids=np.arange(nstate)
    z=(1-2*((ids[:,None]>>np.arange(n))&1)).astype(float)
    # Conservative internal Ising interactions; the static transverse field
    # moves energy between source-sector terms but does not add external work.
    zz=(j*np.sum(z[:,:-1]*z[:,1:],axis=1)
        + .075*np.sum(z*np.linspace(-1.,1.,n),axis=1))
    H=sparse.diags(zz,dtype=complex,format='csr')
    row=np.tile(ids,n)
    col=np.concatenate([ids^(1<<k) for k in range(n)])
    x=sparse.coo_matrix((np.full(len(row),transverse,dtype=complex),
                         (row,col)),shape=(nstate,nstate)).tocsr()
    H=H+x
    assert sparse.linalg.norm(H-H.getH())<1e-11
    return H,z


def build_joint_hamiltonian(A, source_strength, clock_strength=.22,
                            n_source=10, hop_strength=.5,
                            transverse=.19):
    ns=1<<n_source
    Hs,z=source_hamiltonian(n_source,transverse=transverse)
    P=A.shape[0];nc=4
    Ic=sparse.eye(nc,format='csr',dtype=complex)
    Ip=sparse.eye(P,format='csr',dtype=complex)
    Is=sparse.eye(ns,format='csr',dtype=complex)
    Hp=sparse.csr_matrix(hop_strength*A)
    # Clock-index c = 2*c_origin + c_remote.
    c=np.arange(4)
    z0=1-2*((c>>1)&1)
    z1=1-2*(c&1)
    Hclock=sparse.diags(.31/2*z0+.27/2*z1,dtype=complex)
    H=(sparse.kron(Hs,sparse.kron(Ip,Ic),format='csr')+
       sparse.kron(Is,sparse.kron(Hp,Ic),format='csr')+
       sparse.kron(Is,sparse.kron(Ip,Hclock),format='csr'))
    # Conditional potential is a genuinely joint quantum operator. It
    # entangles source, carrier and clocks without measuring any of them.
    diag=np.zeros((ns,P,4),dtype=float)
    diag[:,0,:] += source_strength*z[:,0,None]
    diag[:,0,:] += clock_strength*z0[None,:]
    diag[:,15,:] += clock_strength*z1[None,:]
    H += sparse.diags(diag.reshape(-1),dtype=complex,format='csr')
    assert H.shape==(ns*P*4,ns*P*4)
    assert sparse.linalg.norm(H-H.getH())<1e-11
    return H,z


def initial_state(n_source=10,sites=16):
    # Fixed source configuration, a localized carrier, and two stationary
    # equatorial quantum clocks, entirely in one shared Hilbert space.
    state=np.zeros((1<<n_source,sites,2,2),dtype=complex)
    state[0,0,:,:]=.5
    assert abs(np.linalg.norm(state)-1)<1e-12
    return state.reshape(-1)


def reduced_qubit(psi,shape,kind):
    s=psi.reshape(shape)
    if kind=='source':
        # Source spin number 0, least-significant bit of source index.
        w=s.reshape(shape[0]//2,2,shape[1],2,2).transpose(0,2,3,4,1)
    elif kind=='origin_clock':
        w=s.transpose(0,1,3,2)
    elif kind=='remote_clock':
        w=s
    else:raise ValueError(kind)
    w=w.reshape(-1,2)
    return w.T@np.conj(w)


def qubit_bures_angle(a,b):
    # Root fidelity convention: Froot^2=Tr(rho sigma)+2 sqrt(det rho det sigma).
    da=max(0.,float(np.real(np.linalg.det(a))))
    db=max(0.,float(np.real(np.linalg.det(b))))
    fidelity=float(np.real(np.trace(a@b)))+2*math.sqrt(da*db)
    return math.acos(math.sqrt(np.clip(fidelity,0.,1.)))


def two_qubit_source_clock_information(psi,shape,which='remote'):
    """Quantum mutual information I(source spin 0 : specified fixed clock)."""
    s=psi.reshape(shape[0]//2,2,shape[1],2,2)
    if which=='remote':
        w=s.transpose(0,2,3,1,4).reshape(-1,4)
    elif which=='origin':
        w=s.transpose(0,2,4,1,3).reshape(-1,4)
    else:raise ValueError(which)
    rho=w.T@w.conj()
    r=rho.reshape(2,2,2,2)
    rho_s=np.einsum('abcb->ac',r)
    rho_c=np.einsum('abad->bd',r)
    def entropy(q):
        eig=np.linalg.eigvalsh(q)
        eig=eig[eig>1e-14]
        return -float(np.sum(eig*np.log(eig)))
    mi=entropy(rho_s)+entropy(rho_c)-entropy(rho)
    assert mi>=-1e-11
    return max(0.,mi)


def expectation(psi,H):
    return float(np.real(np.vdot(psi,H@psi)))


def joint_evolution(A,source_strength,steps=52,dt=.12):
    H,z=build_joint_hamiltonian(A,source_strength)
    ns=1024;nc=4;P=16
    shape=(ns,P,2,2)
    psi=initial_state()
    first=psi.copy()
    energy0=expectation(psi,H)
    rho={name:reduced_qubit(psi,shape,name)
         for name in ('source','origin_clock','remote_clock')}
    paths={name:0. for name in rho}
    energy_drift=0.
    max_norm_error=0.
    target_prob=[]
    source_z=[]
    for _ in range(steps):
        psi=expm_multiply((-1j*dt)*H,psi)
        norm_error=abs(np.linalg.norm(psi)-1)
        max_norm_error=max(max_norm_error,float(norm_error))
        E=expectation(psi,H)
        energy_drift=max(energy_drift,abs(E-energy0))
        for name in rho:
            next_rho=reduced_qubit(psi,shape,name)
            paths[name]+=qubit_bures_angle(rho[name],next_rho)
            rho[name]=next_rho
        ps=psi.reshape(shape)
        prob=abs(ps)**2
        target_prob.append(float(prob[:,15,:,:].sum()))
        source_z.append(float(np.sum(prob*z[:,0,None,None,None])))
    final=psi.copy()
    # Reverse the SAME, time-independent joint generator. No reset or
    # classical recomputation of the source's history is used.
    for _ in range(steps):
        psi=expm_multiply((1j*dt)*H,psi)
    inverse_error=float(np.max(abs(psi-first)))
    assert inverse_error<1e-10 and energy_drift<1e-9
    assert max_norm_error<1e-9
    origin_rho=reduced_qubit(final,shape,'origin_clock')
    remote_rho=reduced_qubit(final,shape,'remote_clock')
    # A reduced clock's purity <1 proves interaction-induced entanglement.
    purity0=float(np.real(np.trace(origin_rho@origin_rho)))
    purity1=float(np.real(np.trace(remote_rho@remote_rho)))
    info0=two_qubit_source_clock_information(final,shape,'origin')
    info1=two_qubit_source_clock_information(final,shape,'remote')
    return {'sourceCarrierCoupling':source_strength,
            'globalHilbertDimension':len(first),
            'totalAction':steps*dt,'steps':steps,
            'initialJointEnergy':energy0,
            'maxJointEnergyConservationError':energy_drift,
            'maxNormError':max_norm_error,
            'quantumInverseMaxAmplitudeError':inverse_error,
            'localBuresClockPathLengths':paths,
            'originClockFinalPurity':purity0,
            'remoteClockFinalPurity':purity1,
            'sourceSpinToOriginClockMutualInformationNats':info0,
            'sourceSpinToRemoteClockMutualInformationNats':info1,
            'maxCarrierTargetProbability':max(target_prob),
            'finalCarrierTargetProbability':target_prob[-1],
            'initialSourceSpinZ':1.,
            'finalSourceSpinZ':source_z[-1],
            'sourceSpinZFirstEightActions':source_z[:8]}


def floquet_source_pulse(psi,src,inverse=False):
    """Exact source-only unitary in the *same* joint wavefunction."""
    if inverse:
        psi*=np.conj(src.phase[:,None,None])
        src.xrotate(psi,inverse=True)
    else:
        src.xrotate(psi)
        psi*=src.phase[:,None,None]


def joint_floquet_source(A,source_strength,cycles=48,pulse_error=.08,
                         hop_angle=.17,clock_strength=.22,
                         source_interaction=1.):
    """One joint quantum Floquet matter/clock/carrier state, plus driver.

    The 3-state driver is a unitary permutation on an explicit qutrit Hilbert
    space but starts in a definite basis state, so only its active sector is
    materialized. A finite energy/work reservoir is NOT represented.
    """
    src=source_bench.QuantumSource(n=10,interaction=source_interaction,
                                   error=pulse_error)
    P=16;ns=1024;nc=4
    shape=(ns,P,2,2)
    e,V=np.linalg.eigh(A)
    hop=(V*np.exp(-1j*hop_angle*e))@V.T
    hop_inv=hop.conj().T
    spin_z=1-2*(np.arange(ns)&1)
    c=np.arange(nc)
    clock_z0=1-2*((c>>1)&1)
    clock_z1=1-2*(c&1)
    phases=np.ones((ns,P,nc),dtype=complex)
    phases*=np.exp(-1j*(.31/2*clock_z0+.27/2*clock_z1))[None,None,:]
    phases[:,0,:]*=np.exp(-1j*(
        source_strength*spin_z[:,None]+clock_strength*clock_z0[None,:]))
    phases[:,15,:]*=np.exp(-1j*clock_strength*clock_z1)[None,:]
    def one_action(psi,rotor,inverse=False):
        if inverse:
            rotor=source_bench.driver_inverse(rotor)
            if rotor==3:floquet_source_pulse(psi,src,inverse=True)
            psi[:]=np.einsum('ij,sjc->sic',hop_inv,psi,optimize=True)
            psi*=np.conj(phases)
        else:
            psi*=phases
            psi[:]=np.einsum('ij,sjc->sic',hop,psi,optimize=True)
            if rotor==3:floquet_source_pulse(psi,src)
            rotor=source_bench.driver_forward(rotor)
        return rotor
    psi=initial_state().reshape(ns,P,nc)
    first=psi.copy()
    rotor=1
    # Reference H0 provides an *energy audit* only. The controlled Floquet
    # pulse does not commute with it; no work battery is embedded.
    passive_H,_=build_joint_hamiltonian(A,source_strength,
                    clock_strength=clock_strength,hop_strength=hop_angle,
                    transverse=0.)
    energy0=expectation(psi.reshape(-1),passive_H)
    rho={name:reduced_qubit(psi,shape,name)
         for name in ('source','origin_clock','remote_clock')}
    paths={name:0. for name in rho}
    mag=[1.]
    energy_after=[]
    for k in range(cycles*3):
        rotor=one_action(psi,rotor)
        for name in rho:
            nr=reduced_qubit(psi,shape,name)
            paths[name]+=qubit_bures_angle(rho[name],nr)
            rho[name]=nr
        if k%3==2:
            probabilities=np.sum(abs(psi)**2,axis=(1,2))
            mag.append(float(probabilities@src.z_mean))
            energy_after.append(expectation(psi.reshape(-1),passive_H))
    assert rotor==1
    strob=np.array(mag)*(-1.)**np.arange(len(mag))
    Q=float(np.mean(strob[cycles//2:]))
    energy_drift=float(max(abs(e-energy0) for e in energy_after))
    for _ in range(cycles*3):rotor=one_action(psi,rotor,inverse=True)
    err=float(np.max(abs(psi-first)))
    assert rotor==1 and err<3e-11
    return {'sourceCarrierCoupling':source_strength,
            'sourcePulseError':pulse_error,
            'sourceIsingInteraction':source_interaction,
            'internalRotorPeriod':3,
            'sourceOrderPeriodInElementaryActions':6,
            'FloquetCycles':cycles,
            'jointQuantumHilbertDimensionExcludingDefiniteDriverSector':len(first.reshape(-1)),
            'jointQuantumHilbertDimensionIncludingDriver':3*len(first.reshape(-1)),
            'lateStaggeredSourceOrder':Q,
            'sourceMagnetizationFirstEightFloquetCycles':mag[:9],
            'localBuresClockPathLengths':paths,
            'referencePassiveEnergyInitial':energy0,
            'maxReferencePassiveEnergyChange':energy_drift,
            'quantumInverseMaxAmplitudeError':err,
            'interpretation':'joint Floquet source-clock-carrier unitary; incomplete internal-driver energy accounting'}


def run():
    graph,poly=cross_polytope_from_e8()
    free=joint_evolution(poly['adjacency'],0.)
    coupled=joint_evolution(poly['adjacency'],.28)
    clock_delta={name:coupled['localBuresClockPathLengths'][name]-
                free['localBuresClockPathLengths'][name]
                for name in free['localBuresClockPathLengths']}
    driven_free=joint_floquet_source(poly['adjacency'],0.)
    driven_coupled=joint_floquet_source(poly['adjacency'],.28)
    driven_uncoupled_spins=joint_floquet_source(poly['adjacency'],0.,
                                               source_interaction=0.)
    driven_coupled_error12=joint_floquet_source(poly['adjacency'],.28,
                                               pulse_error=.12)
    driven_delta={name:driven_coupled['localBuresClockPathLengths'][name]-
                  driven_free['localBuresClockPathLengths'][name]
                  for name in driven_free['localBuresClockPathLengths']}
    return {'model':'single energy-conserving quantum E8-crosspolytope matter source, carrier and clocks',
            'E8AcceptedGraphSites':graph['n'],
            'induced16Vertex8DOrthoplex':{
                'vertexCount':16,'edgeCount':poly['rootEdges'],
                'antipodalPairs':8,'shortestTwoHopPathsOpposite':14,
                'maxAxisOrthogonalityError':poly['maxAxisOrthogonalityError'],
                'freeCarrierPerfectAntipodalTransferFidelity':poly['oppositeTransferFidelity'],
                'freeCarrierExactRevivalError':poly['revivalMaxAmplitudeError']},
            'sourceDisconnectedControl':free,
            'sourceCoupled':coupled,
            'sourceCouplingMinusDisconnectedClockChanges':clock_delta,
            'jointTimeCrystallineFloquetDisconnectedControl':driven_free,
            'jointTimeCrystallineFloquetCoupled':driven_coupled,
            'jointFloquetUncoupledSpinControl':driven_uncoupled_spins,
            'jointFloquet12PercentErrorCoupled':driven_coupled_error12,
            'FloquetSourceCouplingMinusDisconnectedClockChanges':driven_delta,
            'classification':[
                'This is one joint unitary Hilbert space: 10 source spins, a 16-position carrier and two fixed local qubit clocks.',
                'One time-independent Hermitian generator is used everywhere and its expectation is conserved.',
                'Any periodic carrier transfer is a finite-system quantum revival, not independently a time crystal.',
                'A separate Floquet variant now evolves that same ten-spin period-doubled source and both clocks in one 196608-dimensional driver-inclusive joint quantum unitary; its passive-energy drift is measured.',
                'The internal three-state driver remains an ideal work reservoir in that variant: it is reversible but not proven energy conserving. Only the static-H variant conserves a specified joint energy.',
                'Source-coupling strength and clock interaction are chosen model parameters, not a derived gravitational field or physical speed of light.'
            ]}


if __name__=='__main__':
    out=run()
    # Keep the numerical array out of the JSON; it is retained internally
    # for the matrix construction and all exact geometry checks.
    print('E8_H4_UNIFIED_SOURCE_CLOCK '+json.dumps(out))

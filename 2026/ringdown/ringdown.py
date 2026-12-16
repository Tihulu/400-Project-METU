"""Kerr ringdown with a two-qubit Hermitian residual. Python 3.12.
The classical Kerr kernels and independent solver are from Stein's qnm package.
Run study.py to generate the recorded experiments.
"""
from itertools import product
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize, root
import qnm
from qiskit import QuantumCircuit
from qiskit.quantum_info import Pauli, Statevector, SparsePauliOp
from qiskit_aer import AerSimulator

T_SUN = 4.9254909476412675e-6  # solar mass in seconds
MASS, SPIN = 68.4, .68
SPINS = sorted({round(k*.05, 2) for k in range(19)} | {.67, .68, .69, .875})
LABELS = [''.join(p) for p in product("IXYZ", repeat=2)]
P = np.array([Pauli(p).to_matrix() for p in LABELS])
BASES = [''.join(p) for p in product("XYZ",repeat=2)]

def physical(z, mass=MASS):
    """z = M omega = u-i v; input mass is redshifted, in solar masses."""
    t = mass*T_SUN
    return (z.real/(2*np.pi*t), -z.imag/t, 1000*t/(-z.imag))

def recurrence(z, spin, N=192, L=12):
    """Cook & Zalutskiy (2014), radial terms from qnm with s=-2, m=2."""
    A = qnm.angular.sep_const_closest(4+0j, -2, spin*z, 2, L)
    d0,d1,d2,d3,d4 = qnm.radial.D_coeffs(z, spin, -2, 2, A)
    k = np.arange(N+1, dtype=float)
    return ((k+1)*(k+d0), k*(-2*k+d1+2)+d3, (k-1)*(k+d2-2)+d4)

@lru_cache(256)
def block(z, spin, N=192, L=12):
    """Eliminate rows N..4. Row normalization preserves the null space."""
    if N < 3: raise ValueError("need four rows")
    a,b,c = recurrence(z,spin,N,L)
    d = b[-1]
    for k in range(N-1,2,-1):
        d = b[k] - a[k]*c[k+1]/d
    mat = np.diag([b[0], b[1], b[2], d]) + np.diag(a[:3],1) + np.diag(c[1:4],-1)
    return mat / np.linalg.norm(mat,axis=1)[:,None]

def pauli(T):
    H = T.conj().T @ T
    return np.einsum('pij,ji->p',P,H).real/4

def circuit(angles):
    """Order |q1 q0>. First three angles set four magnitudes, last three phases."""
    u,v,w,p,q,r = angles
    qc = QuantumCircuit(2)
    qc.ry(2*u,1)
    qc.x(1)
    qc.cry(2*v,1,0)
    qc.x(1)
    qc.cry(2*w,1,0)
    qc.p(p,0)
    qc.p(q,1)
    qc.cp(r-p-q,1,0)
    return qc

def encode(v):
    """Invert the state preparation circuit, up to global phase."""
    a,b,c,d = np.abs(v)
    return np.r_[np.arctan2(np.hypot(c,d),np.hypot(a,b)),np.arctan2(b,a),
                 np.arctan2(d,c),np.angle(v[1:]*np.conj(v[0]))]

def seed_angles(T):
    # Satisfy the first three rows at a trial frequency, without solving for it.
    v = np.ones(4,complex)
    for k in range(3):
        v[k+1] = -T[k,:k+1]@v[:k+1]/T[k,k+1]
    return encode(v)

def energy(x,spin):
    """Exact Pauli expectation of a Qiskit state, including all 16 terms."""
    T = block(complex(x[0],-x[1]), spin)
    v = Statevector.from_instruction(circuit(x[2:])).data
    means = np.einsum('i,pij,j->p',v.conj(),P,v).real
    return float(pauli(T)@means)

def gradient(x,spin):
    # Classical simulator gradient. The two spectral components use central
    # differences of T. The other six follow by differentiating the circuit.
    u,v,w,p,q,r = x[2:]
    a,b,c,d,e,f = np.cos(u),np.sin(u),np.cos(v),np.sin(v),np.cos(w),np.sin(w)
    phase = np.exp(1j*np.array([0,p,q,r]))
    psi = phase * [a*c,a*d,b*e,b*f]
    dv = phase * np.array([[-b*c,-b*d,a*e,a*f],[-a*d,a*c,0,0],[0,0,-b*f,b*e]])
    dv = np.vstack((dv,1j*np.diag(psi)[1:]))
    z = complex(x[0], -x[1])
    T = block(z,spin)
    h = 2.e-6
    spectral = [(block(z+h*k,spin)-block(z-h*k,spin))@psi/(2*h) for k in (1,-1j)]
    jacobian = np.vstack((spectral,dv @ T.T))
    return 2*(jacobian@(T@psi).conj()).real

def variational(spin,guess):
    """Joint local search in the frequency plane and six circuit angles."""
    x0 = np.r_[guess.real, -guess.imag, seed_angles(block(guess,spin))]
    history = []
    result = minimize(energy, x0, args=(spin,), jac=gradient, method='BFGS',
                      callback=lambda x: history.append(x.copy()),
                      options={'gtol': 1e-8, 'maxiter': 240})
    x = result.x
    z = complex(x[0], -x[1])
    v = Statevector.from_instruction(circuit(x[2:]))
    T = block(z,spin)
    direct = float(np.linalg.norm(T@v.data)**2)
    op = SparsePauliOp(LABELS, pauli(T))
    assert np.allclose(op.to_matrix(), T.conj().T@T, atol=1e-13,rtol=0)
    assert abs(v.expectation_value(op).real-direct)<1e-12
    if direct>1e-12 or z.imag>=0: raise RuntimeError((spin,guess,result,direct))
    return z,x[2:],direct,result,np.array([x0]+history)

@lru_cache(None)
def reference(n):
    return qnm.modes_cache(s=-2,l=2,m=2,n=n)

def classical(spin,n):
    return reference(n)(a=float(spin))[0]

def check_depth(spin,guess,N,L):
    def f(x):
        d = np.linalg.det(block(complex(x[0],-x[1]),spin,N,L))
        return [d.real,d.imag]
    r = root(f,[guess.real,-guess.imag],tol=1e-12)
    if np.linalg.norm(r.fun)>1e-11: raise ArithmeticError(r)
    return complex(r.x[0],-r.x[1])

def measurement_circuits(angles):
    out=[]
    for basis in BASES:
        qc=circuit(angles)
        for q,p in enumerate(reversed(basis)):
            if p=='Y': qc.sdg(q)
            if p in 'XY': qc.h(q)
        qc.measure_all()
        out.append(qc)
    return out

def outcome_weights(coeff):
    """Assign XI to XZ, IX to ZX, etc. Preserve within-setting covariance."""
    w=np.zeros((9,4))
    for label,c in zip(LABELS[1:],coeff[1:]):
        row=BASES.index(label.replace('I','Z'))
        for bit in range(4):
            w[row,bit]+=c*(-1)**sum(int(b) for b,p in zip(f'{bit:02b}',label) if p!='I')
    return w

def sample(angles,coeff,shots,reps,seed):
    """Aer, independent shot streams per circuit, all nine Pauli bases."""
    backend=AerSimulator(method='statevector',max_parallel_threads=1)
    measurements=measurement_circuits(angles)
    job=backend.run(measurements*reps, shots=shots, seed_simulator=seed)
    counts=job.result().get_counts()
    count_array=np.array([[d.get(f'{j:02b}',0) for j in range(4)] for d in counts]).reshape(reps,9,4)
    assert np.all(count_array.sum(axis=2)==shots)
    w=outcome_weights(coeff)
    means=coeff[0]+np.einsum('rji,ji->r',count_array,w)/shots
    prob=np.array([Statevector.from_instruction(q.remove_final_measurements(inplace=False)).probabilities()
                   for q in measurements])
    exact=coeff[0]+(w*prob).sum()
    sigma=np.sqrt(np.sum((w*w*prob).sum(1)-((w*prob).sum(1))**2)/shots)
    return means,count_array,exact,sigma


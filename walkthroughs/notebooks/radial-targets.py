# %% [markdown]
# # Which energy was my VQE minimizing?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](radial-targets.ipynb) · [Python source](radial-targets.py) · [Environment](../requirements.txt)
#
#
# I started with one question. If I visit the same radius twice, should the ground energy change? Here I fit five operators separately, including the one I accidentally built in 2022. The pink curve uses the inverse spatial metric for a different kinetic energy. All five calculations are local four-qubit simulations.
#
# [Interactive comparison](https://tihulu.github.io/400-Project-METU/#check) · [Slides 41–42](https://tihulu.github.io/400-Project-METU/#presentation-targets) · [Türkçe](../../notebooks/radial-targets.tr.ipynb) · [Environment](../../notebooks/README.md) · [Original script](../../hawkingrad.py) · [Corrected script](../../examples/phys400/hawkingrad.py)
#
# Run this notebook from the checkout. The default mass is 5. Try any integer from 0 to 10 and rerun. With $G=c=\hbar=m=1$, the mass $M$ that I change belongs to the source. I keep the test particle mass $m$ fixed.

# %% [markdown]
# ## 1 · Build the same four-qubit grid
#
# The three squared momenta act on adjacent qubit pairs (3,2), (2,1) and (1,0). Sharing qubits constrains the ground state. This finite grid leaves a positive minimum even in flat space.
#
# $$
# Q_{jj}=(j-2)\sqrt{\pi/8},\quad F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad
# B=(F^\dagger QF)^2,\quad K=\frac{B_x+B_y+B_z}{2},\quad k_0=\lambda_{\min}(K).
# $$

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "notebooks").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "notebooks"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01. Rebuild the four-qubit grid and check its smallest kinetic eigenvalue against the
# analytical reference.
from pathlib import Path
import sys, csv
import numpy as np
import matplotlib.pyplot as plt
root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/'further/radial_targets.py').is_file())
sys.path.insert(0, str(root))
from further import radial_targets as lab
from further.hawkingrad_fixed import read_original, make_operators
M = 5
K, old, fixed = make_operators(read_original(root/'hawkingrad.py'))
k0 = np.linalg.eigvalsh(K)[0]
np.testing.assert_allclose(old.to_matrix(), 2*K, atol=1e-14)
print(f"k₀ = {k0:.10f}, π/16 = {np.pi/16:.10f}")

# %% [markdown]
# ## 2 · Two errors and a separate geometric question
#
# In [Dhaulakhandi & Behera](https://arxiv.org/pdf/2112.15508#page=2) the inner halves in Eq. 5 drop out in Eq. 11. Eq. 12 is its Pauli expansion. My circuit used these doubled coefficients and updated the previous matrix. To isolate the mistakes I change one thing at a time. Here $i$ counts steps starting at one.
#
# $$
# \psi_i=1+\frac{M}{2r_i},\quad s_i=\frac{\psi_i^{1/4}}{2},\quad A_i=\prod_{j=1}^{i}s_j,\qquad
# \begin{aligned}
# H_5^{(d)} &= s_i K & H_{12}&=2s_iK\\
# H_{\rm half}&= A_i K & H_{\rm old}&=2A_iK
# \end{aligned}
# $$
#
# For the fifth target I set $r=\rho$ and freeze the spatial metric at each isotropic radius, keeping coordinate momenta fixed. The [Schwarzschild spatial slice](https://arxiv.org/pdf/gr-qc/0612097#page=3) gives a quadratic kinetic term. It describes neither a particle falling through the horizon nor the field radiated by the hole. [The derivation](../../further/hamiltonian.md) treats the energy at infinity separately.
#
# $$
# \gamma^{ab}=\psi^{-4}\delta^{ab},\quad T_\Sigma=\frac{\gamma^{ab}P_aP_b}{2m}=\frac{K}{m\psi^4},\quad R=r\psi^2 .
# $$

# %%
# Step 02. Label each target with both its operator normalization and radius update. Keep the
# inverse-metric model as a separate question.
names = ['Corrected · Eq. 5', 'Eq. 12 once', 'Halve only', 'Old 2022 code', 'Schwarzschild slice']
specs = list(lab.operators(M))
for name, d in zip(names, [s for s in specs if s["r"] == 1], strict=True):
    print(f"{name:<28}  a = {d['a']:.9f}    E₀ = {d['a']*k0:.9f}")
print("R(r=1) =", (1 + M/2)**2)

# %% [markdown]
# ## 3 · Start each VQE from scratch
#
# All the terms commute in the X basis. Four independent rotations can reach the ground state. At a single angle each objective is sinusoidal. [Rotosolve](https://arxiv.org/abs/1905.09692) uses three settings per angle. I update qubits 0, 2, 1, 3 once each. One sweep need not converge, so I keep every result. I run both exact and finite-shot optimization for every target. In the sampled run each setting uses 1,024 measurements and the final readout uses another 1,024. The [implementation](../../further/radial_targets.py) gives each fit a separate seed. “Old 2022 code” specifies the operator only. I used a different circuit and optimizer in 2022.
#
# $$
# |\theta\rangle=\bigotimes_q R_y(\theta_q)|0\rangle,\qquad
# C(\delta)=c+A\cos\delta+B\sin\delta,\qquad
# \delta_*=\operatorname{atan2}(-B,-A).
# $$
#
# $$
# H=aK,\qquad E_0=a k_0,\qquad
# \widehat E=\frac{a}{N}\sum_b n_b\langle b_X|K|b_X\rangle .
# $$

# %%
# Step 03. Start each optimization from the same controlled initialization and evaluate the
# final state against the corresponding exact target.
rows = []
for d in specs:
    ideal, _, _ = lab.fit(d, 0)
    value, theta, counts = lab.fit(d, lab.SHOTS)
    reference = np.linalg.eigvalsh(d['a']*K)[0]
    rows.append(dict(**d, exact=reference, ideal=ideal, sampled=value, counts=counts))
assert len(rows) == 5*39
print(len(rows)*2, "VQE")
print(f"{'H':<28} {'E₀':>12} {'VQE':>12} {'N=1024':>12}")
for name,d in zip(names, [v for v in rows if v['r']==1], strict=True):
    print(f"{name:<28} {d['exact']:12.8f} {d['ideal']:12.8f} {d['sampled']:12.8f}")

# %% [markdown]
# ## 4 · Read the register and check the saved data
#
# The histograms use the order $q_3q_2q_1q_0$. Conjugate the dense matrix by four Hadamards and recompute each sampled energy from all 16 bins. The final assertion checks the published data in the pinned environment.
#
# $$
# D=U^\dagger K U,\quad U=H_{\rm Had}^{\otimes 4},\quad \widehat E=a\,\frac{\sum_b n_bD_{bb}}{\sum_b n_b}.
# $$

# %%
# Step 04. Rotate every bit to the common measurement basis. Compare the fresh finite-shot
# values with the stored rows keyed by target and radius.
U = np.array([[1]])
for _ in range(4):
    U = np.kron(U, np.array([[1,1],[1,-1]])/np.sqrt(2))
D = U.T @ K @ U
with lab.TABLE.open() as f:
    saved = {(d['target'],float(d['r'])):d for d in csv.DictReader(f)
             if int(d['M'])==M and d['direction']!='back'}
for d in rows:
    raw = d['counts']
    check = d['a'] * (D.diagonal().real @ raw) / raw.sum()
    np.testing.assert_allclose(check, d['sampled'], rtol=1e-12, atol=0)
    cached = saved[d['target'],d['r']]
    np.testing.assert_array_equal(raw,[int(cached[f'c{i}']) for i in range(16)])
print("max |VQE / E₀ − 1| =", max(abs(d['ideal']/d['exact']-1) for d in rows))
print("N =", lab.SHOTS, "×", len(rows), "× 13 =", lab.SHOTS*len(rows)*13)

# %% [markdown]
# ## 5 · Compare the lines with measurements
#
# The left panel compares my implementation and its controls. The right panel isolates the spatial term on a logarithmic scale. Crosses come from the archived SLSQP statevector plot only at $M=5$. I omit unresolved pixels. The dashed vertical marks the throat where the areal radius is smallest. Below it, decreasing $r$ moves toward the other asymptotic end of the spatial slice.
#
# $$
# R_{\min}=2M\text{ at }r=M/2\ (M>0),\qquad E_{\Sigma,0}=k_0/\psi^4,\qquad E_{5,0}=s k_0 .
# $$

# %%
# Step 05. Plot the same points with the historical audit values to identify changes due to
# scaling, accumulated factors or finite shots.
palette = ['#1765ad','#087864','#7356ad','#b7550c','#af2969']
fig, axes = plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
for ax, js in zip(axes, [[0,1,2,3],[0,4]]):
    for j in js:
        group = [d for d in rows if d['target']==lab.TARGETS[j]]
        r = [d['r'] for d in group]
        ax.plot(r,[d['exact'] for d in group],color=palette[j],lw=1.7,label=names[j])
        ax.scatter(r,[d['sampled'] for d in group],s=13,facecolors='none',edgecolors=palette[j])
    ax.set(xlabel='r',ylabel='E',xlim=(0.06,3.94))
    ax.grid(alpha=.22)
    if 0 < M/2 <= 3.9:
        ax.axvline(M/2,ls='--',color='#6a7782',lw=.9,label='M/2')
if M == 5:
    with (root/'further/radius_audit.csv').open() as f:
        archive = [d for d in csv.DictReader(f) if d['cell']=='3' and d['status']=='resolved']
    axes[0].scatter([float(d['r']) for d in archive],[float(d['red']) for d in archive],
                    s=28,marker='x',color='#c32d3f',label='2022 · SLSQP',zorder=4)
axes[1].set_yscale('log')
for ax in axes:
    ax.legend(fontsize=8,framealpha=.95)
fig.suptitle(f"M = {M}   ·   Lines = theory     ○ VQE, 1,024 shots")
plt.show()

# %% [markdown]
# ## 6 · Switch off gravity
#
# At $M=0$ the two local normalizations remain flat. The finite momentum grid still sets the energy. Reverse the order to see how the old code assigns different numbers to the very same radius. The sampled points here use the stored flat-space run.
#
# $$
# \psi=1,\quad s=1/2,\quad A_i=2^{-i},\quad
# E_5=\pi/32,\quad E_{12}=E_\Sigma=\pi/16,\quad
# E_i^{\rm old}=2E_i^{\rm half}=\frac{\pi}{8}2^{-i}.
# $$

# %%
# Step 06. Take the zero-mass control directly from the table. An accumulated update can leave a
# spurious trend in flat space.
with lab.TABLE.open() as f:
    flat = [d for d in csv.DictReader(f) if int(d['M'])==0]
fig,ax = plt.subplots(figsize=(9,4.3),layout='constrained')
for j in [0,1,2,3]:
    sample = [d for d in flat if d['target']==lab.TARGETS[j] and d['direction']!='back']
    r = [float(d['r']) for d in sample]
    expected = [float(d['exact']) for d in sample]
    print(f"r = 0.4    {names[j]:<28}    E₀ = {expected[3]:.8f}")
    ax.semilogy(r,expected,label=names[j]+(' = EΣ' if j==1 else ''),color=palette[j])
    ax.scatter(r,[float(d['sampled']) for d in sample],s=14,edgecolors=palette[j],facecolors='none')
back = [d for d in flat if d['target']=='old' and d['direction']=='back']
ax.plot([float(d['r']) for d in back],[float(d['exact']) for d in back],
        ls='--',color=palette[3],label='Old 2022 code ←')
ax.set(title='M = 0     ·     ○ VQE    N = 1024',xlabel='r',ylabel='E')
ax.legend(ncols=2,fontsize=8)
ax.grid(alpha=.22)
plt.show()

# %% [markdown]
# The flat-space test tells me which part of the drop I introduced in code. The comparison with the spatial metric asks a separate physical question. For the particle model on the poster I use the corrected scan. For the emitted field I use [occupation and transmission](measurements.ipynb).

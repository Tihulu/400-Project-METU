# %% [markdown]
# # How much of a wave packet reaches infinity?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](wave-packet.ipynb) · [Python source](wave-packet.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](wave-packet.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# **What I measure here.** I propagate a packet with an auxiliary time parameter and measure the probability on the transmitted side. I compare it with transmission averaged over the packet bandwidth. Occupation comes from a separate thermal calculation.
#
# $$
# (-\partial_x^2+U_\ell)u=w^2u,\quad x=r_*/M,\quad w=M\omega
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# In my [thermal VQE experiment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I took the transmission probabilities from a classical solver. Here I want to calculate one of them with a circuit. I send a wave packet outwards from just outside the horizon and ask a single yes-or-no question at the end. Did it get to the far side of the curvature barrier?
#
# I check an actual six-qubit Qiskit circuit for one step. I then use fast Fourier transforms (FFTs) to simulate the same split evolution on an 11-qubit grid for 11,000 steps. The last experiment weights the incident packet by a thermal spectrum. Everything runs on a CPU.
#
# Keep the full checkout, install [the notebook environment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md) and choose **Restart Kernel and Run All Cells**. The cells work offline.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/wave-packet.tr.ipynb) · [Python source](https://github.com/Tihulu/400-Project-METU/blob/main/further/wave_packet.py) · [Reference runs](https://github.com/Tihulu/400-Project-METU/blob/main/further/wave_packet.csv) · [Scattering experiment](https://tihulu.github.io/400-Project-METU/#waves)

# %% [markdown]
# ## 1 · Where does the barrier come from?
#
# Take a real, massless, minimally coupled scalar field outside a static Schwarzschild black hole of mass $M$. Set $G=c=\hbar=k_B=1$. The sphere of areal radius $R$ has area $4\pi R^2$. Separate a mode with angular momentum numbers $\ell,m$ and frequency $\omega$ as measured at infinity.
#
# $$
# \Phi_{\omega\ell m}=\frac{u(x)}{R}Y_{\ell m}(\theta,\phi)e^{-i\omega t},
# \quad y=\frac{R}{M}>2,\quad x=\frac{r_*}{M}=y+2\log(y/2-1),\quad w=M\omega .
# $$
#
# The tortoise coordinate $x$ sends the horizon to $-\infty$. Even negative $x$ is in the exterior. In this coordinate the radial equation for spin zero takes the following form, using [Boonserm and Visser, Eqs. 1–3](https://arxiv.org/pdf/0806.2209#page=1).
#
# $$
# \left[-\frac{d^2}{dx^2}+U_\ell(x)\right]u=w^2u,\qquad
# U_\ell(x)=\left(1-\frac{2}{y}\right)
# \left[\frac{\ell(\ell+1)}{y^2}+\frac{2}{y^3}\right].
# $$
#
# A useful test is the s wave, $\ell=0$. Even without angular momentum the last term creates a barrier. Its maximum is $27/1024$ at $y=8/3$. I choose $w_0=0.12$, near the peak of the [sampled energy spectrum](https://github.com/Tihulu/400-Project-METU/blob/main/further/hawking.csv). The central value of $w^2$ lies below that barrier.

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

# Computation 01 · Locate the scalar curvature barrier in the tortoise coordinate.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from qiskit import transpile
from qiskit.circuit.library import QFTGate
from qiskit.quantum_info import Statevector

# Find the two modules from the project root or the notebook folder.
root = next((p for p in (Path.cwd(), *Path.cwd().parents)
             if (p / "further" / "wave_packet.py").is_file()), None)
if root is None:
    raise FileNotFoundError("Use the full 400-Project-METU checkout.")
sys.path.insert(0, str(root / "further"))
import scattering as sc
import wave_packet as wp

w0, ell = 0.12, 0
y_peak = 8/3
# Map the analytic maximum from areal radius to the numerical coordinate.
x_peak = y_peak + 2*np.log(y_peak/2 - 1)
peak = sc.potential(x_peak, ell)
# Check the dimensionless potential height before comparing it with the incident energy.
np.testing.assert_allclose(peak, 27/1024)
print(f"x = {x_peak:.6f}    max U₀ = {peak:.8f}    w₀² = {w0**2:.8f}")

# %% [markdown]
# ## 2 · Turn a stationary equation into a packet experiment
#
# I use $H_\ell=-\partial_x^2+U_\ell$ as a generator and introduce an auxiliary parameter $\tau$. The eigenfunctions are the same radial scattering solutions as above. The phases evolve differently from the physical field, which has a second-order time equation.
#
# $$
# i\partial_\tau\psi=H_\ell\psi,\qquad
# \psi_w(x,\tau)=u_w(x)e^{-iw^2\tau},\qquad
# v_{\rm group}=\frac{d(w^2)}{dw}=2w .
# $$
#
# This construction computes a scattering probability. Interpreting $\tau$ as a Schwarzschild travel time would give a wrong velocity. I start with an outgoing Gaussian at $x_0=-240$. Its position and momentum standard deviations are $\sigma=40$ and $\sigma_k=1/(2\sigma)$.
#
# $$
# N=2^b,\quad \Delta x=\frac{L}{N},\quad x_j=(j-N/2)\Delta x,\qquad
# \psi_j(0)=C\,e^{-(x_j-x_0)^2/(4\sigma^2)}e^{iw_0 x_j},\qquad
# \sum_{j=0}^{N-1}|\psi_j|^2=1 .
# $$
#
# The qubits store the grid index $j$. FFT momentum bins are $k_m=2\pi m/L$ with $m=0,\ldots,N/2-1,-N/2,\ldots,-1$. The normalization $C$ already incorporates the grid spacing.

# %%
# Computation 02 · Specify a finite-bandwidth incident state on an evenly spaced periodic grid.
bits, L, sigma, x0 = 11, 2048., 40., -240.
N = 2**bits
dx = L/N
# Use the FFT ordering for momentum so the kinetic phase acts on the correct mode.
x, k, psi = wp.packet(w=w0, qubits=bits, length=L, sigma=sigma, x0=x0)
# Build the normalized Gaussian independently from the envelope and the incoming phase.
psi_check = np.exp(-((x-x0)/sigma)**2/4 + 1j*w0*x)
np.testing.assert_allclose(psi, psi_check / np.linalg.norm(psi_check), atol=1e-14)
np.testing.assert_allclose(k, 2*np.pi*np.fft.fftfreq(N, dx))
# An orthonormal transform preserves probability. Use the resulting distribution to test the
# width.
p_k = abs(np.fft.fft(psi, norm="ortho"))**2
sigma_k = np.sqrt(p_k @ (k-w0)**2)
print(f"N = {N}    Δx = {dx:.2f}    ⟨k⟩ = {p_k @ k:.6f}    σₖ = {sigma_k:.6f}")
print(f"P(k ≤ 0) = {p_k[k <= 0].sum():.2e}")
np.testing.assert_allclose(sigma_k, 1/(2*sigma), atol=1e-8)

# %% [markdown]
# ## 3 · What does one quantum step do?
#
# The potential is diagonal in position. The kinetic term is diagonal in momentum. I follow the [Fourier grid idea of Kassal et al.](https://arxiv.org/pdf/0801.2986#page=2) and use a [symmetric Strang step](https://doi.org/10.1137/0705041) of size $h$. In Qiskit the quantum Fourier transform $F$ has a **positive** exponential. NumPy’s normalized FFT therefore implements $F^\dagger$.
#
# $$
# F_{jm}=N^{-1/2}e^{2\pi i jm/N},\quad
# V_{jj}=e^{-ihU_\ell(x_j)/2},\quad D_{mm}=e^{-ih k_m^2}.
# $$
#
# $$
# e^{-ih H_\ell}=V F D F^\dagger V + O(h^3)
# $$
#
# Read right to left. Apply half the potential phase, switch to momentum, apply the kinetic phase, return to position and apply the other half. At fixed grid size the accumulated splitting error is second order in $h$ for a fixed duration. I check the Fourier sign separately because $k^2$ alone hides a reversal of momentum.
#
# The 64-point circuit below is a gate test. Its box is too small for the full scattering run. I remove any global phase before comparing the two vectors. I report gate counts after decomposition into single-qubit gates and controlled X gates, excluding state preparation, routing and measurement.

# %%
# Computation 03 · Check one quantum step against a Fourier split step on a small register.
dt = 0.25
b_test = 6
xs, ks, test = wp.packet(w=0.7, qubits=b_test, length=64., sigma=3., x0=-12.)
# A potential half step surrounds the full kinetic phase in momentum space.
half, kinetic = wp.phases(xs, ks, ell, dt)
np.testing.assert_allclose(half, np.exp(-0.5j*dt*sc.potential(xs, ell)))
np.testing.assert_allclose(kinetic, np.exp(-1j*dt*ks**2))

# Test the Fourier convention and bit order using a moving packet.
momentum = Statevector(test).evolve(QFTGate(b_test).inverse()).data
np.testing.assert_allclose(momentum, np.fft.fft(test, norm="ortho"), atol=1e-12)

# Now check the whole step, including both half phases.
qc = wp.step_circuit(half, kinetic)
gate_out = Statevector(test).evolve(qc).data
fft_out = half * np.fft.ifft(kinetic * np.fft.fft(half*test))
# Remove an unobservable global phase before comparing the two normalized states.
phase = np.angle(np.vdot(fft_out, gate_out))
delta = np.linalg.norm(gate_out * np.exp(-1j*phase) - fft_out)
print(f"‖e⁻ⁱᵠ ψ_QFT − ψ_FFT‖₂ = {delta:.3e}")
assert delta < 1e-11
# Decompose a single step at optimization level zero and record its logical gate cost.
gates = transpile(qc, basis_gates=["cx", "u"], optimization_level=0,
                  seed_transpiler=400)
print("One step", dict(gates.count_ops()), "   depth", gates.depth())

# %% [markdown]
# ## 4 · Can I read the answer from one qubit?
#
# For a free packet the center moves from $-240$ to $+420$ in an auxiliary interval $\tau_f=660/(2w_0)$. I stop before either outgoing lobe can travel around the periodic grid. Once the components separate, the probability of finding the most significant bit in state $1$ approximates the transmission of the whole packet.
#
# $$
# p_{\rm right}=\sum_{j=N/2}^{N-1}|\psi_j(\tau_f)|^2
# =\left\langle \frac{I-Z_{b-1}}{2}\right\rangle,\qquad
# p_{\rm left}=\sum_{j<N/2}|\psi_j(\tau_f)|^2 .
# $$
#
# The dividing point $x=0$ is just the middle of the grid. The horizon is at $x\to-\infty$. I use the FFT implementation below and decompose **one** full-size step to estimate the cost of a naive repetition of the circuit.

# %%
# Computation 04 · Evolve the full packet classically and check the one-qubit transmission readout.
tau = 330/w0
# Round to an integer step count and keep the same step size as in the circuit test.
steps = round(tau/dt)
half, kinetic = wp.phases(x, k, ell, dt)
# The large propagation uses a CPU FFT. Each call applies the same
# potential–kinetic–potential product tested against the small circuit.
def propagate(amplitudes, half_phase, kinetic_phase, count):
    current = amplitudes.copy()
    for _ in range(count):
        modes = np.fft.fft(half_phase * current)
        current = half_phase * np.fft.ifft(kinetic_phase * modes)
    return current

final = propagate(psi, half, kinetic, steps)
p = abs(final)**2
# The centred grid divides at x = 0. Sum probabilities on each side before the qubit check.
right, left = p[x >= 0].sum(), p[x < 0].sum()
# Qiskit labels the most significant qubit b−1.
msb = Statevector(final).probabilities([bits-1])
np.testing.assert_allclose(msb, [left, right], atol=1e-12)
assert abs(left+right-1) < 1e-9
print(f"τ = {tau:g}    steps = {steps}    P(0) = {left:.9f}    P(1) = {right:.9f}")
print(f"P(|x| < 32) = {p[abs(x)<32].sum():.3e}")

# Generic diagonal synthesis. No merging of phases across steps.
full = transpile(wp.step_circuit(half, kinetic), basis_gates=["cx", "u"],
                 optimization_level=0, seed_transpiler=400)
# Extrapolate from one compiled step. This gate count omits routing and state preparation.
cx = full.count_ops()["cx"]
print(f"CX per step = {cx:,}    CX per repetition of the experiment ≈ {cx*steps:,}")

# %% [markdown]
# ## 5 · Watch the packet separate
#
# I plot probability density $\lvert\psi_j\rvert^2/\Delta x$ on the left. On the right I zoom in on the barrier, using $U_0$ and $w_0^2$ on the same axis. The first plot has unit total area for each curve. Each shaded area in the final distribution gives one of the two measurement probabilities.

# %%
# Computation 05 · Plot the incident and scattered probability densities beside the curvature potential.
ink, teal, amber = "#172D4D", "#027970", "#BA4A12"
fig, (ax, zoom) = plt.subplots(1, 2, figsize=(10.7, 3.9), width_ratios=(1.65, 1),
                               layout="constrained")
# Divide by grid spacing so the shaded areas represent integrated probability.
ax.plot(x, abs(psi)**2/dx, color=ink, ls="--", lw=1.8, label="Incident")
for region, frac, color, label in [
        (x < 0, left, amber, "Reflected"),
        (x >= 0, right, teal, "Transmitted")]:
    ax.plot(x[region], p[region]/dx, color=color, lw=2, label=f"{label}  {frac:.1%}")
    ax.fill_between(x[region], p[region]/dx, color=color, alpha=0.28)
ax.axvline(0, color="#708197", lw=1)
ax.set(title="Before and after scattering", xlabel=r"$x=r_*/M$",
       ylabel=r"$|\psi_j|^2/\Delta x$", xlim=(-800,800), ylim=(0,.011))
ax.legend(frameon=False, loc="upper right", fontsize=9)

xx = np.linspace(-24, 28, 500)
zoom.plot(xx, sc.potential(xx, ell), color=ink, label=r"$U_0(x)$", lw=2)
# Compare the squared central frequency to the barrier on a separate coordinate scale.
zoom.axhline(w0**2, color=teal, ls="--", lw=2, label=r"$w_0^2$")
zoom.set(title="Curvature barrier", xlabel=r"$x=r_*/M$", ylim=(0,.030))
zoom.legend(frameon=False, loc="upper right")
for a in (ax, zoom):
    a.spines[["right","top"]].set_visible(False)
    a.grid(axis="y", alpha=.2)
plt.show()

# %% [markdown]
# ## 6 · Which reference value is fair?
#
# My [stationary solver](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.py) sends a wave **toward** the horizon. Following [Macedo et al., Eqs. 8–11](https://arxiv.org/pdf/1308.0018#page=2) at zero spin, I normalize the transmitted amplitude to unity. Here $k>0$ labels a component of the incident packet.
#
# $$
# u\sim e^{-ikx}\quad(x\to-\infty),\qquad
# u\sim A e^{-ikx}+B e^{ikx}\quad(x\to+\infty),
# \qquad \Gamma_\ell(k)=|A|^{-2}.
# $$
#
# Why can I reverse the launch direction? Take two solutions $u_L,u_R$, each with unit incident amplitude, from opposite sides. The Wronskian $W=u_L u_R'-u_L'u_R$ is constant because both solve the same second-order equation. Evaluating it at each end gives $-2ik t_R=-2ik t_L$, so both transmission amplitudes agree. The two sides have the same asymptotic wave number.
#
# A localized packet contains many wave numbers, so I average the stationary flux ratios over its momentum probability. Using $z$ with a standard normal distribution, I approximate the integral by 16-point Gauss–Hermite quadrature. The negligible negative-$k$ tail was checked in section 2.
#
# $$
# \bar\Gamma_\ell
# =\int_0^\infty p(k)\,\Gamma_\ell(k)\,dk
# \simeq \sum_a p_a\,\Gamma_\ell(w_0+\sigma_k z_a),
# \qquad \sum_a p_a=1 .
# $$

# %%
# Computation 06 · Use the incoming momentum distribution to average a stationary scattering reference.
plane, reflected = sc.scatter(w0, ell)
# Check the monochromatic flux first so it can serve as a comparison.
np.testing.assert_allclose(plane + reflected, 1, atol=1e-9, rtol=0)
# A separate ODE solution for each quadrature node.
ks_ref, weights, gamma = wp.quadrature(w0, ell, sigma, nodes=16)
# Weight each transmission by its incident probability. A packet probes a band of frequencies.
average = weights @ gamma
print(f"Γ₀(w₀)          {plane:.9f}")
print(f"⟨Γ₀⟩             {average:.9f}")
print(f"Packet           {right:.9f}")
print(f"Bandwidth shift  {average-plane:+.3e}")
print(f"Packet − mean    {right-average:+.3e}")
# Test the simulation against the bandwidth-corrected reference.
assert abs(right-average) < 5e-6

# %% [markdown]
# ## 7 · What would a finite sample resolve?
#
# I now draw $S$ independent measurements of the most significant bit from the final statevector. Each one is a Bernoulli trial. The standard error estimates the spread of repeated batches under ideal sampling. The last line estimates how many repetitions it would take to make this spread as small as the absolute difference from the packet reference.
#
# $$
# \widehat p=\frac{N_1}{S},\qquad
# {\rm SE}=\sqrt{\frac{p_{\rm right}(1-p_{\rm right})}{S}},\qquad
# S_{\rm target}=\frac{p_{\rm right}(1-p_{\rm right})}{(p_{\rm right}-\bar\Gamma_\ell)^2}.
# $$

# %%
# Computation 07 · Estimate transmission by reading the most significant qubit of the final state.
shots = 8192
final_state = Statevector(final / np.linalg.norm(final))
final_state.seed(400)
# Measure only the side of the grid. The position within each half is discarded.
counts = final_state.sample_counts(shots=shots, qargs=[bits-1])
observed = counts.get("1", 0) / shots
# For a Bernoulli event with probability p, the sample mean has variance p(1−p)/S.
variance = right * (1-right)
print({str(bit): int(n) for bit, n in counts.items()})
print(f"Observed = {observed:.5f}    SE ≈ {np.sqrt(variance/shots):.5f}")
# The predicted budget sets one standard error equal to the numerical residual.
print(f"S_target ≈ {variance/(right-average)**2:.2e}")

# %% [markdown]
# ## 8 · Which numerical choice matters most?
#
# For each row of the [stored scan](https://github.com/Tihulu/400-Project-METU/blob/main/further/wave_packet.csv) I compare the simulation with its own bandwidth-matched solution. The edge diagnostic is the maximum population within 64 coordinate units of either periodic boundary. I also inspect the final population near the barrier. Large values flag possible problems. Neither diagnostic bounds the error.
#
# $$
# \epsilon=\left|p_{\rm right}-\bar\Gamma_\ell\right|,\qquad
# P_{\rm edge}=\max_\tau\sum_{|x_j|\ge L/2-64}|\psi_j(\tau)|^2,\quad
# P_{\rm center}=\sum_{|x_j|<32}|\psi_j(\tau_f)|^2 .
# $$
#
# Starting from `base`, `fine` halves the time step, `grid` halves the position spacing and `wide` doubles the box at fixed spacing. In `narrow` the initial position width doubles, so the momentum width halves. That run also increases the box, launch distance and duration, and uses the smaller step.

# %%
# Computation 08 · Compare the selected run to the stored convergence experiments.
runs = np.genfromtxt(root / "further" / "wave_packet.csv", delimiter=",",
                     names=True, dtype=None, encoding="utf-8")
# Match the same central frequency and angular momentum before varying numerical settings.
sample = runs[(runs["w"]==w0) & (runs["ell"]==ell)]
print("case       Δx     h     σₖ        P(right)     ε          edge       center")
for row in sample:
    # Compare each packet with its own bandwidth-weighted stationary reference.
    error = abs(row["transmitted"] - row["weighted"])
    print(f'{row["case"]:8s} {row["length"]/2**row["qubits"]:4.1f} {row["dt"]:5.2f}'
          f' {1/(2*row["sigma"]):8.5f}   {row["transmitted"]:.8f}   {error:.2e}'
          f'   {row["edge"]:.2e}   {row["center"]:.2e}')
# Require the current calculation to reproduce the archived fine run.
fine = sample[sample["case"]=="fine"][0]
np.testing.assert_allclose([right, average], [fine["transmitted"], fine["weighted"]],
                           rtol=0, atol=1e-10)
# A small absolute error can matter for rare transmission.
print("\nNarrow window")
print(" w₀    ℓ     P(right)      ⟨Γℓ⟩        ε / ⟨Γℓ⟩")
for row in runs[runs["case"]=="narrow"]:
    # Use relative error to expose failures hidden by a small transmission probability.
    relative = abs(row["transmitted"]/row["weighted"] - 1)
    print(f'{row["w"]:.2f}   {row["ell"]}    {row["transmitted"]:.5e}'
          f'   {row["weighted"]:.5e}   {relative:.3%}')

# %% [markdown]
# ## 9 · A second launch with Hawking weights
#
# I now use the temperature at infinity as an input. For one real massless scalar and no incoming thermal bath, the energy spectrum of the $\ell$ channel follows from [Harris and Kanti, Eqs. 2.5–2.8](https://arxiv.org/pdf/hep-ph/0309054#page=6) with no extra dimensions. I include all $2\ell+1$ angular states. For an outgoing component $k=M\omega>0$,
#
# $$
# T_H=\frac{1}{8\pi M},\quad B(k)=\frac{k}{e^{8\pi k}-1},\qquad
# \mathcal P_\ell(k)=M\frac{d^2E_\ell}{dt\,d\omega}
# =\frac{2\ell+1}{2\pi}B(k)\Gamma_\ell(k).
# $$
#
# In the first run I obtained an average of $\Gamma_\ell$. Multiplying two separate averages would lose the correlation between frequency, thermal weight and transmission. Instead I reshape the **incident amplitudes** in momentum space so that each probability carries its own factor $B(k)$. I keep only positive $k$ and normalize with $A$.
#
# $$
# A=\sum_{k_m>0}|\widetilde\psi_m|^2B(k_m),\qquad
# \widetilde\psi_m^{\,B}=\sqrt{\frac{B(k_m)}{A}}\,\widetilde\psi_m\quad(k_m>0).
# $$
#
# $$
# \left\langle \mathcal P_\ell\right\rangle_{p}
# \simeq \frac{2\ell+1}{2\pi}\, A\,p_{\rm right}^{B}
# \simeq \frac{2\ell+1}{2\pi}\sum_a p_a B(k_a)\Gamma_\ell(k_a).
# $$
#
# This is a **window average** of the scaled spectrum under the normalized momentum distribution of the original packet. It is different from both the monochromatic value and the total radiated power. I compute the new initial state classically. The square-root weighting is part of state preparation and cannot simply be applied as a unitary phase gate.

# %%
# Computation 09 · Prepare a second incident packet with the energy and Bose factors in its amplitudes.
def thermal_weight(momentum):
    weights_k = np.zeros_like(momentum, dtype=float)
    # Restrict the source weights to positive outgoing momenta.
    outgoing = momentum > 0
    z = momentum[outgoing]
    weights_k[outgoing] = z / np.expm1(8*np.pi*z)
    return weights_k

# Prepare the new incident state. No transmission data enter this step.
weighted = np.sqrt(thermal_weight(k)) * np.fft.fft(psi, norm="ortho")
# Restore this lost norm after measuring the transmitted fraction of the normalized input.
A = np.vdot(weighted, weighted).real
incident = np.fft.ifft(weighted / np.sqrt(A), norm="ortho")
# Use the implementation from the study module for the second propagation.
out = wp.evolve(incident, half, kinetic, steps)
p_B = np.sum(abs(out[x >= 0])**2)
factor = (2*ell+1)/(2*np.pi)
packet_power = factor * A * p_B

# Only now compare against the separate ODE solver.
# Average the product of thermal weight and transmission at the quadrature nodes.
ref_power = factor * weights @ (thermal_weight(ks_ref)*gamma)
central = factor * w0/np.expm1(8*np.pi*w0) * plane
print(f"A = {A:.9f}    P_B(right) = {p_B:.9f}")
print(f"At w₀             {central:.9e}")
print(f"ODE window mean   {ref_power:.9e}")
print(f"Packet estimate   {packet_power:.9e}")
print(f"Relative error    {abs(packet_power/ref_power-1):.3e}")
assert abs(packet_power/ref_power-1) < 1e-5

# %% [markdown]
# ## What I take from this run
#
# For the s wave at $w_0=0.12$, about **48.1%** of the original packet passes through. Halving the time step reduces the discrepancy with the bandwidth-matched reference by roughly a factor of four. Doubling the initial position width moves the transmission closer to the monochromatic result. The $\ell=2$ channel at the same frequency is a useful stress test because its transmission is tiny. 
#
# The weighted run gives $4.62443\times10^{-4}$ for the s-wave window average. The independent solver gives $4.62446\times10^{-4}$. Both use the same temperature law. I have modelled propagation through the exterior potential and supplied the incident spectrum. No particle creation, information loss or black hole evaporation dynamics were simulated.
#
# In the seeded batch I counted 3,830 transmissions out of 8,192, about 2.5 standard errors below the ideal mean. The one-bit readout is convenient. Preparing the state and repeating thousands of steps are expensive. Even an ideal 8,192-shot readout has far more uncertainty than the integration error in the example. For a single frequency I would use the classical stationary equation. The quantum circuit is a way to study the propagation and its resource costs. I found no evidence for a computational speedup.
#
# [Back to the thermal VQE calculation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) · [Run the other notebooks](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md)

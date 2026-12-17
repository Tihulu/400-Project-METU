# %% [markdown]
# # From a spherical shell to the gamma-ray sky
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](extended.ipynb) · [Python source](extended.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany  
# This study builds on my 2022 graduation project.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/lab/extended.tr.ipynb) · [Interactive experiment](https://tihulu.github.io/400-Project-METU/lab/#resolution)
#
# I ask two questions. How accurately can a finite register resolve the lowest energy in a curved box? How much of a thermal field can a second register represent before I compare the photon model with observations?
#
# Start in the extracted project and use the walkthrough environment. I run selected circuits here and load the complete radius and frequency sweeps from lab/data. Every measurement is a local simulation with ideal gates. Change the settings in the first cell and run all cells.
#
# $$N=2^q,\quad x=R_{\rm in}/M,\quad D=2^{q_{\rm pair}/2},\quad w=M\omega.$$

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "lab").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "lab"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Use English labels for all plotted results.
TR = False
from pathlib import Path
import sys, csv
import numpy as np
from matplotlib import pyplot as plt
import qiskit, qiskit_aer
from qiskit.quantum_info import Statevector

# Import the experiment and the separate semiclassical field model from the same checkout.
root = next(
    p for p in (Path.cwd(), *Path.cwd().parents) if (p / "lab/shell_study.py").is_file()
)
sys.path.insert(0, str(root))
from lab import experiment as base, shell_study as sh, figures as figs, radiation as rad
from further import pair_vqe, sky, horizon_qft

# method = 'two', 'roto', 'slsqp', 'cobyla', 'aer'  · repeat = 0…7
# mass/1e12 = 1, 1.5, 2, 3, 5  · zmax = 1, 3, 5  · shots = 256, 1024, 4096
q, x, method, repeat = 4, 2.2, "roto", 0  # q = 3..8, x = 2.2..10 by 0.2
tq, w, shots = 6, 0.10, 4096  # tq = 4, 6, 8 · w = 0.02..0.60
mass, zmax, fraction = 2e12, 5, 1.0e-7  # kg
# Limit the controls to settings for which complete archived sweeps exist.
assert q in sh.Q and method in sh.METHODS and repeat in range(8)
assert tq in (4, 6, 8) and shots in rad.BUDGETS and np.isclose(rad.FREQ, w).any()
assert mass / 1e12 in rad.MASSES and zmax in rad.DEPTHS and 0 < fraction <= 1
# Each computational basis vector represents one interior point.
N = 2**q
# Save the shell index for seeded replay and matching the archived row.
i = next(j for j, value in enumerate(sh.X) if np.isclose(value, x, rtol=0, atol=1e-12))
x = sh.X[i]
print("Qiskit", qiskit.__version__, "Aer", qiskit_aer.__version__, "N =", N)

# %% [markdown]
# ## 1 · What is in the box?
#
# I impose two Dirichlet walls outside the horizon and use a static spatial slice. The spinless particle has mass 1 in units with G = c = ℏ = 1. I keep M = 5 and proper width L = 20 fixed. The s wave has Φ = u(s)Y₀₀/R(s). The curvature term comes from R″/R. This is a spatial kinetic spectrum. The energy of a supported particle at infinity has a different meaning.
#
# $$\frac{dR}{ds}=\sqrt{1-2M/R},\quad R(0)=Mx,\qquad
# H_\Sigma u=\frac{1}{2m}\left(-\frac{d^2u}{ds^2}+\frac{M}{R(s)^3}u\right),\quad u(0)=u(L)=0.$$
# $$h=L/(N+1),\qquad H_{jj}=\frac{1}{mh^2}+\frac{M}{2mR_j^3},\quad H_{j,j+1}=-\frac{1}{2mh^2}.$$

# %%
# Compute the areal radii on a uniform proper-distance grid.
s, R, outer = base.geometry(x, N)
# Construct the radial three-point stencil explicitly. The walls are excluded.
h = base.L / (N + 1)
off = np.eye(N, k=1)
H = (2 * np.eye(N) - off - off.T) / (2 * base.MASS * h * h)
H += np.diag(base.M / (2 * base.MASS * R**3))
np.testing.assert_allclose(H, base.matrix(x, N), atol=2e-14)
# Solve the tridiagonal eigenproblem twice to see how much the resolution matters.
E = base.lowest(x, N)
fine = base.lowest(x, 2048)
# Independently check the tridiagonal ground energy against dense diagonalization.
np.testing.assert_allclose(E, np.linalg.eigvalsh(H)[0], atol=2e-12, rtol=0)
print("R in / out", x * base.M, outer, "  E_N", E, " E_2048", fine)
print(H[:4, :4])

# %% [markdown]
# ## 2 · Prepare the trial state
#
# The binary integer of the register is the site index minus one. The lowest two bits first hold the amplitudes of four sine modes. The full sine transform maps them onto the N sites. I can check the compressed cost directly against the full matrix. The dense transform is convenient for small simulations and has a substantial hardware cost.
#
# $$S_{jk}=\sqrt{\frac{2}{N+1}}\sin\frac{jk\pi}{N+1},\qquad
# \lambda_k=\frac{2}{mh^2}\sin^2\frac{k\pi}{2(N+1)},\qquad
# H_4=\mathrm{diag}(\lambda_1,\ldots,\lambda_4)+S_4^TV S_4.$$
# $$c=R_y^{(0)}(\gamma)R_y^{(1)}(\beta)\mathrm{CX}_{0,1}R_y^{(0)}(\alpha)|00\rangle,\qquad
# E(\theta)=c^\dagger H_4c.$$

# %%
# Extract the four lowest flat-box modes and the diagonal curvature correction.
j = np.arange(1, N + 1)
k = np.arange(1, 5)
# The columns of the discrete sine transform are flat-box eigenfunctions.
S = np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, k) / (N + 1))
V = base.M / (2 * base.MASS * R**3)
T = 2 * np.sin(np.pi * k / (2 * (N + 1))) ** 2 / (base.MASS * h * h)
H4 = np.diag(T) + S.T @ (V[:, None] * S)
np.testing.assert_allclose(H4, sh.model(x, q)[3], atol=2e-14)
# Project the full-grid Hamiltonian directly to verify the cheaper construction.
np.testing.assert_allclose(S.T @ H @ S, H4, rtol=0, atol=1.0e-13)
# Use fixed example angles here. Training begins below.
print(sh.prepare([0.1, 0.2, 0.3], q).draw("text", fold=90))
print("Flat grid", T[0], "  curvature shift", E - T[0])
print("Ritz (2,4)", *[np.linalg.eigvalsh(H4[:k, :k])[0] for k in (2, 4)])

# %% [markdown]
# ## 3 · Retrain and check the optimizer
#
# I start in the first sine mode, with no reference eigenvector. The two-mode fit changes γ only. Four-mode Rotosolve updates γ, β, α for three sweeps. SLSQP uses both parameter shifts for every derivative. COBYLA builds local linear approximations. The fourth four-mode fit uses one finite-shot sweep in Aer. It uses nine position batches, with known analytic kinetic energy. The budgets differ.
#
# $$E(\delta)=C+A\cos\delta+B\sin\delta,\quad \delta_*=\operatorname{atan2}(-B,-A),\quad E_\theta-E_N=(E_\theta-E_p)+(E_p-E_N).$$

# %%
# Compare exact-cost optimizers at identical radius, mesh and initialization.
fitted = {}
for key in sh.METHODS[:-1]:
    angle, calls, ok = sh.ideal_fit(H4, key)
    assert ok
    fitted[key] = angle
    # Score the fitted state against the original full-space Hamiltonian.
    psi = Statevector.from_instruction(sh.prepare(angle, q)).data
    energy = float(np.vdot(psi, H @ psi).real)
    print(f"{key:9s} {calls:3d} calls    E = {energy:.12f}    gap = {energy - E:.3e}")
# Recreate the recorded base seed so probe histograms can be replayed.
seed = sh.BASE + q * 100000 + i * 1000
# Keep one parameter vector per repeat. Sweep the modes in the production order.
trained = np.zeros((sh.REPS, 3))
batches = []
for step, axis in enumerate((2, 1, 0)):
    # A single Ry per parameter gives a sinusoidal cost along this coordinate.
    delta = (np.pi / 2) * np.eye(3)[axis]
    probes = np.stack([trained, trained + delta, trained - delta], axis=1).reshape(-1, 3)
    # Draw real simulator histograms. Keep the known mode kinetic energy analytic.
    counts = sh.measure(probes, q, seed + 100 * step)
    kinetic = np.array([sh.amplitudes(t) ** 2 @ T for t in probes])
    e0, ep, em = (kinetic + counts @ V / sh.SHOTS).reshape(-1, 3).T
    # The two Fourier coefficients determine the minimum relative to this angle.
    cosine, sine = e0 - (ep + em) / 2, (ep - em) / 2
    trained[:, axis] += np.where((cosine == 0) & (sine == 0), 0, np.arctan2(-sine, -cosine))
    batches.append(counts.reshape(sh.REPS, 3, N))
train_counts = np.concatenate(batches, axis=1)
# Use the production routine as a cross-check only after fitting on counts.
reference_angles, reference_counts = sh.train(V, T, q, seed)
np.testing.assert_array_equal(train_counts, reference_counts)
np.testing.assert_allclose(trained, reference_angles, atol=1.0e-12)
# Pick one repeat only for the demonstration. Keep every repeat in the scan.
fitted["aer"] = trained[repeat]
print("Aer · 9 × 1024, θ =", fitted["aer"])
assert (train_counts.sum(axis=-1) == 1024).all()

# %% [markdown]
# ## 4 · Read two bases in Qiskit Aer
#
# A site count gives V. For the kinetic part I can use the known amplitudes, or repeat preparation and measure the mode before the sine transform. I use independent seeds for the two circuits. A finite sample can lie below the matrix minimum even when the exact state expectation obeys the variational bound.
#
# $$\widehat E=\frac1{1024}\sum_{k=1}^4n_k\lambda_k+\frac1{1024}\sum_{j=1}^N n_j V_j,\quad \widehat E_{\rm hybrid}=c^\dagger T c+\widehat V.$$

# %%
# Both readouts use the same fitted parameters.
angle = fitted[method]
# Sample position after the sine transform and mode index before it, using separate seeds.
site = sh.measure([angle], q, 172309, True)[0]
mode = sh.measure([angle], q, 172311, False)[0]
psi = Statevector.from_instruction(sh.prepare(angle, q)).data
print("k = 1…4", mode, "   site shots", site.sum())
print("Exact grid", E, "  state mean", np.vdot(psi, H @ psi).real)
# Compare analytic kinetic energy with a second estimator that also samples it.
print("T + Vhat", sh.amplitudes(angle) ** 2 @ T + site @ V / 1024)
print("That + Vhat", (mode @ T + site @ V) / 1024)
figs.style()
fig, ax = plt.subplots(figsize=(9, 3.8), layout="constrained")
# One ideal-gate Aer readout fluctuates about the statevector probabilities.
ax.bar(s, site / 1024, width=0.86 * 20 / (N + 1), color=figs.TEAL, label="Aer · 1024")
ax.plot(s, abs(psi) ** 2, color=figs.ORANGE, label="|ψ|²")
ax.set(title=f"Qiskit Aer · {method} · q = {q} · R/M = {x} · 1024", xlabel="s", ylabel="P(j)")
ax.legend()
plt.show()

# %% [markdown]
# ## 5 · Separate resolution and optimizer error
#
# These plots use the whole scan. Each point compares a circuit with the matrix on its own grid. The fine grid is a convergence check. Vary x and q in cell 1 and rerun. Panel 02 compares all six widths at your radius.
#
# $$\epsilon_{\rm grid}=|E_N-E_{2048}|,\qquad \epsilon_{\rm fit}=\langle H_N\rangle-E_N.$$

# %%
# Read every radius from the archived shell scan. Each width uses its own kinetic spectrum.
figs.pair(0, TR, q, i, tq, shots, method, mass, zmax, fraction)
plt.show()
# Take all eight repeats of the selected radius for each register size.
for width in sh.Q:
    d = figs.curves(width, method)
    print(
        width,
        "qubits  E_grid = %.11f   E_state = %.11f   Aer mean = %.11f"
        % (d["exact"][i, 0], d["fit"][i].mean(), d["hybrid"][i].mean()),
    )

# %% [markdown]
# ## 6 · When is extra work useful?
#
# For four modes all three ideal optimizers find effectively the same projected minimum. I compare calls instead of ranking differences at machine precision. Panel 04 uses independent Aer readouts after the deterministic four-mode Rotosolve fit. Rare excited modes may be missing in a small batch.
#
# $$\mathrm{RMSE}=\sqrt{\frac{1}{8}\sum_{b=1}^{8}(\widehat E_b-E_N)^2}.$$

# %%
# Compare the optimizer error with the final measurement error.
figs.pair(2, TR, q, i, tq, shots, method, mass, zmax, fraction)
plt.show()
for key in sh.METHODS:
    d = figs.curves(q, key)
    # The ideal expectation tests the fitted state without final readout noise.
    gap = d["fit"][i].mean() - E
    # Compute the total readout RMSE against the full grid of this width.
    err = np.sqrt(np.mean((d["hybrid"][i] - E) ** 2))
    print("%8s    gap %.3e   RMSE %.3e" % (key, gap, err))

# %% [markdown]
# ## 7 · A new observable at the horizon
#
# The shell has no mechanism to produce radiation. In a separate field calculation I use the near-horizon logarithmic ray map, a decaying window, an inverse QFT and an extrapolation of the ratio of negative to positive Fourier powers. The inverse temperature follows from the intercept. I compare with the semiclassical value. This check reads amplitudes from a simulator.
#
# $$g(x)=\Theta(x)e^{-x}x^{4iw},\qquad MT_{\rm fit}=-w/\log\mathcal R,\qquad MT_H=1/(8\pi).$$

# %%
# Refine a separate Fourier grid at fixed w. The shell eigenvalue never enters this calculation.
for bits in (10, 12, 14):
    # The production calculation fits a temperature from positive and negative frequency bins.
    fit = horizon_qft.estimate(0.12, bits)
    # Integrate x^(iω/κ) within each cell before applying the midpoint envelope.
    edges = np.linspace(0, 20, 2**bits + 1)
    exponent = 1 + 1j * 0.12 / 0.25
    rays = np.diff(edges**exponent) / exponent * np.exp(-(edges[:-1] + edges[1:]) / 2)
    rays /= np.linalg.norm(rays)
    # The inverse QFT circuit uses the same sign as the classical FFT here.
    amps = np.fft.fft(rays, norm="ortho")
    idx = np.arange(12, 65)
    nu = 2 * np.pi * idx / 20
    # Use a free intercept to infer the temperature scale from the two tails.
    y = np.log(abs(amps[-idx]) ** 2 / abs(amps[idx]) ** 2)
    design = np.column_stack((np.ones_like(nu), 1 / nu, 1 / nu**3))
    intercept = np.linalg.lstsq(design, y, rcond=None)[0][0]
    np.testing.assert_allclose(-0.12 / intercept, fit["MT"], rtol=1.0e-9)
    print(
        "QFT",
        bits,
        "qubits, w=.12    MT = %.9f   relative error = %.4g"
        % (fit["MT"], abs(fit["MT"] * 8 * np.pi - 1)),
    )

# %% [markdown]
# ## 8 · Prepare a thermal mode
#
# Here I supply the semiclassical temperature. Each pair represents one binary digit of n. A single Rotosolve sweep minimizes the sum of pair projectors. Reading the outgoing register estimates the occupation. D is the number of retained levels. The auxiliary register is a purification. This calculation does not determine the fate of information in evaporation.
#
# $$t_j=e^{-4\pi w2^j},\quad |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\quad C=\sum_j (I-|\phi_j\rangle\langle\phi_j|).$$
# $$p_n\propto e^{-8\pi wn},\quad 0\le n<D,\qquad \bar n_\infty=(e^{8\pi w}-1)^{-1}.$$

# %%
# For this separate experiment the Hamiltonian already encodes the Hawking temperature.
from qiskit import ClassicalRegister

b = tq // 2
# Fit one real rotation for each pair with exact simulated expectations.
angles, history = pair_vqe.optimize(pair_vqe.parent(w, b))
pair = pair_vqe.circuit(angles)
# Measure the exterior copy only. Its bits form a binary occupation number.
pair.add_register(ClassicalRegister(b, "outside"))
pair.measure(range(b), range(b))
# A seeded Aer job samples a new histogram after training.
counts = sh.BACKEND.run(pair, shots=shots, seed_simulator=9905).result().get_counts()
print("Rotosolve", tq, "qubits · angles", angles, "final cost", history[-1])
print("Bose", 1 / np.expm1(8 * np.pi * w), "finite", pair_vqe.finite_mean(w, b))
print("Aer", sum(int(k, 2) * v for k, v in counts.items()) / shots, counts)
# Raise the truncated single-shot vacuum probability to the number of shots.
print(
    "P(all zero)", ((1 - np.exp(-8 * np.pi * w)) / (1 - np.exp(-8 * np.pi * w * 2**b))) ** shots
)

# %% [markdown]
# ## 9 · From a mode to a photon band
#
# First I use the scalar transmission for ℓ = 0, 1, 2. For the sky I switch to spin-one transmission with both photon polarizations. Only the occupation law is shared. The left panel shows dimensionless scalar power. The right uses 2 × 10¹² kg, f = 10⁻⁷ and z ≤ 5. The next cell lets me change the population.
#
# $$P_0(w)=\frac{w}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_{\ell,0}\bar n,\quad Q_\gamma(E)=\frac{\sum_{\ell=1}^{15}(2\ell+1)\Gamma_{\ell,1}}{\pi\hbar}\bar n.$$

# %%
# Use the fixed frequency grid and the stored finite-register measurements.
figs.pair(4, TR, q, i, tq, shots, method, mass, zmax, fraction)
plt.show()
# At low w the geometric distribution has a long tail, so the bit cutoff matters.
for b in (2, 3, 4):
    print(2 * b, "qubits, w=0.02  finite", pair_vqe.finite_mean(0.02, b))
print("Bose w=0.02", 1 / np.expm1(0.16 * np.pi))

# %% [markdown]
# ## 10 · What did EGRET measure?
#
# I use the diffuse residual after Galactic foreground modelling, integrated in ten observed bands. This can include many source classes. I model primary photons from one mass at constant abundance with transparent propagation. The full integral is distinct from the circuit window, 0.02 ≤ w ≤ 0.60. Within it I linearly interpolate the ratio to the Bose curve. A zero with no overlap means no prediction. The table shows the average of 16 Aer spectra.
#
# $$I_i=\frac{cf\rho_{\rm DM}}{4\pi M}\int_{E_i}^{E_{i+1}}dE\int_0^{z_{\max}}\frac{Q_\gamma((1+z)E)}{H(z)}\,dz,\quad \sigma_i^2=\sigma_{i,\rm stat}^2+(s_i I_{i,\rm obs})^2.$$

# %%
# Select one mass, integration depth, register and shot budget from the archived predictions.
obs = sky.observations()
bands = [
    r
    for r in figs.read("data/bands.csv")
    if float(r["mass"]) == mass
    and int(r["z"]) == zmax
    and int(r["q"]) == tq
    and int(r["shots"]) == shots
]
print("T = %.5g K" % sky.temperature(mass), "   photons cm⁻² s⁻¹ sr⁻¹")
print(
    "Rotosolve · q =", tq, "· 16 ×", shots, "· M =", mass, "kg · f =", fraction, "· z ≤", zmax
)
print("MeV         EGRET       sigma       model       window      VQE         Aer")
# Read the measured flux and the model in the same energy bin.
assert len(obs) == len(bands)
for o, r in zip(obs, bands):
    assert (o["lo"], o["hi"]) == (float(r["lo"]), float(r["hi"]))
    # Combine independent statistical and fractional systematic scales in quadrature.
    sigma = np.hypot(o["stat"], o["observed"] * o["sys_frac"])
    # The predicted intensity scales linearly with the assumed population fraction.
    values = [float(r[k]) * fraction / rad.FRAC for k in ("full", "window", "ideal", "sampled")]
    print(
        ("%g–%g" % (o["lo"], o["hi"])).ljust(12),
        *["%.3e" % v for v in [o["observed"], sigma, *values]],
    )
# Set the overall normalization using the first bin, then test the second bin without refitting.
a, b = [float(r["full"]) * fraction / rad.FRAC for r in bands[:2]]
print("30–50 MeV / EGRET", a / obs[0]["observed"])
print("f to match 30–50 MeV", fraction * obs[0]["observed"] / a)
print("50–70 MeV / EGRET after matching", b / a * obs[0]["observed"] / obs[1]["observed"])

# %% [markdown]
# ## 11 · Which observations work at stellar masses?
#
# At ten solar masses the photon number spectrum peaks near 737 Hz, far below the gamma-ray bands. I keep my choice of qubits and optimizer and scale the entire cavity with the black hole. I give the neutral, spinless particle the electron mass. My original units have $M=5$ and $m=1$. For a nonrotating black hole I use
#
# $$
# r_g=GM/c^2,\quad L=4r_g,\quad E_{\mathrm{shell}}=25 E_{\mathrm{run}}\frac{\hbar^2}{m_e r_g^2},\qquad
# \nu_*=\frac{0.228\,c^3}{2\pi GM},\qquad
# \nu_p=\frac{1}{2\pi}\sqrt{\frac{n_e e^2}{\varepsilon_0 m_e}}.
# $$
#
# The dimensionless peak 0.228 comes from the [photon transmission grid](https://github.com/Tihulu/400-Project-METU/blob/main/further/photon_barrier.csv) for equal frequency bins. I use a cold, unmagnetized plasma at $0.08\,\mathrm{cm}^{-3}$ as an example based on [Voyager 1's surroundings](https://space.physics.uiowa.edu/~dag/publications/2013_InSituObservationsOfInterstellarPlasmaWaveVoyager1_SCIENCE.pdf). The actual path to each source is unknown. I rescale the mean of the same eight Aer readouts for each mass.

# %%
# Use the stellar source mass to set the length unit of the geometrically similar shell.
from scipy.constants import c, hbar, m_e, electron_volt
from further import stellar
from lab.scale import GM_SUN

saved = figs.curves(q, method)
# Average repeats separately at each stage. Only the last one includes the final readout.
grid, state, readout = [saved[k][i].mean() for k in ("exact", "fit", "hybrid")]
np.testing.assert_allclose(grid, base.lowest(x, 2**q), rtol=1e-10)
print("q =", q, "  R_in / r_g =", x, "  ", method, " · 8 × 1024")
print("M / M☉       grid (eV)    state (eV)      Aer (eV)      peak (Hz)    plasma (Hz)")
for solar_mass in (10, 21.2, 32.7, 4297000):
    rg = GM_SUN * solar_mass / c**2
    # With source mass M=5 in code units, the physical length per grid unit is r_g/5.
    unit = 25 * hbar**2 / (m_e * rg**2 * electron_volt)
    # The field peak follows a different mass scaling. Compare it to a local plasma frequency.
    prediction = stellar.case(solar_mass, ne=0.08)
    print(
        f"{solar_mass:<9g} {grid * unit:12.6e}  {state * unit:12.6e}  {readout * unit:12.6e}"
        f"  {prediction['peak_Hz']:13.6g}  {prediction['plasma_Hz']:13.6g}"
    )

# %% [markdown]
# Doubling the mass quarters the cavity energy and halves the photon peak frequency. All four peaks fall below the example plasma cutoff. I can check the orbit against [four radial velocities of Gaia BH3’s companion](https://github.com/Tihulu/400-Project-METU/blob/main/further/observatory/gaia.csv) and light bending against the Sgr A* image. Neither observation measures the energy level of a confined particle or Hawking photons. [Work through the observations and the six-qubit peak experiment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/stellar.ipynb) · [Change the mass](https://tihulu.github.io/400-Project-METU/lab/#observations)

# %% [markdown]
# ## Discussion
#
# ### How much energy comes from confinement?
#
# To understand why the energy stayed above zero as I moved the shell outward, I solved the same box in flat space. I kept its proper width at $L=20$. Even in flat space, a wave that vanishes at both walls has a nonzero minimum kinetic energy. I used the same grid in both calculations.
#
# $$h=\frac{L}{N+1},\qquad E^{\rm flat}_N=\frac{2}{mh^2}\sin^2\!\left(\frac{\pi}{2(N+1)}\right),\qquad
# \Delta E_N=E_N-E^{\rm flat}_N.$$
#
# | 8 qubits, 256 sites | $R_{\rm in}/M=2.2$ | $R_{\rm in}/M=10$ | Decrease |
# |---|---:|---:|---:|
# | Shell ground energy | 0.0130380469 | 0.0123492286 | 5.28% |
# | Flat-box ground energy | 0.0123368519 | 0.0123368519 | 0% |
# | Difference between the two minima | 0.0007011950 | 0.0000123767 | 98.23% |
#
# The percentages have different denominators. I divide by the initial total energy in the first row and by the initial excess over the flat box in the last. The difference between the two minima includes the response of the wavefunction. It need not equal the expectation of the potential in either state.
#
# Moving the inner wall outward increases $R$ at every fixed proper distance from that wall. The term $M/(2mR^3)$ decreases at every site and the kinetic matrix stays fixed. Every trial state therefore has a lower energy, so the minimum must fall as well. The exact ground energy decreased in all 39 successive steps on each of the six grids.
#
# ### Can the measurements resolve the improvement in VQE?
#
# At an inner radius of $2.2M$ on eight qubits, four-mode Rotosolve reached a state energy $5.39\times10^{-10}$ above the grid minimum. With two modes the gap was $4.55\times10^{-8}$. That is an 84-fold reduction. At the same radius the 256-site and 2,048-site minima differed by $1.51\times10^{-7}$. I use the finer grid as a numerical reference.
#
# For eight Aer repeats, each combining analytic kinetic energy with 1,024 position measurements, the sample standard deviation was $8.09\times10^{-6}$. Three estimates fell below the grid minimum. The variational bound applies to the exact expectation of the prepared state. A finite sample can fluctuate in either direction. At this measurement budget, the readouts alone cannot resolve the 84-fold improvement seen in the statevector.
#
# All three ideal optimizers reached the four-mode minimum. The median number of energy evaluations was 27 for Rotosolve, 31 for parameter-shift SLSQP and 91 for COBYLA. Rotosolve used the fewest calls by this measure. The four-mode matrix is inexpensive to solve classically. I would need to account for the gate cost of the sine transform and hardware noise before making any claim about quantum speedup.
#
# ### What did the radiation and telescope tests measure?
#
# The shell calculation gave the spatial ground energy of one particle. In a separate field calculation I supplied the Hawking temperature and measured the occupation of a mode. At $w=M\omega=0.02$ the thermal mean is 1.531. The finite register gives 0.913 with four qubits and 1.526 with eight. More levels help at this end of the spectrum.
#
# At high frequency even a single quantum is rare. For $a=e^{-8\pi w}$ and $D=2^{q/2}$, the probability of observing only the vacuum in all 16 independent repeats of $S$ shots is
#
# $$P_{\rm vac}=\left(\frac{1-a}{1-a^D}\right)^{16S}.$$
#
# At $w=0.60$, $q=8$ and $S=4096$ this probability is 98.17%. The observed string of zeros is entirely plausible for a positive mean occupation.
#
# For the full photon integral I chose $M=2\times10^{12}$ kg, $z_{\max}=5$ and $f=10^{-7}$. The model accounts for 2.02% of the [EGRET residual in the 30–50 MeV band](https://arxiv.org/pdf/astro-ph/0405441#page=4). After matching that band by adjusting the abundance, the model supplies only 5.24% of the 50–70 MeV band. Both bands scale with the same $f$, so the second comparison tests the spectral shape. Other sources contribute to the residual. I omit mass evolution, secondary photons and the Galactic halo. This comparison cannot establish a detection or an abundance bound.

# %% [markdown]
# ### Check against the recorded data
#
# This cell reproduces the fixed example above. Each curve on the left uses its own initial value. The right panel shows eight repeats with eight qubits, four modes, analytic kinetic energy and measured position.
#
# $$\delta X(x)=100\,\left[\frac{X(x)}{X(2.2)}-1\right],\quad X\in\{E_N,\Delta E_N\},\qquad \mathcal R=\frac{I_2/I_1}{I_2^{\rm EGRET}/I_1^{\rm EGRET}}.$$

# %%
# Revisit the fixed published example independently of the interactive parameters above.
TR = False
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
import csv

root = next(
    p for p in (Path.cwd(), *Path.cwd().parents) if (p / "lab/data/shell8.csv").is_file()
)


def table(path):
    with (root / path).open(encoding="utf-8") as file:
        return list(csv.DictReader(file))


# Group 40 locations and eight repeats at every grid resolution.
for bits in range(3, 9):
    rec = [r for r in table(f"lab/data/shell{bits}.csv") if r["method"] == "roto"]

    def column(name):
        return np.array([float(r[name]) for r in rec]).reshape(40, 8)

    x_scan, e_grid, e_flat = (column(k)[:, 0] for k in ("x", "exact", "flat"))
    h_step = 20 / (2**bits + 1)
    np.testing.assert_allclose(
        e_flat, 2 * np.sin(np.pi / (2 * (2**bits + 1))) ** 2 / h_step**2, atol=1e-14, rtol=0
    )
    # Compare the curved and flat problems using identical boundary spacing.
    excess = e_grid - e_flat
    assert np.all(np.diff(e_grid) < 0) and np.all(excess > 0)
    print(
        f"q={bits} · 39/39 ↓ · E {100 * (e_grid[-1] / e_grid[0] - 1):.4f}% · ΔE {100 * (excess[-1] / excess[0] - 1):.4f}%"
    )

# q = 8, x = 2.2, Rotosolve, four modes, analytic T
fit_gap = column("fit")[0, 0] - e_grid[0]
values = column("hybrid")[0]
print(
    "E_VQE − E_N", fit_gap, " SD", values.std(ddof=1), " < E_N", sum(values < e_grid[0]), "/ 8"
)
# This vacuum check uses 16 levels and combines 16 independent 4096-shot batches.
a_hi = np.exp(-8 * np.pi * 0.60)
p_vac = ((1 - a_hi) / (1 - a_hi**16)) ** (16 * 4096)
print(f"P(vacuum only) = {100 * p_vac:.3f}%")
# For this illustration the table uses the fiducial population fraction.
photon = [
    r
    for r in table("lab/data/bands.csv")
    if float(r["mass"]) == 2e12 and r["z"] == "5" and r["q"] == "6" and r["shots"] == "4096"
]
observed = table("further/egret.csv")
ratios = [float(r["full"]) / float(o["observed"]) for r, o in zip(photon, observed)]
print(
    f"I / EGRET = {100 * ratios[0]:.3f}% · 50–70 MeV after matching = {100 * ratios[1] / ratios[0]:.3f}%"
)

# Keep the radius trend separate from fluctuations of repeated measurements.
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
axes[0].plot(x_scan, 100 * (e_grid / e_grid[0] - 1), color="#23568B", label="E")
axes[0].plot(x_scan, 100 * (excess / excess[0] - 1), color="#A94713", label="ΔE")
axes[0].set(
    title="Izgara minimumu · 8 kübit" if TR else "Grid minimum · 8 qubits",
    xlabel=r"$R_{\rm in}/M$",
    ylabel="Değişim (%)" if TR else "Change (%)",
)
axes[0].legend()
axes[1].axhline(0, color="#23568B", label="Eₙ")
axes[1].scatter(
    np.arange(1, 9), 1e6 * (values - e_grid[0]), color="#007865", label="Aer · 1 024"
)
axes[1].set(
    title="Rotosolve · q = 8 · R/M = 2.2",
    xticks=range(1, 9),
    xlabel="Tekrar" if TR else "Repeat",
    ylabel=r"$10^6(\hat E-E_N)$",
)
axes[1].legend(loc="best")
for ax in axes:
    ax.grid(axis="y", alpha=0.2)
plt.show()

# %% [markdown]
# ## Conclusion
#
# As I move a shell of fixed proper width away from the black hole, the particle’s ground energy approaches the flat-box value. Confinement accounts for most of the energy in the eight-qubit scan. Subtracting the flat box at the same width makes the dependence on geometry easier to see.
#
# Four sine modes described the ground energy accurately for this system. My next test would fix a target energy error and compare the measurement and gate costs of VQE with the cost of directly solving the classical tridiagonal matrix.
#
# The thermal circuit exposed two different limits, finite occupation levels at low frequency and rare counts at high frequency. A single population fraction could not reproduce both of the first two observed bands. This calculation leaves the question of information loss open because it does not track the evaporation history or correlations across emitted modes.
#
# **Read further**
#
# [Geometry](https://github.com/Tihulu/400-Project-METU/blob/main/further/hamiltonian.md) · [Rotosolve](https://arxiv.org/abs/1905.09692) · [Ray map](https://arxiv.org/abs/gr-qc/0010055) · [Transmission](https://arxiv.org/abs/hep-ph/0309054) · [Population integral](https://arxiv.org/abs/1906.10113) · [Strong, Moskalenko & Reimer, Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4)

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# I repeated the thermal calculation at $w=0.12,0.228,0.60$. At fixed $w$, $\nu\propto1/M$ while $\langle n\rangle=(e^{8\pi w}-1)^{-1}$ stays fixed. At the photon peak 19 of 32 batches of 256 measurements returned only vacuum. The linked notebook compares all 384 six-qubit Aer batches with the three Rotosolve fits, then checks the radio band and two observed angular scales.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](modes.ipynb)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# Optimizing the circuit changes the estimate of occupation. The location of the photon number peak here comes from the spin-one transmission grid and the assumed Hawking law. I compare that frequency with individual source measurements.
#
# The $10\,M_\odot$ example is a reference mass. For a nearby mass scale I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at $9\,M_\odot$. The last column is a **frequency ratio** $\nu_{\rm obs}/\nu_*$.

# %%
# Use the recorded source-band catalogue and its mass-dependent photon peak.
from pathlib import Path
import sys

band_root = next(
    p for p in (Path.cwd(), *Path.cwd().parents) if (p / "further/source_bands.py").is_file()
)
if str(band_root) not in sys.path:
    sys.path.insert(0, str(band_root))
from further.source_bands import records, peak_hz as photon_peak_hz

band_rows = records()
# Select fixed observing epochs by ID so nearby frequencies remain distinct.
by_id = {r["id"]: r for r in band_rows}
print(f"10 solar masses   {photon_peak_hz(10):.3f} Hz   reference only")
print("System        Peak (Hz)   Band (GHz)       Fν (mJy)      νobs / ν*")
for band_id, name in [
    ("v404_486", "V404 Cyg"),
    ("cyg_221", "Cygnus X-1"),
    ("sgr_220", "Sgr A*"),
]:
    row = by_id[band_id]
    # The selected flux densities have symmetric quoted errors in Jy.
    assert row["kind"] == "density" and row["minus"] == row["plus"]
    # Convert both flux and its uncertainty to mJy. The final ratio compares frequencies.
    flux = f"{1000 * row['value']:.4g} ± {1000 * row['plus']:.3g}"
    print(
        f"{name:12} {row['peak_hz']:10.5g} {row['nu_hz'] / 1e9:11.4g} {flux:>17} {row['ratio']:13.3g}"
    )

# %% [markdown]
# At 221 GHz [Cygnus X-1](https://arxiv.org/pdf/astro-ph/9910184#page=2) was measured in 1998. For [Sgr A*](https://doi.org/10.3847/2041-8213/ac6675) I represent the April 2017 average over 213–229 GHz by 220 GHz. Its flux density was about **180 times** the Cygnus X-1 value. The frequencies and epochs differ. The measurements sample the source environments, far above the predicted peaks. None provides a Hawking flux measurement at the peak.
#
# **[All bands, plots and units](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/source-bands.ipynb)** · [Observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) · [V404 Cyg measurements](https://doi.org/10.1111/j.1365-2966.2009.15419.x)

# %% [markdown]
# ## 16b · What limits the shell calculation?
#
# Compare $|E_q-E_{2048}|$ with $|E_{\rm VQE}^{(4)}-E_q|$. Here $q$ is the number of grid qubits and the superscript counts sine modes. In the [grid scan](https://tihulu.github.io/400-Project-METU/lab/#shell-errors), moving from two to four modes at $R_{\rm in}/M=2.2$ and eight qubits reduces the ideal fit error by a factor of about 84. Each ideal four-mode fit counts once. The medians are 27 energy calls for Rotosolve, 31 for Shift-SLSQP and 91 for COBYLA. The [six-qubit thermal comparison](https://tihulu.github.io/400-Project-METU/lab/#thermal-fit) holds the total training shots fixed instead.
#
# [Run the five comparisons and export a plan](budget.ipynb)


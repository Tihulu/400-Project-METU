# %% [markdown]
# # The SU(2) lattice gap · Two coupled plaquettes
#
# How much energy is required to excite the vacuum as an open lattice grows? How does the answer change when we reduce the spacing? This walkthrough compares small-matrix simulations with the analytic arguments in the [15-page working draft](https://github.com/Tihulu/400-Project-METU/blob/main/2026/yang-mills-su2/SU2-Gap-Note.pdf). Start inside the extracted project or repository. We recompute the small examples and all rational interval checks, and read the larger spectral scans from the bundled tables.
#
# **Three scopes.** For $x=g_0^2\ge 23/4=5.75$ and the coefficient $\eta=1$, the draft derives $a\Delta_\Lambda\ge13x/18$ on all finite rectangular open boxes of the three-dimensional cubic lattice containing a square. Two fixed geometries admit separate comparisons for **every** $x>0$. The bounds are $a\Delta_\square\ge2$ for one isolated square and $a\Delta_2\ge27/16$ for two squares sharing a link. These estimates use the full tower of link spins. A positive mass gap in the continuum remains open.

# %%
# Locate the full study from a notebook, the standalone script or the paired catalogue.
from pathlib import Path
import os
import sys

start = Path(globals().get("__file__", ".")).resolve()
if start.is_file():
    start = start.parent
candidates = (p / sub for p in (start, *start.parents)
              for sub in (".", "2026/yang-mills-su2", "yang-mills-su2"))
source = next((p for p in candidates if (p / "refined.py").is_file()
               and (p / "one_loop" / "certificate.py").is_file()
               and (p / "two_loop" / "certify_pair.py").is_file()), None)
if source is None:
    raise FileNotFoundError("Extract the entire SU(2) project or open the complete repository.")
os.chdir(source)
for directory in (source / "one_loop", source):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
# End of local path setup.

# Limit numerical thread pools before importing NumPy and SciPy.
for var in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"]:
    os.environ[var] = "1"
from fractions import Fraction as Q
import csv
import numpy as np
import bound, boxes, refined
import certificate, cover
from cube_reference import cube
from vqe import cube_vqe as vq


def table(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


x = 1.0   # Bare coupling squared in the eta=1 convention
assert x > 0
print("Loaded project.  x =", x)

# %% [markdown]
# ## 1 · What is being diagonalized?
#
# Use $h=aH=xD/2-\sum_p \mathrm{Tr}_{1/2}(U_p)/x$ with $D=\sum_\ell j_\ell(j_\ell+1)$. The omitted constant shifts both energies equally. All vertices are singlets, including the boundary. The spectra and certificates use $\eta=1$. If a source uses $-\eta\sum_p\mathrm{Tr}_{1/2}(U_p)/x$, rescale by $h_\eta(x)=\sqrt\eta\,h_1(x/\sqrt\eta)$.
#
# For one square at $J=1/2$ there are only two states. A loop of four half-spins costs $4(3/4)=3$ units of $D$. The fundamental character couples it to the vacuum with unit magnitude. Its overall sign depends on basis phases. Hence the exact gap **in this two-state projection** is $\sqrt{(3x/2)^2+4/x^2}$.

# %%
# Build the projected square Hamiltonian and check its two eigenvalues.
D, T = boxes.build((1,1,0))
matrix = np.diag(x*D/2)-T.toarray()/x
print(matrix)
estimate = np.diff(np.linalg.eigvalsh(matrix))[0]
assert np.isclose(estimate, np.hypot(1.5*x, 2/x))
print('Two-state gap', estimate)

# %% [markdown]
# ## 2 · Three spatial directions
#
# The cube has twelve links and eight vertices. A half-spin configuration is an even subgraph with $12-8+1=5$ independent binary cycles. Each trivalent vertex has a unique singlet for its allowed occupations. The two independent implementations use different tensor contractions and may choose different phases. Compare their complete spectra.

# %%
# Compare all 32 physical eigenvalues in independently constructed bases.
D, T = boxes.build((1,1,1))
e, v = cube.operators(1)    # argument = twice the spin cutoff, e = D/2
a = np.linalg.eigvalsh(np.diag(x*D/2)-T.toarray()/x)
b = np.linalg.eigvalsh(np.diag(x*e)-v.toarray()/x)
np.testing.assert_allclose(a, b, atol=1e-11,rtol=1e-12)
print(len(D), 'states. First two levels', a[:2], 'gap', a[1]-a[0])
print('Maximum spectral discrepancy', np.max(np.abs(a-b)))

# %% [markdown]
# ## 3 · Does a small change with box size imply stability?
#
# Here every lattice is thin in one direction. For the larger boxes, vertices with four occupied links require **two** independent singlets. The binary cycle count alone would miss physical states. Read the stored spectra and check a two-cell box afresh.

# %%
# Read the larger boxes and rebuild the two-cell Hamiltonian for a fresh check.
rows = table('data/boxes.csv')
print('Cells     dimension    gap(x=0.5)   gap(x=1)   gap(x=2)  gap(x=10)')
for size in dict.fromkeys(r['cells'] for r in rows):
    part = {float(r['x']):r for r in rows if r['cells']==size}
    print(f"{size:10}{part[1]['dim']:>8}",*(f"{float(part[z]['a_gap']):11.6f}" for z in [.5,1,2,10]))
D2,T2 = boxes.build((2,1,1))
print('Independent two-cell run at selected x', boxes.solve(D2,T2,x)[2])

# %% [markdown]
# ## 4 · Change the cutoff separately
#
# The min–max principle controls projected energies individually. Subtraction destroys one-sided control. The weak-coupling data show this directly. In the cube at $x=0.5$ the gap initially increases, then decreases.

# %%
# Hold the geometry fixed while increasing the largest allowed link spin.
ref = table('cube_reference/cube.csv')
print('J         dim      x=.5       x=1        x=2       x=4')
for J in [.5,1,1.5,2]:
    part = {float(r['x']):r for r in ref if float(r['jmax'])==J}
    print(f"{J:3.1f} {part[1]['dimension']:>9}", *(f"{float(part[z]['gap']):10.6f}" for z in [.5,1,2,4]))
print('Three-plaquette strip at x=.25')
for r in table('strip/strip.csv'):
    if int(r['plaquettes'])==3 and float(r['x'])==.25:
        print(f"J={r['jmax']:>3}   gap={float(r['aGap']):.6f}")

# %% [markdown]
# ## 5 · Run the five-qubit variational experiment
#
# Encode five face boundaries as cycle bits. Decompose $h=\sum_P\mathrm{Tr}(Ph)P/32$. Optimize the vacuum, then minimize $h+\beta|\psi_0\rangle\langle\psi_0|$ with a row-sum penalty above the spectral width. Evaluate the resulting state using the original $h$. This CPU simulation uses 31 real rotation parameters and exact state vectors. It scales exponentially. It is an implementation check and gives no lower bound.

# %%
# Compare the five-qubit state-vector simulation with direct diagonalization.
run, words, angles = vq.solve(x, vq.encode())
print('Nonzero Pauli terms', len(words))
print('First four terms', words[:4])
print('VQE / VQD gap', run['gap'])
print('Diagonalization', run['gap_ed'])
print('Squared overlap between the two variational states', run['overlap_sq'])
print('Eigenpair residuals', run['residual0'],run['residual1'])

# %% [markdown]
# ## 6 · Baseline · One correction at strong coupling
#
# Write the vacuum as $\exp(u)$ and remove the constant Fourier component of $u$. Dividing the Hamiltonian by $x/2$ leads to $u=u_0+F(u,u)$. The norm $M$ sums the Fourier block costs, weighted by the electric energy over all blocks touching a given link, then maximizes over links. Pages 2–4 derive $A=32/x^2\ge M(u_0)$ and the radius map for $u-u_0$,
#
# $$q(r)=\frac{7A^2}{32}+\frac{7Ar}{12}+\frac{r^2}{3}.$$
#
# At $x=6$, the endpoint arithmetic can be verified without floating point. Proving the estimates that justify the map requires the representation theory in the note.

# %%
# Verify the original one-correction estimate with exact rational arithmetic.
bound.endpoint_checks()
A,r = Q(8,9),Q(2,3)
q = Q(7,32)*A*A+Q(7,12)*A*r+r*r/3
lip = Q(7,12)*A+2*r/3
print('Image radius',q,' Lipschitz bound',lip,' Lower bound / x',(3-A-r)/2)
for z in [1,2,3,4,6,7,10]:
    status = 'small-norm test blocked' if bound.method_obstructed(z) else 'inconclusive'
    cert = bound.volume_bound(z)
    print(f"x={z:2}  {status if cert is None else 'baseline estimate for aΔ = '+format(cert,'.6g')+' (rounded)'}")
print('Single cube only at x=2', cube.analytic_bound(2))

# %% [markdown]
# ## 7 · Refined estimate for all finite boxes
#
# Pages 7–8 resolve the spin channels of the second correction $y=F(u_0,u_0)$ and write $u=u_0+y+w$. With $A=32/x^2$ the refined map has majorant $q(r)=C+Lr+\beta r^2/3$, where $\beta=71/78$. At $x=23/4$ take $r=1/2$. Three strictly positive margins check that the map fits inside this ball, is contractive and gives a lower bound exceeding $13x/18$. The channel estimates in the working draft are mathematical inputs. The arithmetic below checks their consequences.
#
# The smaller fixed radius gives a sharper numerical value. Its printed decimals are rounded evaluations. A dash means that the corresponding criterion is inconclusive.

# %%
# Reconstruct the refined endpoint and verify the three margins as exact fractions.
edge, radius = Q(23, 4), Q(1, 2)
A_new = 32 / edge**2
B_new, C_new, L_new = refined.majorant(A_new)
beta = refined.BETA
margins = (
    radius - (C_new + L_new * radius + beta * radius**2 / 3),
    1 - (L_new + 2 * beta * radius / 3),
    (3 - A_new - refined.K * B_new - beta * radius) / 2 - Q(13, 18),
)
assert margins == refined.endpoint_checks() and min(margins) > 0
for name, margin in zip(["Radius", "Contraction", "Gap coefficient"], margins):
    print(f"{name:16}   {margin}")

# The exact argument gives a common slope. Compare the sharper floating-point estimates.
def show(value):
    return "—" if value is None else f"{value:.6f}"


print("    x     baseline      refined")
for z in (2, 5.5, 5.75, 6, 7, 10):
    print(f"{z:5.2f} {show(bound.volume_bound(z)):>12} {show(refined.refined_bound(z)):>12}")

# %% [markdown]
# ## 8 · One isolated square without a spin cutoff
#
# On a single square, Gauss's law leaves one conjugacy coordinate $y=\cos\theta$. Choose a positive trial polynomial $\phi$ and set $R=h\phi/\phi$. The reference operator $K=h-R$ has $K\phi=0$. The derivative comparison on page 9 bounds its gap. Restoring $R$ changes the gap by at most $\max R-\min R$.
#
# Finite character calculations generate two trial polynomials. The verifier uses integer Bernstein coefficients and exact fractions on the entire interval $-1\le y\le1$, retaining all powers generated by $h$. The printed bounds are rounded outwards. At $x=1$ compare the enclosure with the two-state value $2.5$ from section 1.

# %%
# Regenerate the eight one-square enclosures and check directed rounding against the table.
points = table("one_loop/certificate.csv")
assert len(points) == 8
print("     x          lower bound       upper bound")
for row in points:
    z = Q(row["x"])
    lo, hi, u, v, lower, upper = certificate.certify(
        z, int(row["trial_degree"]), int(row["trial_bits"])
    )
    assert 0 < lower == u - (hi - lo) <= upper == v + (hi - lo)
    below = certificate.outward(lower)
    above = certificate.outward(upper, up=True)
    assert (below, above) == (row["a_gap_lower"], row["a_gap_upper"])
    assert Q(below) <= lower <= upper <= Q(above)
    print(f"{float(z):6g}    {below:>17} {above:>17}")

# %% [markdown]
# ## 9 · Cover every positive coupling for that square
#
# At $b=1/x$ the gap of $h/x$ is $b\,a\Delta$. On an interval $[l,r]$ with midpoint $s$, let $d_s$ be a certified lower bound on $a\Delta$ at $x=1/s$. A min–max comparison bounds the change in the rescaled gap by $4|b^2-s^2|$. Every point of the interval inherits $(s d_s-4(r^2-s^2))/r$ when this quantity is positive.
#
# Recompute the 112 rational intervals covering $2/5\le b\le8$ with no gaps. Page 10 supplies analytic estimates on both remaining ranges. For $0<x\le1/8$ the oscillator comparison gives $14/\pi-1/4-121/56$. For $x\ge5/2$ the estimate $3x/2-4/x$ increases from $43/20$. We use $\pi<22/7$ for a rational check on the first tail.

# %%
# Rebuild every anchor certificate and verify continuity of the interval cover.
records = table("one_loop/cover.csv")
intervals = list(cover.cells())
assert len(records) == len(intervals) == 112
previous = Q(2, 5)
lower_bounds = []
for row, (left, right) in zip(records, intervals):
    assert previous == left < right
    midpoint = (left + right) / 2
    endpoints = [Q(row[key]) for key in ("inverse_x_left", "inverse_x_right", "inverse_x_anchor")]
    assert endpoints == [left, right, midpoint]
    degree, bits, anchor, cell = cover.enclose(left, right)
    assert degree == int(row["trial_degree"]) and bits == int(row["trial_bits"])
    assert (anchor, cell) == (row["anchor_lower"], row["whole_interval_lower"])
    full_cell = (midpoint * Q(anchor) - 4 * (right**2 - midpoint**2)) / right
    assert 2 <= Q(cell) <= full_cell
    lower_bounds.append(Q(cell))
    previous = right
assert previous == 8
weak_tail = 14 / Q(22, 7) - Q(1, 4) - Q(121, 56)
strong_tail = Q(3, 2) * Q(5, 2) - 4 / Q(5, 2)
assert min(weak_tail, strong_tail) > 2
print(len(intervals), "adjacent intervals. Lowest rounded cell bound", certificate.outward(min(lower_bounds)))
print("Rational tail checks", weak_tail, "and", strong_tail)
print("One isolated square only, every x > 0 gives aΔ ≥ 2 in the draft.")

# %% [markdown]
# ## 10 · Two adjacent squares and the first angular excitation
#
# The two squares share one link. After gauge fixing, the two holonomies transform by **simultaneous conjugation**. Their relative orientation is physical. Restricting each loop to class functions would discard possible excitations. Pages 11–14 compare the shifted Hamiltonian $h+4/x$ with a pair of rotors on the unit three-sphere,
#
# $$h_c(x)=-\frac{cx}{2}\Delta_{S^3}+\frac{2(1-\cos\theta)}{x}.$$
#
# Dropping the nonnegative Casimir of the shared link gives a lower comparison with $c=3/4$. Write $r=\sqrt{3}/2$ and $s=rx$, so $h_{3/4}(x)=r h_1(s)$. Denote the $n$th radial level in angular sector $\ell$ of $h_c(x)$ by $e_{\ell,n}^{(c)}$, counting from zero. A simultaneous singlet allows equal angular momenta on the two loops. The first excitation in the comparison problem is the cheaper of one radial excitation and a pair of $\ell=1$ ground levels. Higher $\ell$ increase the centrifugal energy. A product of radial ground states gives a vacuum upper bound with $c=1$. Subtracting gives
#
# $$a\Delta_2 \ge \min\!\left(e_{0,0}^{(3/4)}+e_{0,1}^{(3/4)},\;2 e_{1,0}^{(3/4)}\right)-2e_{0,0}^{(1)}.$$
#
# The draft's elementary lower estimates are $\sqrt{10\sqrt{115}-230/3}-3\sqrt2$ for $x\le\sqrt2$ and $9x/8-64/(75x^3)$ for $x\ge\sqrt2$. The second expression increases with $x$. Both imply $a\Delta_2\ge9/7$. A sharper weak-coupling estimate, $(5r-3)\sqrt2-235x/192$ for $0<x\le1/8$, will let us improve the global constant.

# %%
# Check the radical inequalities and both analytic tails with rational arithmetic.
from two_loop import certify_pair

weak_pair, strong_pair = certify_pair.analytic_checks()
assert weak_pair > Q(27, 16) and strong_pair > Q(27, 16)
print("Elementary bound for the pair at all x > 0", Q(9, 7))
print("Rational lower bounds on the tails")
print("0 < x ≤ 1/8 ", weak_pair, "≈", f"{float(weak_pair):.7f}")
print("x ≥ 2       ", strong_pair, "≈", f"{float(strong_pair):.7f}")

# %% [markdown]
# ## 11 · Certify the entire middle interval for the pair
#
# Multiply the rotor by $x$. Its kinetic coefficient now grows as $cx^2/2$ while its potential is fixed. By min–max, a left endpoint gives lower bounds on the scaled excitation levels throughout a cell. A right endpoint gives an upper bound on the scaled trial energy. For a cell $[l,b]$, let $A_0,A_1$ bound the radial levels below, $C_0$ bound the angular ground level below, and $U$ bound the trial level above. A positive numerator gives
#
# $$a\Delta_2 \ge \frac{\min(A_0+A_1,2C_0)-2U}{b}.$$
#
# Each witness uses integer Sturm counts for a finite Jacobi block. The lower comparison subtracts a boundary correction and bounds the entire omitted tail analytically. The trial upper bound uses a variational compression. This controls all spins for the pair. Coverage and inequalities are checked in exact arithmetic. The two analytic tails then extend the bound beyond $[1/8,2]$.

# %%
# Recheck all 470 witnesses, both excitation channels and the absence of coverage gaps.
pair_rows = certify_pair.read()
pair_count, pair_min = certify_pair.verify(pair_rows)
assert (pair_rows[0][0], pair_rows[-1][1]) == (Q(1, 8), Q(2))
assert pair_count == len(pair_rows) == 470
assert min(pair_min, weak_pair, strong_pair) >= certify_pair.TARGET == Q(27, 16)
print("Verified adjacent x intervals on [1/8, 2]", pair_count)
print("Lowest cell bound", pair_min, "≈", f"{float(pair_min):.10f}")
print("Two squares sharing one link, η = 1, all x > 0")
print("aΔ₂ ≥", certify_pair.TARGET, "=", float(certify_pair.TARGET))

# %% [markdown]
# ## 12 · Compare the certificate with a projected spectrum
#
# Independently diagonalize the seven-link Hamiltonian with a maximum spin $J$ on every link. The outer left path, shared link and outer right path carry spins $j_L,j_S,j_R$, giving $D=3C_{j_L}+C_{j_S}+3C_{j_R}$ with $C_j=j(j+1)$. Gauss's law enforces the triangle conditions at both common vertices. Adding the constant $4/x$ shifts both energies equally.
#
# Recompute the four-state case at $x=1$ and compare the larger projected gaps in the saved scan. At $x=1/16$, moving from $J=8$ to $12$ and then $16$ illustrates that a difference of Ritz energies need not converge monotonically. The grid supplies a numerical check only. The certificate in section 11 uses no fitted or sampled gaps.

# %%
# Rebuild one small spin-network matrix and compare its gap with the stored data.
from two_loop import spectrum as pair_spectrum

pair_scan = table("two_loop/spectra.csv")
pair_grid = {(float(row["x"]), float(row["jmax"])): row for row in pair_scan}
assert len(pair_grid) == len(pair_scan) == 84
pair_D, pair_left, pair_right = pair_spectrum.operators(0.5)
sample = pair_spectrum.levels(1.0, 0.5, pair_D, pair_left + pair_right)
assert sample.states == 4
np.testing.assert_allclose(sample.aGap, float(pair_grid[1.0, 0.5]["aGap"]), atol=1e-12, rtol=0)
np.testing.assert_allclose(sample.aGap, sample.aE1_shifted - sample.aE0_shifted, atol=1e-12, rtol=0)
print("Fresh four-state gap at x = 1", f"{sample.aGap:.10f}")
print("      x         J=1/2            J=8           J=12           J=16")
for z in (1/16, 1/8, 1.0):
    values = [float(pair_grid[z, cap]["aGap"]) for cap in (0.5, 8, 12, 16)]
    print(f"{z:7g}", *(f"{value:14.9f}" for value in values))

# %% [markdown]
# ## 13 · What does a high fidelity miss on a cube?
#
# A cube has six interacting plaquettes. Page 15 examines a fitted reference for this geometry. With the link cutoff $J$, write $T_J=P_J(\sum_p\chi_p)P_J$. We compare the electric vacuum, the leading coefficient $2/(3x^2)$ and an energy fit of the normalized state $e^{\alpha T_J}|0\rangle$. Exponentiating the projected operator differs from projecting the full exponential.
#
# The saved scan reports the squared overlap with the ground state **at the same cutoff**. Each plaquette changes a touched link spin by $\pm1/2$, so one additional half-spin shell captures the entire component of $hz$ outside the cutoff for this finite-support vector $z$. Check $r_{\rm full}^2=r_J^2+\text{leakage}^2$ for every row. These residuals do not certify a mass gap.

# %%
# Audit the fitted-state scan and inspect one case with appreciable cutoff leakage.
scan = table("split/reference.csv")
groups = {}
for row in scan:
    key = (float(row["jmax"]), float(row["x"]))
    groups.setdefault(key, {})[row["trial"]] = row
    norm = np.hypot(float(row["residual_J"]), float(row["leakage"]))
    np.testing.assert_allclose(norm, float(row["residual_full"]), rtol=1e-12, atol=1e-14)
assert len(groups) == 18 and len(scan) == 72
losses = []
for key, trials in groups.items():
    assert set(trials) == {"electric", "leading", "fitted", "ritz"}
    fitted, leading = trials["fitted"], trials["leading"]
    assert float(fitted["energy"]) < float(leading["energy"])
    if float(fitted["fidelity_J"]) < float(leading["fidelity_J"]):
        losses.append(key)
print("Fitted energies below leading trial in all 18 cases.")
print("Smaller fidelity at (J, x)", losses)
print("J = 3/2, x = 0.5       Fidelity    In-cutoff     Leakage        Full")
for name, row in groups[(1.5, .5)].items():
    fields = ("fidelity_J", "residual_J", "leakage", "residual_full")
    print(f"{name:20}", *(f"{float(row[k]):11.6f}" for k in fields))

# %% [markdown]
# ## 14 · What happens when the spacing decreases?
#
# Take a box with a link touching four faces. The exact vacuum must obey $32\eta/x^2\le M+M^2/3$. Thus $M<3$ becomes impossible once $x\le4\sqrt{\eta/3}$. This obstruction concerns only the original estimate using $M<3$. It does not establish that the true gap vanishes or that every other estimate fails.
#
# For illustration only, take the conventional $\eta=2$ normalization and the leading perturbative flow $1/x(a)=1/x(a_0)+2 b_0\log(a_0/a)$, with $b_0=11\cdot2/(48\pi^2)$ for pure SU(2) [beta-function convention](https://arxiv.org/abs/hep-lat/0110211). Choose $x(a_0)=1$. This shows how the *test* behaves on a weak-coupling example. These ratios are hypothetical. They are not scale assignments for the simulated boxes.

# %%
# Use the refined threshold and the original norm obstruction as distinct diagnostics.
b0=22/(48*np.pi**2)
print('a/a0        illustrative x      necessary M >=       refined bound available?')
for step in [0,1,2,4,8,16]:
    ratio=2.**(-step)
    z=1/(1+2*b0*np.log(1/ratio))
    print(f'{ratio:10.6g} {z:14.6f} {bound.minimum_norm(z,2):18.5f}          {refined.refined_bound(z,2) is not None}')

# %% [markdown]
# ## 15 · Interpretation
#
# A finite positive mass in physical units would have $a\Delta\to0$ as $a\to0$. The relevant lower bound is $a\Delta\ge a C_{\rm phys}$ for a fixed $C_{\rm phys}>0$ along a renormalized sequence of growing physical boxes. The strong-coupling threshold excludes that trajectory. The one- and two-square systems both shrink with the spacing. Their all-coupling estimates cannot be added to obtain a lower bound on a larger lattice.
#
# The cube example shows why a high overlap inside a spin cutoff is insufficient. A useful next test would control the reference operator and the effect of its residual on coupled squares as their number increases. A physical extrapolation also needs an independent scale measurement. This walkthrough assigns no mass in GeV.

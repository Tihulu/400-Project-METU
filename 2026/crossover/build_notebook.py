"""Build the English study notebook with all figures and measured outputs.

Run this file with the pinned Python environment from the study directory.
Uses in-process IPython, so execution does not require network sockets.
"""
from pathlib import Path
from textwrap import dedent
import sys
import os

import nbformat as nb
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook, new_output

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
cells = []


def section(key, prose, code=None):
    """One mathematical introduction per executable cell."""
    cells.append(new_markdown_cell(dedent(prose).strip(), id=key))
    if code is not None:
        cells.append(new_code_cell(dedent(code).strip(), id=key + "-code"))


section("start", r"""
# How many Kerr amplitudes should we retain?
### A circuit crossover and a finite-shot search for ringdown modes

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany

A sparse encoder first uses fewer CNOT gates at **32 retained amplitudes** in this sweep. The most reliable frequency searches use **four**. To understand why these results can coexist, we vary the radial cutoff, the number of uneliminated equations and the measurement budget separately.

Run all cells from this folder with the accompanying Python modules and `data/`. The notebook repeats selected calculations and checks the archived runs. All quantum results are simulations. The primary analysis covers 864 ideal binomial searches. We report 20 compiled Aer checks, a 96-run radius pilot and 480 searches on unreduced finite matrices separately.

## 1 · Scales and starting points
We use $s=-2$, $\ell=m=2$, spin $\chi=0.68$ and detector-frame mass $68.4\,M_\odot$. For a perturbation with time dependence $e^{-i\omega t}$ the frequency and damping time follow from
$$
t_M=\frac{GM}{c^3},\quad z=t_M\omega=u-iv,\quad f=\frac{u}{2\pi t_M},\quad \tau=\frac{t_M}{v}.
$$
We follow the fundamental ($220$) and first overtone ($221$). The stored `qnm` roots, including $222$, serve only as references for scoring. The starts are shared across methods.
""", r"""
%matplotlib inline
import csv, gzip
import numpy as np
import matplotlib.pyplot as plt
from IPython.display import HTML, display
from kernel import TIME, START, DATA, recurrence, tail, scalar, matrix, physical
from score import read, wilson
from classical import direct

def table(headers, rows):
    def line(items, tag):
        return "<tr>" + "".join(f"<{tag}>{v}</{tag}>" for v in items) + "</tr>"
    display(HTML('<table style="font-size:13px;font-variant-numeric:tabular-nums">'
                 + "<thead>" + line(headers,"th") + "</thead><tbody>"
                 + "".join(line(r,"td") for r in rows) + "</tbody></table>"))

def select(rows, **kwargs):
    return [r for r in rows if all(r[k] == str(v) for k,v in kwargs.items())]

def values(rows, key):
    return np.array([float(r[key]) for r in rows])

ink, teal, amber = "#1e344e", "#006e73", "#bb5426"
plt.rcParams.update({"figure.dpi":117, "font.size":10, "axes.titleweight":"bold",
    "axes.titlelocation":"left", "axes.titlepad":10, "axes.spines.top":False,
    "axes.spines.right":False, "axes.edgecolor":"#b9c9d4", "axes.labelcolor":ink,
    "text.color":ink, "axes.grid":True, "axes.grid.axis":"y", "axes.axisbelow":True,
    "grid.color":"#e0e8ed", "legend.frameon":False, "lines.linewidth":1.9})
def panels():
    return plt.subplots(1,2,figsize=(10,3.55),layout="constrained")

refs = {int(r["mode"]): complex(float(r["z_real"]),float(r["z_imag"])) for r in read("roots")}
qs = np.arange(2,7)
ds = 2**qs
print(f"Mass scale {1e3*TIME:.6f} ms  |  trial frequencies {START}")
""")

section("scalar", r"""
## 2 · One scalar condition for each mode

The ingoing horizon and outgoing infinity conditions enter through the Leaver expansion of the radial Teukolsky solution. For the finite approximation set $x_{-1}=x_{N+1}=0$. The angular separation constant is recomputed at each trial $z$ with $\ell_{\max}=12$. In the `qnm` convention,
$$
a_jx_{j+1}+b_jx_j+c_jx_{j-1}=0,\quad
a_j=(j+1)(j+D_0),\quad b_j=j(-2j+D_1+2)+D_3,\quad c_j=(j-1)(j+D_2-2)+D_4.
$$
Eliminating $x_{j+1}$ from the last equation backwards gives
$$
p_N=b_N,\quad p_j=b_j-\frac{a_jc_{j+1}}{p_{j+1}},\quad
F_0=p_0,\qquad F_1=p_1-\frac{a_0c_1}{b_0}.
$$
Eliminating the first amplitude gives the second expression. Since $p_1F_0=b_0F_1$, both inversions give the same zeros away from poles. We solve $\Re F_n=\Im F_n=0$ locally with SciPy's hybrid method and inversion $n=0,1$. The scalar radial sweep needs $O(N)$ work and constant auxiliary storage.
""", r"""
roots, rows = {}, []
for mode,z0 in START.items():
    a,b,c = recurrence(z0)
    np.testing.assert_allclose(tail(a,b,c,1)*scalar(z0), b[0]*scalar(z0,inversion=1))
    z,nfev,ok,residual = direct(mode,192)
    assert ok and residual < 1e-8
    roots[mode] = z
    f,tau = physical(z)
    rows.append([mode, f"{z:.10f}", nfev, f"{f:.6f}", f"{tau:.6f}",
                 f"{abs(z/refs[mode]-1):.2e}"])
table(["Mode","z at N = 192","Calls","f (Hz)","τ (ms)","Relative error"], rows)
""")

section("schur", r"""
## 3 · Why more retained rows need not improve the root

Let $D$ be the full $(N+1)$-row tridiagonal matrix, with $I$ the first $d=2^q$ indices and $J$ the remainder. For invertible $D_{JJ}$,
$$
S_d=D_{II}-D_{IJ}D_{JJ}^{-1}D_{JI},\quad
\det D=\det D_{JJ}\det S_d,\quad T_{ij}=\frac{(S_d)_{ij}}{\|(S_d)_{i,:}\|_2}.
$$
Only the last retained diagonal changes, from $b_{d-1}$ to $p_{d-1}$. Nonzero row rescaling preserves a null vector. Thus **$N$ controls radial truncation and $d$ controls the representation**. We check the band calculation against an independent dense elimination at both starts and test singularity at the scalar roots.
""", r"""
checks = []
for m,z0 in START.items():
    a,b,c = recurrence(z0)
    D = np.diag(b) + np.diag(a[:-1],1) + np.diag(c[1:],-1)
    for d in ds:
        S = D[:d,:d] - D[:d,d:] @ np.linalg.solve(D[d:,d:],D[d:,:d])
        S /= np.linalg.norm(S,axis=1,keepdims=True)
        checks.append((np.linalg.norm(S-matrix(z0,d)),
                       np.linalg.svd(matrix(roots[m],d),compute_uv=False)[-1]))
assert np.max(checks) < 1e-9
print(f"{len(checks)} comparisons  |  max Frobenius difference {max(x[0] for x in checks):.2e}"
      f"  |  max σ_min at a scalar root {max(x[1] for x in checks):.2e}")
""")

section("cutoff", r"""
## 4 · How accurate is the classical baseline?

For each of 12 cutoffs, the archive contains 41 warm single-thread solves per mode, interleaved in a randomized order. The curves show the relative difference from `qnm` and host time with interquartile ranges.
$$
\epsilon_z=\frac{|z-z_{\rm ref}|}{|z_{\rm ref}|},\qquad t_C=\operatorname{median}(t_1,\ldots,t_{41}).
$$
A four-row truncation ($N=3$) discards the entire tail. A four-row Schur complement at $N=192$ retains its effect. Agreement near machine precision is a numerical consistency check between related Leaver methods.
""", r"""
classical, timings = read("classical"), read("timings")
clocks = {}
fig,(a,b) = panels()
for m,color,marker in [(220,teal,"o"),(221,amber,"s")]:
    rs = select(classical,mode=m)
    for r in rs:
        times = values(select(timings,mode=m,N=r["N"]),"ms")
        assert len(times)==41 and r["all_converged"]=="1"
        np.testing.assert_allclose(np.median(times),float(r["median_ms"]))
    clocks[m] = float(select(rs,N=192)[0]["median_ms"])
    x = values(rs,"rows")
    a.loglog(x, values(rs,"rel_error"),marker=marker,color=color,label=str(m),ms=5)
    b.semilogx(x, values(rs,"median_ms"),marker=marker,color=color,ms=5)
    b.fill_between(x,values(rs,"q25_ms"),values(rs,"q75_ms"),color=color,alpha=.12)
for ax in [a,b]:
    ax.axvline(193,c=ink,ls=":",lw=1.2)
    ax.set_xlabel("Full recurrence rows  N + 1")
a.set_title("Complex frequency error")
a.legend()
b.set_title("Scalar solve time (ms)")
fig.suptitle("Classical cutoff sweep   ·   dotted line at 193 rows",fontsize=12)
plt.show()
""")

section("blocks", r"""
## 5 · Two encoders for the same measurement

Each normalized row involves at most three inputs. Cauchy–Schwarz bounds the squared output by the sum of input probabilities on its support. Each input appears at most three times, hence $\|T\|_2\le\sqrt3$. With $B=T/2$ and $\|\psi\|=1$ the flag probability is
$$
p=\|B\psi\|^2=\tfrac14\langle\psi|T^\dagger T|\psi\rangle\le\tfrac34.
$$

**Dense, one flag.** Compute $B=U\Sigma V^\dagger$ classically, apply $V^\dagger$ and rotate the flag by $R_y(2\arccos\sigma_j)$ conditioned on $j$. The zero block $A=\Sigma V^\dagger$ gives $A^\dagger A=B^\dagger B$. Omitting $U$ changes the output state. The SVD already supplies the minimum at a fixed frequency.

**Sparse, two flags.** Prepare an equal superposition of labels $\ell=2h+l$, then shift $j$ by $\delta_\ell=l-h$ modulo $d$ using a Fourier transform. At output index $i$ undo the row preparation $R_i|00\rangle=\sum_\ell t_{\ell i}^*|\ell\rangle$, where $t_{\ell i}=T_{i,i-\delta_\ell}$ for valid indices and $\ell<3$, and zero otherwise. The unused label and both wraparound entries vanish. Consequently
$$
\langle 00,i|W|00,j\rangle=\tfrac12\sum_\ell t_{\ell i}\,\mathbf1_{i=(j+\delta_\ell)\bmod d}=B_{ij}.
$$
We compile both at $q=3$ and check their relevant blocks with Qiskit. Full construction details appear in [DENSE.md](DENSE.md) and [SPARSE.md](SPARSE.md).
""", r"""
import dense_encoder, sparse_encoder
from qiskit.quantum_info import Operator
encoders = {"dense":dense_encoder, "sparse":sparse_encoder}
gates = {k:read(k) for k in encoders}
B = matrix(START[220],8)/2
for name,module in encoders.items():
    qc = module.compile_encoder(module.encoder(2*B))
    A = Operator(qc).data[:8,:8]
    gram = np.linalg.norm(A.conj().T@A-B.conj().T@B)
    literal = np.linalg.norm(A-B)
    assert gram < 1e-9 and (name=="dense" or literal < 1e-9)
    assert max(values(gates[name],"compiled_error")) < 1e-9
    print(f"{name:6s}  |  {qc.num_qubits} wires  |  Gram error {gram:.2e}"
          f"  |  block difference {literal:.2e}  (Frobenius norms)")
""")

section("resources", r"""
## 6 · When does sparsity reduce gate counts?

Qiskit compiles at level 1 with seed 19, unrestricted connectivity and basis `rz, sx, x, cx`. Depth counts all gates. The sparse implementation loads $O(d)$ band values and performs $O(q^2)$ Fourier arithmetic. We check the observed count formula and locate the first sampled advantage for each resource $g$,
$$
N_{\mathrm{CX,sparse}}=6d+2q^2+2q-4,\qquad
d_\star=\min\{d\ \mathrm{tested}: g_{\mathrm{sparse}}(d)<g_{\mathrm{dense}}(d)\}.
$$
These are **encoder-only** costs at the two starts. They exclude preparation of $\psi$, routing, measurement and classical work. The sparse construction uses one extra wire. Both gate counts still grow exponentially in $q$.
""", r"""
fig, axes = panels()
for ax,key,title in zip(axes,["cx","depth"],["CNOT gates","Circuit depth"]):
    series = {}
    for name,color,marker,label in [("dense",amber,"o","Dense · q + 1 wires"),
                                     ("sparse",teal,"s","Sparse · q + 2 wires")]:
        y = values(select(gates[name],mode=220),key)
        np.testing.assert_array_equal(y,values(select(gates[name],mode=221),key))
        series[name] = y
        ax.semilogy(qs,y,color=color,marker=marker,label=label)
    if key=="cx":
        np.testing.assert_array_equal(series["sparse"],6*ds+2*qs**2+2*qs-4)
    j = np.flatnonzero(series["sparse"]<series["dense"])[0]
    ax.axvspan(qs[j]-.16,6.2,color=teal,alpha=.07)
    ax.set(xticks=qs,xticklabels=ds,xlabel="Retained rows  d",xlim=(1.8,6.2))
    ax.set_title(f"{title}  ·  first saving at d = {ds[j]}")
    for name,y in series.items():
        print(f"{key:5s}  {name:6s}", y.astype(int))
axes[0].legend(loc="upper left",fontsize=9)
fig.suptitle("Compiled encoders at both starts   ·   logarithmic vertical scales",fontsize=12)
plt.show()
""")

section("anchors", r"""
## 7 · A separate test with compiled circuits

For each start and each size, Aer samples both compiled circuits on $\psi_j=1/\sqrt d$. We count $0$ for dense and $00$ for sparse. The plot shifts each pointwise 95% Wilson interval by its prediction. A bar crossing zero contains that prediction.
$$
\hat p=k/S,\quad S=65\,536,\quad
I_W=\frac{\hat p+w^2/(2S)\ \pm\ w\sqrt{\hat p(1-\hat p)/S+w^2/(4S^2)}}{1+w^2/S},\quad w\approx1.96.
$$
We rerun the sparse $220$ circuit at $q=2$ with its original seed. This case misses the nominal interval. The 20 tests check fixed inputs only. They provide no optimizer feedback.
""", r"""
from qiskit_aer import AerSimulator
from sample_anchors import sample
anchors = read("anchors")
fresh = sample(AerSimulator(method="statevector",max_parallel_threads=1),220,2,"sparse")
stored = select(anchors,mode=220,q=2,encoding="sparse")[0]
assert fresh["k"] == int(stored["k"])
covered = 0
for r in anchors:
    S,k = int(r["shots"]),int(r["k"])
    assert sum(int(r[f] or 0) for f in ["c0","c1","c00","c01","c10","c11"])==S
    lo,hi = wilson(k,S)
    np.testing.assert_allclose([lo,hi],[float(r["low"]),float(r["high"])])
    covered += lo <= float(r["p_exact"]) <= hi
print(f"{covered}/{len(anchors)} intervals contain p  |  {sum(values(anchors,'shots')):,.0f} Aer shots")
print(f"Repeated sparse circuit: {fresh['k']:,} zero pairs, predicted p = {fresh['p_exact']:.6f}")
fig, axes = panels()
for ax,m in zip(axes,START):
    ax.axhline(0,color=ink,lw=1)
    for name,color,marker,dx in [("dense",amber,"o",-.09),("sparse",teal,"s",.09)]:
        rs = select(anchors,encoding=name,mode=m)
        p,ph,lo,hi = (values(rs,k) for k in ["p_exact","p_hat","low","high"])
        ax.errorbar(qs+dx,100*(ph-p),yerr=100*np.array([ph-lo,hi-ph]),
                    fmt=marker,color=color,capsize=3,label=name.capitalize(),ms=5)
    ax.set(xticks=qs,xlabel="System qubits  q",ylim=(-.76,.76))
    ax.set_title(f"Mode {m} start")
axes[0].set_ylabel("Observed − predicted (percentage points)")
axes[1].legend(ncol=2,fontsize=9)
fig.suptitle("Ideal Aer statevector sampling   ·   65,536 shots per circuit",fontsize=12)
plt.show()
""")

section("search", r"""
## 8 · How a measured count changes the next query

The variational search represents a normalized complex state by $2d-2$ real tangent coordinates and adds $u,v$. A classical warm start solves the first three recurrences at the **trial** frequency, then extends via $x_j=-c_jx_{j-1}/p_j$ for $j\ge4$. For $Q$ spanning the complex orthogonal complement of $\psi$, stack real and imaginary parts of
$$
J_{\mathbb C}=[TQ,\ iTQ,\ (\partial_uT)\psi,\ (\partial_v T)\psi],\quad
J_{\mathbb R}=Q_RR,\quad L=R^{-1}.
$$
Matrix derivatives use central differences of radius $2\times10^{-6}$. This classical QR preconditioner sets probe directions $\pm h_j L_{:j}$. `search.py` sets radii and limits the update norms. At iteration $i=0,\ldots,9$,
$$
k_j^\pm\sim\mathrm{Binomial}(S,p_j^\pm),\quad
\widehat C_j^\pm=4k_j^\pm/S,\quad
\Delta=-\frac{0.53}{1+0.38i}\,L\left[\frac{k_j^+-k_j^-}{Sh_j}\right]_j.
$$
This is the paired difference for $C/2$ before clipping and renormalization. **Only integer probe counts drive this step.** The extra monitor never selects a state. The NumPy simulator computes $p$ internally to draw counts. It simulates the common ideal flag distribution directly, without running a compiled circuit. Here we rerun one complete trajectory per mode and compare all counts to the archive.
""", r"""
from search import trajectory, designs, size, POLICIES
from collections import defaultdict
records = defaultdict(list)
with gzip.open(DATA/"counts.csv.gz","rt") as f:
    for r in csv.DictReader(f):
        key = (int(r["mode"]),int(r["q"]),r["policy"],int(r["seed"]))
        k = list(map(int,r["k_probes"].split()))
        assert len(k)==4*int(r["d"]) and 0<=min(k)<=max(k)<=int(r["per_probe"])
        assert int(r["step"])==len(records[key])+1 and 0<=int(r["k_monitor"])<=9216
        records[key].append(k+[int(r["k_monitor"])])
assert set(records)==set(designs()) and len(records)==864
assert all(len(v)==10 for v in records.values())
for m in START:
    key = m,2,"fixed",1001
    history,counts,_ = trajectory(*key)
    np.testing.assert_array_equal(counts,records[key])
    z = complex(history[-1]["u"],-history[-1]["v"])
    print(f"{m}  |  seed 1001, q = 2  |  z₁₀ = {z:.7f}  |  error {abs(z/refs[m]-1):.2%}"
          f"  |  last monitor {counts[-1][-1]}/9216")
""")

section("score", r"""
## 9 · Count every endpoint

Paired differences need $4d$ calls and one monitor per step. The two budgets coincide at $d=4$, so each mode contributes nine distinct settings, each with 48 independent seeds.
$$
S_{\rm run}=10(4dS+9216),\qquad S_{\rm fixed}=36\,864/d,\qquad S_{\rm per\ probe}=9216.
$$
A hit requires $\epsilon_z\le0.01$ at step ten and the intended mode nearest among $220,221,222$. **Lost** counts runs that reached this criterion earlier but failed at the end. **Wrong** counts endpoints nearest another reference. This limited classification cannot identify arbitrary modes. Error columns give medians across all 48 endpoints, including failures.
""", r"""
ends, report = read("endpoints"), read("search")
unique = [r for r in report if r["q"]!="2" or r["policy"]=="fixed"]
assert len(unique)==18 and len(ends)==864
rows = []
for r in unique:
    m,d,pol = int(r["mode"]),int(r["d"]),r["policy"]
    group = select(ends,mode=m,d=d,policy=pol)
    assert len(group)==48
    hits = 0
    for v in group:
        z = complex(float(v["u"]),-float(v["v"]))
        nearest = min(refs,key=lambda j:abs(z-refs[j]))
        hit = nearest==m and abs(z-refs[m])<=.01*abs(refs[m])
        assert int(v["success"])==hit and int(v["nearest"])==nearest
        assert int(v["shots"])==10*(4*d*size(d,pol)+9216)
        hits += hit
    assert hits==int(r["hits"])
    np.testing.assert_allclose(wilson(hits,48),[float(r["lo"]),float(r["hi"])],atol=1e-14)
    err,f,tau = (np.median(values(group,k)) for k in ["rel_error","f_error","tau_error"])
    rows.append([m,d,"shared" if d==4 else pol.replace("_"," "),f'{int(r["shots"]):,}',
                 hits,r["lost"],r["wrong"],f"{err:.2%}",f"{f:.3f}",f"{tau:.4f}"])
print(f"{len(ends)} runs  |  {sum(values(ends,'shots')):,.0f} simulated Bernoulli trials")
table(["Mode","d","Budget","Shots/run","Hits","Lost","Wrong","Rel. error","|Δf| Hz","|Δτ| ms"],rows)
""")

section("success", r"""
## 10 · Does holding shots per probe fixed rescue the search?

The error bars below quantify **run-to-run uncertainty**. We use the Wilson formula from Section 7 with $n=48$ and $k$ successful runs. In particular,
$$
\hat P_{\mathrm{hit}}=k/48,\qquad I_W(0,48)=\left[0,\frac{w^2}{48+w^2}\right].
$$
Zero observed hits leave room for a nonzero success probability. The points at $d=4$ coincide by design and count once. The small horizontal offsets at larger sizes separate the intervals.
""", r"""
fig, axes = panels()
for ax,m in zip(axes,START):
    for pol,color,marker,dx,label in [("fixed",teal,"o",-.085,"Fixed total"),
                                     ("per_probe",amber,"s",.085,"Fixed per probe")]:
        s = select(report,mode=m,policy=pol)
        y = values(s,"hits")/48
        bounds = np.array([y-values(s,"lo"),values(s,"hi")-y])
        ax.errorbar(qs+dx*(qs>2),100*y,yerr=100*bounds,color=color,marker=marker,
                    label=label,capsize=3,ms=5)
    ax.set(xticks=qs,xticklabels=ds,xlabel="Retained rows  d",ylim=(-3,90))
    ax.set_title(f"Mode {m}")
    ax.legend(loc="upper right",fontsize=9)
axes[0].set_ylabel("Step-ten hits (%)  ·  95% Wilson")
fig.suptitle("Ideal binomial sampling   ·   48 trials per setting   ·   2 to 6 system qubits",fontsize=12)
plt.show()
""")

section("control", r"""
## 11 · What remains when sampling noise is removed?

The exploratory control in `diagnostics.py` substitutes the exact probabilities for $k/S$ in every update. This deterministic path differs from the mean of noisy trajectories because clipping and normalization are nonlinear. Separately, independent binomial probes give the first **unclipped** coordinate variance
$$
\operatorname{Var}(\Delta_a)=\frac{0.53^2}{S}\sum_j\frac{L_{aj}^2}{h_j^2}
\left[p_j^+(1-p_j^+)+p_j^-(1-p_j^-)\right],\qquad
\mathrm{SNR}_a=\frac{|\mathbb E\Delta_a|}{\sqrt{\operatorname{Var}(\Delta_a)}}.
$$
This diagnostic describes the first local update. It cannot predict an endpoint probability. The control never supplies a value to the 864 sampled runs.
""", r"""
exact, first = read("exact"), read("first_step")
rows = []
for m in START:
    for d in ds:
        r = select(exact,mode=m,d=d,step=10)[0]
        u,v = [select(first,mode=m,d=d,axis=k)[0] for k in ("u","v")]
        snr = [abs(float(a["mean_delta"]))/float(a["sd_delta_9216"]) for a in (u,v)]
        np.testing.assert_allclose(snr,values([u,v],"abs_delta_snr_9216"))
        rows.append([m,d,f'{float(r["rel_error"]):.3%}',f'{float(u["cond_j"]):,.0f}',
                     f"{snr[0]:.4g}",f"{snr[1]:.4g}"])
table(["Mode","d","Exact-probe final error","κ(J)","SNR u · 9,216","SNR v · 9,216"],rows)
""")

section("radius", r"""
## 12 · A finite-difference trade-off

The exact-probe $221$ search still fails for $d\ge16$. At $d=64$ we can test the role of curvature by scaling all ten steps' probe radii by a common factor $\alpha$. The linearized target compares the first raw update with a local residual solve,
$$
\Delta_{\rm lin}=-0.53J_{\mathbb R}^{-1}
\begin{bmatrix}\Re(T\psi)\\\Im(T\psi)\end{bmatrix},\qquad
b_\alpha=\frac{\|(\Delta_\alpha-\Delta_{\rm lin})_{u,v}\|}{\|(\Delta_{\rm lin})_{u,v}\|}.
$$
The final error uses exact probabilities and clipped updates. The predicted first-step noise is $\sqrt{\operatorname{Var}(\Delta_u)+\operatorname{Var}(\Delta_v)}$ before clipping at 9,216 shots per probe. These quantities have different scales. This sweep uses no additional sampled trials.
""", r"""
radii = select(read("radius"),mode=221,d=64)
table(["Radius factor","First relative bias","First RMS noise","Final error · exact probes"],
      [[f'{float(r["radius_factor"]):.5g}', f'{float(r["relative_vector_bias"]):.4g}',
        f'{float(r["rms_noise_9216"]):,.2f}',f'{float(r["rel_error"]):.3%}'] for r in radii])
""")

section("pilot", r"""
## 13 · Does the smaller radius help under shot noise?

After inspecting the deterministic sweep, we chose $\alpha=1/8$ for an exploratory comparison with the original $\alpha=1$. Both arms start the $221$ search from $z=0.50-0.24i$ with $d=64$ and repeat the ten-step binomial simulation, using fresh streams for every arm and seed. Each endpoint has the same shot budget,
$$
h_j^{(\alpha)}=\alpha h_j,\qquad
S_{\rm run}=10(4\cdot64+1)\cdot9\,216=23\,685\,120,\qquad
\widehat P_\alpha=\frac{\#\{\text{step-ten hits at }\alpha\}}{48}.
$$
These 96 additional runs are separate from the 864-run sweep. We check the counts, re-evaluate each endpoint, and show the Wilson intervals alongside the corresponding deterministic errors. All errors are relative to the complex reference frequency.
""", r"""
pilot, trials = read("pilot"), read("pilot_runs")
with gzip.open(DATA/"pilot_counts.csv.gz","rt") as f:
    logs = list(csv.DictReader(f))
assert (len(pilot),len(trials),len(logs)) == (2,96,960)
rows = []
for arm,alpha in enumerate([1.,.125]):
    summary = select(pilot,factor=alpha)[0]
    group = select(trials,arm=arm,factor=alpha)
    assert sorted(int(r["seed"]) for r in group)==list(range(2001,2049))
    errors, hits, wrong = [], 0, 0
    for r in group:
        path = select(logs,arm=arm,seed=r["seed"],factor=alpha)
        assert [int(t["step"]) for t in path]==list(range(1,11))
        for t in path:
            k = np.fromstring(t["k_probes"],sep=" ",dtype=int)
            assert len(k)==256 and 0<=k.min()<=k.max()<=int(t["per_probe"])==9216
            assert 0<=int(t["k_monitor"])<=int(t["monitor_shots"])==9216
        assert int(r["shots"])==int(summary["shots"])==10*257*9216
        assert all(path[-1][k]==r[k] for k in ("u","v"))
        z = complex(float(r["u"]),-float(r["v"]))
        err = abs(z-refs[221])/abs(refs[221])
        near = min(refs,key=lambda j:abs(z-refs[j]))
        hit = near==221 and err<=.01
        assert int(r["hit"])==hit and near==int(r["nearest"])
        errors.append(err)
        hits += hit
        wrong += near!=221
    assert hits==int(summary["hits"]) and wrong==int(summary["wrong"])
    lo,hi = wilson(hits,len(group))
    np.testing.assert_allclose([lo,hi,np.median(errors)],
                               [float(summary[k]) for k in ("lo","hi","median_rel_error")])
    control = select(radii,radius_factor=alpha)[0]
    rows.append(["1" if arm==0 else "1/8",f'{float(control["rel_error"]):.3%}',
                 f"{hits}/48",f"{lo:.1%} – {hi:.1%}",f"{np.median(errors):.3%}",wrong])
print(f"Separate pilot  |  {sum(values(trials,'shots')):,.0f} simulated Bernoulli trials")
table(["Radius","Exact error","Hits","95% Wilson","Median sampled error","Wrong"],rows)
""")

section("latency", r"""
## 14 · How fast would each shot have to be?

Let $t_C$ be the median warm scalar time at $N=192$. Even if a single serial run succeeded and all other costs were free, beating the scalar solver requires
$$
t_{\rm shot}<\frac{t_C}{S_{\rm run}},\qquad
\mathcal R_{\rm shot}>\frac{S_{\rm run}}{t_C}.
$$
These are necessary conditions under this accounting, with no allowance for failed runs, verification, preparation, compilation or host work. To measure host work separately, `host_timing.py` replaces sampling with archived count lookups (seed 1001, fixed total). It interleaves 21 paired timings of the remaining optimizer and a fresh scalar solve. The last column gives the median of those paired ratios. The threshold uses the original 41-repeat timing series.
""", r"""
host = read("host")
rows = []
for m in START:
    for d in ds:
        s = select(report,mode=m,d=d)
        fixed,per = [select(s,policy=p)[0] for p in POLICIES]
        bounds = [1e6*clocks[m]/int(r["shots"]) for r in (fixed,per)]
        np.testing.assert_allclose(bounds,values([fixed,per],"ns_per_shot"))
        ratio = float(select(host,mode=m,d=d)[0]["ratio_median"])
        rows.append([m,d,f"{clocks[m]:.4f}",f"{bounds[0]:.4f}",f"{bounds[1]:.4f}",f"{ratio:.1f}×"])
table(["Mode","d","Scalar ms","Fixed total · ns/shot","Per probe · ns/shot","Host / scalar"],rows)
""")

section("unreduced", r"""
## 15 · Control with no eliminated tail

Here $N=d-1$, so $T$ contains every row of a **different truncation at each size**. We keep the 1,566,720-shot budget, use fresh seeds 3001–3048, and report these 480 additional ideal binomial searches separately. Write $z_d$ for the scalar root of the same finite matrix and $z_*$ for the `qnm` reference.
$$
\epsilon_{\rm cut}=\frac{|z_d-z_*|}{|z_*|},\qquad
\epsilon_{\rm finite}=\frac{|z_{10}-z_d|}{|z_d|},\qquad
\epsilon_*=\frac{|z_{10}-z_*|}{|z_*|}.
$$
We count finite hits when $\epsilon_{\rm finite}\le1\%$. Reference hits also require the original nearest-mode test in addition to $\epsilon_*\le1\%$. The two error vectors can partly cancel, so the two scores can disagree.
""", r"""
controls, outcomes = read("unreduced"), read("unreduced_runs")
assert (len(controls),len(outcomes))==(10,480)
rows = []
for r in controls:
    m,d = int(r["mode"]),int(r["d"])
    group = select(outcomes,mode=m,d=d,N=d-1)
    assert sorted(int(v["seed"]) for v in group)==list(range(3001,3049))
    assert np.all(values(group,"shots")==1566720)
    root = select(classical,mode=m,N=d-1)[0]
    zd = complex(float(root["z_real"]),float(root["z_imag"]))
    assert np.linalg.svd(matrix(zd,d,N=d-1),compute_uv=False)[-1] < 1e-9
    z = values(group,"u")-1j*values(group,"v")
    cut = abs(zd-refs[m])/abs(refs[m])
    finite,ref = abs(z-zd)/abs(zd),abs(z-refs[m])/abs(refs[m])
    near = np.array([min(refs,key=lambda j:abs(x-refs[j])) for x in z])
    np.testing.assert_array_equal(finite<=.01,values(group,"finite_hit"))
    np.testing.assert_array_equal((ref<=.01)&(near==m),values(group,"hit"))
    np.testing.assert_allclose([cut,np.median(finite),np.median(ref)],
        [float(r[k]) for k in ("truncation_error","median_vs_finite","median_rel_error")])
    assert sum(values(group,"finite_hit"))==int(r["finite_hits"])
    assert sum(values(group,"hit"))==int(r["hits"])
    rows.append([m,d,f"{100*cut:.4g}%",f"{np.median(finite):.2%}",r["finite_hits"],
                 f"{np.median(ref):.2%}",r["hits"]])
table(["Mode","d","Cutoff error","Median vs finite","Finite hits / 48",
       "Median vs qnm","qnm hits / 48"],rows)
""")

section("discussion", r"""
## Discussion

**The linear algebra explains why the smallest search works best here.** Retaining four rows already captures the same finite-tail roots as retaining 64. A larger state introduces more tangent directions and a more poorly conditioned update. The fixed-total runs at $d=4$ reached 34/48 and 31/48 hits. At larger sizes the best observed result was 6/48, even considering both budget policies. All endpoints remained nearest their intended reference among the three candidates. The dominant failure in this sweep was insufficient accuracy.

**The tail matters for the overtone.** At $N=3$ the $221$ scalar root differs from the reference by 2.156%. Of 48 searches on this four-row truncation, 31 reached the finite root within 1% and only one reached the reference within 1%. At $d=64$ the cutoff error fell below $10^{-9}$ for both modes, yet neither mode recorded a hit in the unreduced control. Improving the radial approximation alone did not resolve the search difficulty.

**The differencing radius affects both bias and noise.** For $221$ at $d=64$, reducing the probe radius to one eighth lowered the deterministic endpoint error from 11.346% to 0.109%. The predicted first-step RMS noise before clipping rose from about 87 to 658. With 9,216 shots per probe, the original radius produced 3/48 hits and the smaller radius produced 2/48. The pilot offers no clear evidence of improvement. The small number of hits also limits our ability to detect a difference. The results are specific to these starts, the ten-step rule and this preconditioner.

**Circuit savings have a narrower scope.** At $d=32$ the sparse encoder uses 248 CX gates versus 455 for dense. The sparse depth is already lower at $d=16$. The ideal sampler cannot distinguish the two circuits because they have equal flag probabilities. Noise, connectivity, loading costs and state preparation could change their relative performance. On this host the measured classical optimizer work alone exceeded the scalar solve. No quantum speedup follows.

### Reproduction notes

The archived `data/paths.csv`, `data/counts.csv.gz` and `data/endpoints.csv` share keys for mode, system size, policy and seed. `search.py` generates the sampled paths and `score.py` assigns reference-based labels afterward. `diagnostics.py` and `radius.py` generate the separate controls. `followup.py` saves counts, endpoints and summaries for the radius pilot in `data/pilot_counts.csv.gz`, `data/pilot_runs.csv` and `data/pilot.csv`. `unreduced.py` generates the separate finite-matrix histories and scores in `data/unreduced_counts.csv.gz`, `data/unreduced_runs.csv` and `data/unreduced.csv`. [ANCHORS.md](ANCHORS.md) describes the Aer checks. The angular and radial conventions follow the [qnm package](https://doi.org/10.21105/joss.01683) and [Leaver's continued-fraction method](https://doi.org/10.1098/rspa.1985.0119).
""")

def execute():
    from IPython.core.interactiveshell import InteractiveShell
    from IPython.utils.capture import capture_output
    kernel = InteractiveShell.instance()
    kernel.enable_gui = lambda *args, **kwargs: None
    document = new_notebook(cells=cells, metadata={
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": sys.version.split()[0]},
    })
    for i, cell in enumerate((c for c in document.cells if c.cell_type == "code"), 1):
        with capture_output() as cap:
            result = kernel.run_cell(cell.source, store_history=True)
        if not result.success:
            print(cap.stdout, cap.stderr)
            result.raise_error()
        cell.execution_count = result.execution_count
        assert cell.execution_count == i
        cell.outputs = []
        if cap.stdout:
            cell.outputs.append(new_output("stream", name="stdout", text=cap.stdout))
        if cap.stderr:
            print("stderr", cap.stderr)
            cell.outputs.append(new_output("stream", name="stderr", text=cap.stderr))
        for o in cap.outputs:
            cell.outputs.append(new_output("display_data", data=o.data, metadata=o.metadata))
        assert cell.outputs, cell.id
        print(i, cell.id, len(cap.outputs), cap.stdout[:200], flush=True)
    nb.validate(document)
    return document


if __name__ == "__main__":
    nb.write(execute(), HERE / "Crossover.ipynb")


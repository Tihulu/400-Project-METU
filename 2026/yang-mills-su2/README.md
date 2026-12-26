# The SU(2) lattice gap · Open plaquette chains

**Çağıl Benibol · University of Cologne · 26 December 2026 · Research draft 04**

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/) · [Türkçe](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/?lang=tr) · [21-page note](SU2-Gap-Note.pdf) · [Executed notebook](SU2-Walkthrough.ipynb) · [Python](SU2-Walkthrough.py) · [Code and data](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Does a single positive lower bound hold for every length and every coupling?** This remains open. We consider a straight, open $1\times N$ row of adjacent plaquettes, with Gauss's law at all vertices, unrestricted link spins and $\eta=1$. Put $x=g_0^2$ and $\delta_N=a\Delta_N$. The estimates below concern this geometry. They do not apply automatically to other connected arrangements or to the four-dimensional continuum problem. This working draft has not undergone external peer review and makes no priority claim.

| Domain | Lower estimate | Derivation |
|---|---|---|
| Every $N$, $x\ge10/3$ | $\delta_N\ge291x/400$ | [Separate estimates on horizontal and vertical links](chain/STRONG.md) |
| Every $N$, $0<x\le w_N=10^{-6}N^{-4}$ | $\delta_N\ge5483/5000>1$ | [Localization and the singlet oscillator](chain/WEAK.md) |
| Each **fixed** $N$, every $x>0$ | $\delta_N\ge b_N(w_N)>0$, with $b_N(t)=\frac{3t}{2}\exp(-64N/t^2)(3/5)^{6N+2}$ | [Heat kernel comparison](chain/WEAK.md) · The bound decays with length. |
| Three and four squares, every $x>0$ | $\delta_3\ge3/4$ and $\delta_4\ge1/8$ | [Rotor comparison](chain/RAILS.md) · [215 rational intervals](chain/rails.csv) |
| $N\le5,6,10,20,40,80$, respectively | $\delta_N\ge1/8$ for $x\ge5/8,1,3/2,2,5/2,3$, respectively | [Length extensions](chain/RAILS.md) |

At fixed length the weak-coupling limit can be computed explicitly.

$$
\lim_{x\downarrow0}\delta_N(x)=2\sqrt{2-\cos\frac{\pi}{N+1}},\qquad
\inf_{N\ge1}\lim_{x\downarrow0}\delta_N(x)=2.
$$

Taking the infimum after this limit leaves open the joint infimum over $N$ and $x$. A sequence with gap tending to zero would need $N\to\infty$ and eventually $w_N<x<10/3$. At every fixed $N\ge5$, discarding the interior rung energies leaves the comparison excitation **below the full vacuum energy** for sufficiently small $x$. This explains why improving that subtraction alone cannot settle the problem.

[Length scan and upper estimate](chain/LENGTH.md) · [126 projected spectra](chain/length.csv). At $x=1$ the cutoff $J=1/2$ gap changes from 2.33562920 to 2.28574859 between lengths 4 and 20. At fixed length 4 raising the cutoff to $5/2$ already changes the gap to 2.03535581. At each fixed length the half-spin gap diverges at weak coupling, while the untruncated gap has the finite limit above.

## Earlier estimates and comparisons

| Geometry | Result at $\eta=1$, with $x=g_0^2$ | Evidence and scope |
|---|---|---|
| Two squares sharing one link | $a\Delta_2\ge27/16$ for every $x>0$ | [Proof](two_loop/README.md) · [Rational thresholds](two_loop/intervals.csv) · [84 projected spectra](two_loop/spectra.csv) |
| Finite open rectangular boxes of the three-dimensional cubic lattice containing a square | $a\Delta_\Lambda\ge13x/18$ for $x\ge23/4$ | [Analytic argument](REFINEMENT.md) with all link spins and Gauss constraints at all vertices. The sufficient threshold was 6 in the first estimate. |
| One isolated square | $a\Delta_\square\ge2$ for every $x>0$ | [Separate calculation](one_loop/README.md) with two analytic tails and 112 rational intervals. Adjacent squares share links. |
| One open cube, 18 choices of coupling and cutoff | At $x=0.5$ and $J=3/2$ the fitted state has squared overlap 0.984929 with the projected ground state. Its residual rises from 0.57445 to 2.42481 when omitted spins are included. | [Numerical diagnostic](split/README.md) using a projected exponential and the first omitted shell. It establishes no gap bound. |

For the box argument, the second-order reference reduces the sufficient threshold by 4.17%. At $x=6$, evaluating the smaller invariant radius gives a lower estimate of 5.42570, up from 4.33333. These are rounded evaluations of two inequalities for the same Hamiltonian. They are not measurements of the actual gap.

**Türkçe özet.** Bir kenarı ortak olan kareleri yan yana dizerek açık bir $1\times N$ zinciri inceledik. Her sabit $N$ için tüm bağlaşımlarda pozitif bir alt sınır elde ettik. Bu sınır $N$ büyüdükçe sıfıra yaklaşıyor. $x=g_0^2\ge10/3$ için $a\Delta_N\ge291x/400$ her uzunlukta geçerli. $0<x\le10^{-6}/N^4$ için de $a\Delta_N>1$ bulduk. Tüm bağlaşımlarda üç kare için $3/4$, dört kare için $1/8$ elde ettik. Beş kareden itibaren ortak bağların elektrik enerjisini çıkaran karşılaştırma zayıf bağlaşımda yetersiz kalıyor. Gerçek aralığın kapanıp kapanmadığı bu yolla belirlenemiyor. Hem $N$ hem de $x$ için ortak pozitif bir sabit ve dört boyutlu sürekli kuramın kütle aralığı sorusu açık.

## Reading guide

- **Pages 16–21** cover the chain. Start with the gauge reduction and fixed-length limit, then see the short-chain certificate, failure at five sites, the length-independent strong-coupling argument and cutoff diagnostics. Full proofs and checks are in [chain/](chain/).
- Pages 1–6 of the [note](SU2-Gap-Note.pdf) introduce the conventions, the original bound and the spectra. Pages 7–8 derive the refinement, pages 9–10 treat the isolated square, **pages 11–14 give the two-square derivation** and page 15 examines the cube residual and the remaining limits.
- The [19-step notebook](SU2-Walkthrough.ipynb) needs the full project directory. It rebuilds small examples, verifies the exact endpoint margins, checks all rational interval certificates, and reads larger numerical scans from CSV.
- [Original bound](data/bound.csv) · [Refined bound](data/refined.csv) · [Rational intervals](one_loop/cover.csv) · [Point enclosures](one_loop/certificate.csv) · [Projected vacuum experiments](split/reference.csv)
- [Box spectra](data/boxes.csv) · [Cube spectra](cube_reference/cube.csv) · [Strip spectra](strip/strip.csv) · [Variational runs](vqe/vqe.csv)
- [Single-cube derivation](cube_reference/README.md) · [Strip spin networks](strip/README.md) · [VQE circuit](vqe/README.md)

## Reproduce

To verify the chain estimates with the Python standard library, run **python chain/rails.py**, **python chain/weak.py**, **python chain/strong.py** and **python -m unittest -v chain.test_rails**. The independent reverse audit includes every allowed length in every cell.

To check the two-square certificate with the Python standard library, run **python two_loop/certify_pair.py** and **python two_loop/recheck.py** from the study directory. The second program independently checks the middle interval by reverse rational elimination.

The reference run used Python 3.12.16 on CPU. Create an environment after extracting the archive.

~~~bash
cd yang-mills-su2
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash check.sh
python SU2-Walkthrough.py
~~~

For the interactive notebook, open it in a Jupyter-compatible editor with this environment, or install JupyterLab with `python -m pip install jupyterlab` and run `python -m jupyter lab SU2-Walkthrough.ipynb`. The notebook includes outputs from executing every Python cell. Full scans are optional and replace their corresponding bundled outputs. Use a copy to preserve the original tables.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python bound.py
python refined.py
python one_loop/certificate.py
python one_loop/cover.py
python two_loop/certify_pair.py --build
python two_loop/recheck.py
python two_loop/spectrum.py
python chain/rails.py --build
python chain/length.py
python split/reference.py
python cube_reference/cube.py
python strip/scan.py
python boxes.py
python vqe/cube_vqe.py
python figures.py
python build_site.py
bash check.sh
~~~

The largest sparse diagonalizations can take several minutes. For a small run without touching the supplied tables, try

~~~bash
python cube_reference/cube.py --cutoffs 1 2 --x 1 2 --output quick.csv
python vqe/cube_vqe.py --x 1 2 --out quick-vqe
~~~

Open **index.html** directly to explore the local data. The ZIP download button on the hosted site links to the complete project. Run **python build_site.py** after updating the input tables to refresh the offline copy.

To rebuild the PDF, run `pdflatex SU2-Gap-Note.tex` twice in this directory with a standard TeX Live installation. The two external figure files are included. The diagrams on pages 11 and 16 are drawn in TeX. Text and tables in the note correspond to the supplied parameter grid.

## Conventions and interpretation

Each unoriented spatial square appears once. With the additive constant omitted and $\mathrm{Tr}_{1/2}I=2$,

$$
h_\eta=aH_\eta=\frac{x}{2}\sum_\ell j_\ell(j_\ell+1)-\frac{\eta}{x}\sum_p\mathrm{Tr}_{1/2} U_p .
$$

All numerical spectra use $\eta=1$. The analytic table also covers $\eta=2$. For the latter convention the refined sufficient threshold is $23\sqrt2/4$. In general $h_\eta(x)=\sqrt\eta\,h_1(x/\sqrt\eta)$. The factor multiplying the magnetic term matters when comparing publications.

`bound.py` evaluates the original expression on page 5 and `refined.py` evaluates the refined box formula on page 8. A blank bound means that the estimate is inconclusive. The obstruction column assumes at least one link touches four faces and only refers to the test $M<3$. The single-cube lower bound uses a different argument. The box bounds in **data/** are floating-point evaluations. The separate one-square tables in **one_loop/** use directed rational rounding. Use the exact inequalities in the PDF for formal comparisons.

The spin cutoff $J$ is the largest link spin. The physical energies are the reported dimensionless energies divided by $a$. No lattice spacing in physical units was inferred. The notebook with nineteen executed code cells includes a hypothetical one-loop refinement path. No mass in GeV, infinite-volume extrapolation, or continuum construction follows from the numerical scans.

## Box algorithm at half-spin cutoff

The plaquette operator toggles the four boundary occupations between 0 and 1/2. For open boxes the face boundaries span the cycle space over the binary field. Gaussian elimination gives independent masks. At valence up to five, a singlet has 0, 2 or 4 occupied half-links. At four occupied legs set $S=\epsilon/\sqrt2$, $A_{ijkl}=S_{ij}S_{kl}$ and $B_{ijkl}=S_{ik}S_{jl}$. An orthonormal local basis is $A,(2B-A)/\sqrt3$. All multiplicities are retained. The axis-oriented occupied edge function is $\sqrt2(U\epsilon)_{ab}$. Contract the corner insertions with the old and new singlets. Each of four changed edges contributes $1/\sqrt2$. Reversing two edges cancels their signs. The code builds one triangle and its adjoint.

`boxes.py` supports open boxes with maximum vertex degree five and cycle rank at most 16. The analytic estimate has neither restriction. The solver uses dense diagonalization or sparse Lanczos with a deterministic random start. Residuals measure accuracy in a projected matrix. The difference of two variational upper bounds is not a one-sided estimate of the exact gap.

## Verification

The 69 tests include the chain derivative and oscillator checks, the 215-cell certificate, strong-coupling constants, projected length comparisons, exact rational endpoint arithmetic, the symbolic spin inequality, a sample of 400 spin pairs, the rank-one plaquette trace, face incidence counts, singlet multiplicity, independent full cube spectra, a six-face Haar identity, nested cutoff checks, numerical gradients, replay of optimized variational angles, the refined channel costs, a direct one-shell residual check, Bernstein identities, coverage of 112 isolated-square and 470 two-square intervals, independent elimination, 6j recouplings and weak-coupling integrals. Tests can detect mistakes but cannot replace the mathematical argument. The classical state-vector circuit uses five qubits, 61 Pauli words and 31 angles. No hardware run or quantum advantage is claimed.

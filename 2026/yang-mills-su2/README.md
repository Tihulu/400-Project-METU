# The SU(2) lattice gap · Two coupled plaquettes

**Çağıl Benibol · University of Cologne · 26 December 2026 · Research draft 03**

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/) · [Türkçe](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/?lang=tr) · [15-page note](SU2-Gap-Note.pdf) · [Executed notebook](SU2-Walkthrough.ipynb) · [Python](SU2-Walkthrough.py) · [Code and data](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Two open squares sharing one edge.** With all seven links untruncated and Gauss's law imposed at all six vertices, we obtain the following lower bound at $\eta=1$.

$$
a\Delta_2(x)\ge\frac{27}{16}=1.6875\qquad(x=g_0^2>0).
$$

The [analytic argument](two_loop/README.md) gives $9/7$ by itself. To sharpen the result we bound the infinite spin tail and check 470 contiguous intervals with two exact rational calculations. A [separate spectral experiment](two_loop/SPECTRUM.md) tests the cutoff dependence. The all-coupling result applies to this fixed graph. **The physical continuum question remains open.** This working draft has not undergone external peer review and makes no priority claim.

| Geometry | Result at $\eta=1$, with $x=g_0^2$ | Evidence and scope |
|---|---|---|
| Two squares sharing one link | $a\Delta_2\ge27/16$ for every $x>0$ | [Proof](two_loop/README.md) · [Rational thresholds](two_loop/intervals.csv) · [84 projected spectra](two_loop/spectra.csv) |
| Finite open rectangular boxes of the three-dimensional cubic lattice containing a square | $a\Delta_\Lambda\ge13x/18$ for $x\ge23/4$ | [Analytic argument](REFINEMENT.md) with all link spins and Gauss constraints at all vertices. The sufficient threshold was 6 in the first estimate. |
| One isolated square | $a\Delta_\square\ge2$ for every $x>0$ | [Separate calculation](one_loop/README.md) with two analytic tails and 112 rational intervals. Adjacent squares share links. |
| One open cube, 18 choices of coupling and cutoff | At $x=0.5$ and $J=3/2$ the fitted state has squared overlap 0.984929 with the projected ground state. Its residual rises from 0.57445 to 2.42481 when omitted spins are included. | [Numerical diagnostic](split/README.md) using a projected exponential and the first omitted shell. It establishes no gap bound. |

For the box argument, the second-order reference reduces the sufficient threshold by 4.17%. At $x=6$, evaluating the smaller invariant radius gives a lower estimate of 5.42570, up from 4.33333. These are rounded evaluations of two inequalities for the same Hamiltonian. They are not measurements of the actual gap.

**Türkçe özet.** Bir kenarı ortak iki açık kare için $\eta=1$ normalizasyonunda her $x>0$ değerinde $a\Delta_2\ge27/16$ elde ettik. Bu sonuçta tüm spinler hesaba katılıyor. Analitik karşılaştırma tek başına $9/7$ veriyor. Daha güçlü sınır için 470 bitişik aralığı tam kesirlerle kontrol ettik. İki kare sabit kaldığında fiziksel alan $2a^2$ ile küçülüyor. Açık sınırlı sonlu üç boyutlu kutularda, sınır köşeleri dahil her köşede Gauss yasasını uyguladık. Spin kesimi kullanmadan, $x=g_0^2\ge5{,}75$ için $a\Delta_\Lambda\ge13x/18$ alt sınırını veren bir türetim elde ettik. Tek izole karedeki tüm bağlaşımlar için geçerli sonuç ayrı bir karşılaştırmaya dayanıyor. Kafes aralığı küçülürken $x(a)\to0$ olduğundan, fiziksel birimlerde iki limitte birden geçerli pozitif bir alt sınır gösteremedik.

## Reading guide

- Pages 1–6 of the [note](SU2-Gap-Note.pdf) introduce the conventions, the original bound and the spectra. Pages 7–8 derive the refinement, pages 9–10 treat the isolated square, **pages 11–14 give the two-square derivation** and page 15 examines the cube residual and the remaining limits.
- The [15-step notebook](SU2-Walkthrough.ipynb) needs the full project directory. It rebuilds small examples, verifies the exact endpoint margins, checks all rational interval certificates, and reads larger numerical scans from CSV.
- [Original bound](data/bound.csv) · [Refined bound](data/refined.csv) · [Rational intervals](one_loop/cover.csv) · [Point enclosures](one_loop/certificate.csv) · [Projected vacuum experiments](split/reference.csv)
- [Box spectra](data/boxes.csv) · [Cube spectra](cube_reference/cube.csv) · [Strip spectra](strip/strip.csv) · [Variational runs](vqe/vqe.csv)
- [Single-cube derivation](cube_reference/README.md) · [Strip spin networks](strip/README.md) · [VQE circuit](vqe/README.md)

## Reproduce

To check the new certificate with the Python standard library, run **python two_loop/certify_pair.py** and **python two_loop/recheck.py** from the study directory. The second program independently checks the middle interval by reverse rational elimination.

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

Open **index.html** directly to explore the local data. The ZIP download button on the hosted site links to the complete project. Run **python build_site.py** after updating the four input tables to refresh the offline copy.

To rebuild the PDF, run `pdflatex SU2-Gap-Note.tex` twice in this directory with a standard TeX Live installation. The two external figure files are included. The diagram on page 11 is drawn in TeX. Text and tables in the note correspond to the supplied parameter grid.

## Conventions and interpretation

Each unoriented spatial square appears once. With the additive constant omitted and $\mathrm{Tr}_{1/2}I=2$,

$$
h_\eta=aH_\eta=\frac{x}{2}\sum_\ell j_\ell(j_\ell+1)-\frac{\eta}{x}\sum_p\mathrm{Tr}_{1/2} U_p .
$$

All numerical spectra use $\eta=1$. The analytic table also covers $\eta=2$. For the latter convention the refined sufficient threshold is $23\sqrt2/4$. In general $h_\eta(x)=\sqrt\eta\,h_1(x/\sqrt\eta)$. The factor multiplying the magnetic term matters when comparing publications.

`bound.py` evaluates the original expression on page 5 and `refined.py` evaluates the new formula on page 8. A blank bound means that the estimate is inconclusive. The obstruction column assumes at least one link touches four faces and only refers to the test $M<3$. The single-cube lower bound uses a different argument. The box bounds in **data/** are floating-point evaluations. The separate one-square tables in **one_loop/** use directed rational rounding. Use the exact inequalities in the PDF for formal comparisons.

The spin cutoff $J$ is the largest link spin. The physical energies are the reported dimensionless energies divided by $a$. No lattice spacing in physical units was inferred. The notebook with fifteen executed code cells includes a hypothetical one-loop refinement path. No mass in GeV, infinite-volume extrapolation, or continuum construction follows from the numerical scans.

## Box algorithm at half-spin cutoff

The plaquette operator toggles the four boundary occupations between 0 and 1/2. For open boxes the face boundaries span the cycle space over the binary field. Gaussian elimination gives independent masks. At valence up to five, a singlet has 0, 2 or 4 occupied half-links. At four occupied legs set $S=\epsilon/\sqrt2$, $A_{ijkl}=S_{ij}S_{kl}$ and $B_{ijkl}=S_{ik}S_{jl}$. An orthonormal local basis is $A,(2B-A)/\sqrt3$. All multiplicities are retained. The axis-oriented occupied edge function is $\sqrt2(U\epsilon)_{ab}$. Contract the corner insertions with the old and new singlets. Each of four changed edges contributes $1/\sqrt2$. Reversing two edges cancels their signs. The code builds one triangle and its adjoint.

`boxes.py` supports open boxes with maximum vertex degree five and cycle rank at most 16. The analytic estimate has neither restriction. The solver uses dense diagonalization or sparse Lanczos with a deterministic random start. Residuals measure accuracy in a projected matrix. The difference of two variational upper bounds is not a one-sided estimate of the exact gap.

## Verification

The 47 tests include exact rational endpoint arithmetic, the symbolic spin inequality, a sample of 400 spin pairs, the rank-one plaquette trace, face incidence counts, singlet multiplicity, independent full cube spectra, a six-face Haar identity, nested cutoff checks, numerical gradients, replay of optimized variational angles, the refined channel costs, a direct one-shell residual check, Bernstein identities, coverage of 112 isolated-square and 470 two-square intervals, independent elimination, 6j recouplings and weak-coupling integrals. Tests can detect mistakes but cannot replace the mathematical argument. The classical state-vector circuit uses five qubits, 61 Pauli words and 31 angles. No hardware run or quantum advantage is claimed.

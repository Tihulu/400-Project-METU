# What changes when I derive the Hamiltonian from the metric?

[Türkçe](hamiltonian.tr.md) · [Run the notebook](../notebooks/hamiltonian.ipynb) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/#hamiltonian) · [Python](hamiltonian.py) · [CSV](hamiltonian.csv) · [Grid refinement](shell.csv)

On slide 9 I went straight from the metric to the Hamiltonian. The exponent in my code is $+1/4$. The inverse of the spatial metric has exponent $-4$. Before changing the code I wanted to know which energy I was trying to represent.

I use $G=c=\hbar=1$. The source has mass $M=5$ in model units. I take a spinless probe of mass $m=1$, neglect its backreaction and use signature $(-,+,+,+)$. I start with the geometry of the spatial slice from my “3+0” poster. I also work out what a distant observer would call energy. The two questions have different answers.

**What I compare.** I use the same momentum grid to compare the poster with a spatial kinetic energy at fixed radius. Eq. 12 doubles the poster energy. The inverse metric changes the power of $\psi$. In the shell, a single wavefunction covers many radii and I solve a new eigenvalue problem.

$$
\psi=1+M/(2\rho),\quad H_5^{(d)}=\tfrac12\psi^{1/4}K,\quad T_\Sigma=\psi^{-4}K/m
$$

[Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations) · [Methods and outputs](../docs/model.md#simulation-map)

## 1 · Which radius?

**Equations 1–4 in one notation.** I call the radius defined by the sphere area $R$ and the isotropic radius $\rho$. The angles $\theta,\varphi$ fix a direction. The angular element is $d\Omega^2=d\theta^2+\sin^2\theta\,d\varphi^2$.

$$
\begin{aligned}
(1)\quad ds^2&=-f\,dt^2+f^{-1}dR^2+R^2d\Omega^2,\quad f=1-2M/R,\\
(2)\quad (x,y,z)&=\rho\,(\sin\theta\cos\varphi,\sin\theta\sin\varphi,\cos\theta),\\
(3)\quad ds^2&=-\alpha^2dt^2+\psi^4(dx^2+dy^2+dz^2),\\
(4)\quad d\ell^2&=\gamma_{ij}\,dx^i dx^j,\quad \gamma_{ij}=\psi^4\delta_{ij}.
\end{aligned}
$$

At fixed $t$, I can read off the spatial metric in the last line. The key step from (1) to (3) is $R=\rho\psi^2$, which I derive below.

A sphere has area $4\pi R^2$. To put the spatial metric into isotropic form, match both its angular and its radial term. With $f=1-2M/R$ I get

$$
\frac{dR^2}{f}+R^2d\Omega^2
=\psi^4(d\rho^2+\rho^2d\Omega^2),
\qquad \frac{dR}{R\sqrt f}=\frac{d\rho}{\rho}
\quad (\rho>M/2).
$$

Integration with $R/\rho\to1$ at the chosen infinity gives the following identities. You can check them by differentiating $R$.

$$
\psi=1+\frac{M}{2\rho},\quad R=\rho\psi^2,\quad
\frac{dR}{d\rho}=1-\frac{M^2}{4\rho^2},\quad
\alpha=\frac{1-M/(2\rho)}{\psi},\quad \alpha^2=f.
$$

[Equations 1–3 of the paper](https://arxiv.org/pdf/2112.15508#page=2) require this extra radial transformation. Converting angles to Cartesian coordinates alone leaves the radial coefficient unchanged. The two values $\rho$ and $M^2/(4\rho)$ describe equal-area spheres on opposite sides of the [Schwarzschild bridge](https://arxiv.org/pdf/gr-qc/0612097#page=3). Both have $R\ge2M$. I use $\rho>M/2$ for the exterior time coordinate. The old scan also samples the other side.

## 2 · The spatial kinetic energy

Take a free particle on this Riemannian three-geometry with an auxiliary evolution parameter $\lambda$. Its speed is measured with $\gamma_{ij}=\psi^4\delta_{ij}$. Dots in this section denote $d/d\lambda$.

$$
L_\Sigma=\frac{m}{2}\gamma_{ij}\dot x^i\dot x^j,\quad
p_i=m\gamma_{ij}\dot x^j,\quad
\dot x^i=\frac{\gamma^{ij}p_j}{m}.
$$

$$
H_\Sigma=p_i\dot x^i-L_\Sigma
=\frac{\gamma^{ij}p_i p_j}{2m}
=\psi^{-4}\frac{\delta^{ij}p_i p_j}{2m}.
$$

The inverse has to satisfy $\gamma^{ik}\gamma_{kj}=\delta^i{}_j$. [Kohli, Eqs. 8–11](https://arxiv.org/pdf/1110.6204#page=3), cited in the VQE paper, also prints the fourth root. An overall sign convention cannot make $\psi^{1/4}\psi^4=1$. The spatial calculation answers the question I posed in the poster under an explicit kinetic-energy assumption.

Here is Kohli’s sign convention in my notation, with $\psi=1+M/(2\rho)$ and $\nabla^2=\partial_x^2+\partial_y^2+\partial_z^2$. The minus sign on the spatial part of his spacetime metric carries through to $H_K$. Quantization substitutes $p_i=-i\hbar\partial_i$.

$$
\begin{aligned}
(8)\quad d\ell_K^2&=-\psi^4(dx^2+dy^2+dz^2),\\
(9)\quad H_K&=-\tfrac12\psi^{1/4}(p_x^2+p_y^2+p_z^2),\\
(10)\quad \hat H_K&=+\tfrac12\psi^{1/4}\hbar^2\nabla^2 .
\end{aligned}
$$

For a positive spatial metric I use $+\psi^4\delta_{ij}$. Its inverse carries $\psi^{-4}$ because $\psi^{-4}\psi^4=1$. The sign and the exponent are separate checks.

Use $\chi$ for the wavefunction to keep it distinct from the metric factor $\psi$. The first line is Kohli’s printed (11). The second follows by dividing $\hat H_K\chi=E\chi$ by the factor in (10).

$$
\begin{aligned}
(11)\qquad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{4}\chi,\\
(10)\ \Longrightarrow\quad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{-1/4}\chi .
\end{aligned}
$$

## 3 · What would an observer at infinity measure?

Now I change the clock to Schwarzschild time $t$. For a timelike worldline, $S=-m\int d\tau$ gives the Lagrangian below, where $v^i=dx^i/dt$.

$$
D=\sqrt{\alpha^2-\gamma_{ij}v^iv^j},\quad L_t=-mD,\quad
p_i=\frac{m\gamma_{ij}v^j}{D},\quad
p_i v^i-L_t=\frac{m\alpha^2}{D}.
$$

Eliminate $v$ or solve $g^{\mu\nu}p_\mu p_\nu=-m^2$ on the positive energy branch. This agrees with [Bacchini et al., Eq. 12](https://arxiv.org/pdf/1801.02378#page=5) for zero shift after restoring the particle mass.

Bacchini et al. write their stationary Hamiltonian per unit mass for a massive particle as follows.

$$
H(\mathbf x,\mathbf u)=\alpha\sqrt{\gamma^{jk}u_j u_k+\epsilon}-\beta^j u_j .
$$

Here $\alpha$ converts static proper time to coordinate time through $d\tau=\alpha\,dt$ when the shift $\beta^j$ vanishes. I put $\beta^j=0$, $\epsilon=1$ and $u_j=p_j/m$. Multiplying by $m$ then gives $E_\infty$.

$$
E_\infty=-p_t=\alpha\sqrt{m^2+2mH_\Sigma},\qquad
\Delta E_\infty=E_\infty-\alpha m
=\alpha H_\Sigma+O(H_\Sigma^2/m).
$$

This is a conserved classical energy including rest mass. I subtract the energy of a static particle at the same radius only for a local comparison. At fixed physical momentum $p_{\rm loc}^2=\gamma^{ij}p_ip_j$, the local kinetic energy stays fixed. My old grid instead keeps coordinate momenta fixed. That distinction changes the curve.

## 4 · Can I recover the printed Pauli coefficients?

I use the four points in [Eqs. 9–12](https://arxiv.org/pdf/2112.15508#page=3). With $F_{jk}=e^{2\pi ijk/4}/2$ and $Q=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1)$, the momentum is $P=F^\dagger QF$. I keep the poster’s **overlapping** qubit pairs here.

**Equation 10.** I factored a 2 out of the entries. Squaring this matrix gives the block $B$ used on each pair.

$$
P=\frac{\sqrt\pi}{4\sqrt2}
\begin{pmatrix}
-1 & -1-i & -1 & -1+i\\
-1+i & -1 & -1-i & -1\\
-1 & -1+i & -1 & -1-i\\
-1-i & -1 & -1+i & -1
\end{pmatrix} .
$$

$$
\begin{aligned}
B_x&=B\otimes I_2\otimes I_2,\\
B_y&=I_2\otimes B\otimes I_2,\\
B_z&=I_2\otimes I_2\otimes B .
\end{aligned}
$$

$$
B=P^2,\quad K=\tfrac12(B_{32}+B_{21}+B_{10}),\qquad
c_W=2^{-4}\operatorname{Tr}(WK).
$$

The momentum matrix in Eq. 10 agrees with this Fourier convention. Eq. 11 drops the internal divisions by two from Eq. 5. Its Pauli decomposition in Eq. 12 is consistent with Eq. 11. I parsed the eight numbers in [my old script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L80-L89) as text. No old script runs here.

For this comparison only, set $r=\rho$, $s=\psi^{1/4}/2$ and $B_i=P_i^2$. The three blocks above are $B_{32},B_{21},B_{10}$ in order. The subscripts on $H$ follow the VQE paper.

$$
\begin{aligned}
H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
H_{11}&=s(B_x+B_y+B_z)=2sK.
\end{aligned}
$$

Let $A_i=16 B_i/\pi$. Each line acts on one of the three pairs, in the same order as in the code.

$$
\begin{aligned}
A_x&=2\,\mathrm{XXII}+\mathrm{XIII}+2\,\mathrm{IXII}+3\,\mathrm{IIII},\\
A_y&=2\,\mathrm{IXXI}+\mathrm{IXII}+2\,\mathrm{IIXI}+3\,\mathrm{IIII},\\
A_z&=2\,\mathrm{IIXX}+\mathrm{IIXI}+2\,\mathrm{IIIX}+3\,\mathrm{IIII},\\
H_{12}&=\frac{s\pi}{16}(A_x+A_y+A_z).
\end{aligned}
$$

**Equation 12.** I collected the twelve terms into eight distinct strings. Read from $q_3$ to $q_0$, $I$ leaves a bit alone and $X$ flips it. For instance, $\mathrm{XXII}=X\otimes X\otimes I\otimes I$.

$$
\begin{aligned}
H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\
&+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
&+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\
&+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big].
\end{aligned}
$$

In the 2022 script, `HmtrxP` is $K$. Before the first multiplication, `Hp` is $H_{12}/s=2K$. Multiplying it by $s$ once gives $H_{12}$.

Now I can compare both printed forms with the inverse-metric result on the same grid.

$$
H_5=\tfrac12\psi^{1/4}K,\quad H_{11}=H_{12}=\psi^{1/4}K,\quad
T_{\rm grid}=\psi^{-4}K/m .
$$

All three expressions use a fixed external radius. In the flat limit with $m=1$ they tend to $K/2,K,K$. The last is a local coefficient check. It ignores spatial variation across the wavefunction.

## 5 · The same 16 amplitudes at every radius

I diagonalized each matrix separately for the original 39 radii and extended the scan to 10. Only the diagnostic column called loop_min carries previous scale factors. The exact minimum of $K$ is $k_0=\pi/16$. For $\rho>M/2$ I also evaluate the relativistic dispersion at this momentum. The table leaves that column blank everywhere else.

$$
E_5=\psi^{1/4} k_0/2,\quad E_{12}=2E_5,\quad
T_0=k_0/(m\psi^4),\quad E_{\infty,0}=\alpha\sqrt{m^2+2mT_0}.
$$

| $\rho$ | $R$ | $E_5$ | $E_{12}$ | $T_0$ | $E_{\infty,0}$ |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 36.45 | 0.18818428 | 0.37636856 | 0.00000591 | — |
| 1 | 12.25 | 0.13428172 | 0.26856345 | 0.00130845 | — |
| 2.5 | 10 | 0.11675014 | 0.23350027 | 0.01227185 | — |
| 3 | 10.08333 | 0.11423791 | 0.22847582 | 0.01738058 | 0.09247565 |
| 5 | 11.25 | 0.10864824 | 0.21729649 | 0.03878509 | 0.34602026 |

From 1 down to 0.2 my poster curve rises by 40.1% while the spatial value falls by a factor of 221.3. On this branch the spheres grow as $\rho$ decreases. A fixed coordinate grid samples smaller physical momenta. Neither trend indicates a failure of quantum mechanics.

## 6 · Would VQE notice the change?

For each positive multiple of $K$ I can reuse the same variational state. I optimize four $R_y$ angles once with ideal Qiskit statevectors. I then score that state for all three matrices at every point. A pair needs the $X$ signs $(+,-)$ to reach zero. With four qubits I can satisfy the outer two pairs, leaving the middle term at $\pi/8$. Give the three axes two qubits each and all three terms can vanish. That six-qubit control explains why changing the coefficient alone cannot give a universal, positive ground energy.

$$
E(\theta)=\langle 0000|U^\dagger K U|0000\rangle,\qquad
K_6=\tfrac12(B\otimes I_4\otimes I_4+I_4\otimes B\otimes I_4+I_4\otimes I_4\otimes B).
$$

## 7 · Let the wavefunction sample the geometry

I now choose the minimal Laplace–Beltrami kinetic operator, with the volume measure of the spatial metric. Multiplication by a varying coefficient and differentiation generally do not commute. The divergence form fixes an ordering and makes the operator symmetric with the chosen walls.

$$
\hat H_\Sigma=-\frac{1}{2m\sqrt{\gamma}}\partial_i
(\sqrt{\gamma}\gamma^{ij}\partial_j)
=-\frac{\psi^{-6}}{2m}\nabla\cdot(\psi^2\nabla),\qquad
dV=\psi^6 d^3x .
$$

In the exterior let $ds=dR/\sqrt{1-2M/R}$ measure proper radial distance. The metric becomes $ds^2+R(s)^2d\Omega^2$ on the slice. For the s wave write $\Phi=u(s)Y_{00}/R(s)$. The squared norm reduces to $\int \lvert u\rvert^2 ds$. Since $R'=\sqrt f$ and $R''=M/R^2$, the radial operator is

$$
\frac1{R^2}\frac{d}{ds}\left(R^2\frac{d}{ds}\frac{u}{R}\right)
=\frac1R\left(u''-\frac{R''}{R}u\right),
\qquad H_u=\frac1{2m}\left[-\frac{d^2}{ds^2}+\frac{M}{R(s)^3}\right].
$$

I chose two reflecting walls with $u=0$ at $R_a=2.5M$ and $R_b=6M$ to get a discrete test spectrum. Both are outside the horizon. The walls, their separation and $m$ matter. Vary them with the shell function. This is a new boundary-value problem. The number in the next section cannot be subtracted from the poster energy as an error estimate.

$$
s(R)=\sqrt{R(R-2M)}+2M\operatorname{arcosh}\sqrt{R/(2M)},\quad
L=s(R_b)-s(R_a),\quad h=L/(N+1).
$$

## 8 · Two coordinate grids, one shell

As a check, on an independent uniform $R$ grid I discretize the flux at the midpoints with weight $w=R^2/\sqrt f$. Writing $A\Phi=E W\Phi$ I diagonalize $W^{-1/2} A W^{-1/2}$. The proper-distance grid uses the second difference for $u$. Both calculations use the same physical walls. For a flat s wave I keep the same proper length $L$.

$$
-\frac{1}{2m}\partial_R(R^2\sqrt f\,\partial_R\Phi)=E w\Phi,\quad
E_{\rm flat}=\frac{\pi^2}{2m L^2}.
$$

At 1,024 interior points I get 0.0079056764 and 0.0079056801. Their difference falls by about four when I double the resolution. The result is about 4.62% above the flat value 0.0075565903 for this width. This small, positive shift is consistent with the positive $M/R^3$ term.

## 9 · A VQE that can change the radial profile

On the 16-site shell I mix the first two sine modes of the flat box. A rotation on qubit 0 followed by the discrete sine transform builds the state. I evaluate all 31 Pauli terms on an ideal statevector and minimize over one angle. The dense sine gate is convenient for this small check. I make no efficiency claim.

$$
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{\pi jk}{17},\qquad
u_\theta=\cos(\theta/2)S_1+\sin(\theta/2)S_2,\qquad 1\le j,k\le16.
$$

A direct two-mode projection checks the optimizer. The VQE gives 0.0078842298, about $5.41\times10^{-8}$ above the exact 16-site minimum of 0.0078841756. Refining the grid changes the answer by about $2.15\times10^{-5}$. For this example the grid matters more than the remaining variational error.

## What I can conclude

My VQE can solve the matrix I give it. It cannot tell me which metric, clock, register layout or boundary condition I meant. The factor of two is an algebraic discrepancy between the printed equations. The fourth root requires a separate physical justification. I have not established which expression the authors used in each plotted run.

Neither of my particle calculations predicts a Hawking flux. In the [separate radiation calculation](https://tihulu.github.io/400-Project-METU/#hawking) I use a propagating field, an open scattering problem and a thermal occupation as input. A stationary state between reflecting walls cannot test information loss in evaporation.

## Repeat the calculation

From the root of the full checkout in a Python 3.12 environment. The two tables go to the output directory. The script prints the ideal VQE check.

~~~bash
python -m pip install -r reproduction/requirements.txt
python further/hamiltonian.py --out results
python -m unittest discover -s further -p test_hamiltonian.py
~~~

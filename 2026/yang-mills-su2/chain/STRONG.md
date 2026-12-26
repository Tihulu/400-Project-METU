# Strong coupling on any finite open strip

Consider a strip of $N\ge1$ elementary squares, with $N+1$ vertical rungs and $2N$ horizontal rails. No links are identified. Impose Gauss's law at every vertex, with no external charges. In normalized Haar measure let $D$ be the sum of the electric Casimirs on all $3N+1$ links, each with eigenvalue $c_j=j(j+1)$ in spin $j$. With each face counted once, $\chi_p=\operatorname{Tr}_{1/2}U_p$ and $x=g_0^2>0$, use

$$
h=aH=\frac{x}{2}D-\frac{\eta}{x}\sum_p\chi_p,\qquad \eta>0.
$$

**Proposition for review.** In the full gauge-invariant space, uniformly in the number of squares,

$$
x\ge\frac{10}{3}\sqrt\eta
\quad\Longrightarrow\quad
a\Delta_N\ge
\frac{x}{2}\left[3-\frac{12\eta}{x^2}
-\frac{93}{200}\left(\frac{100\eta}{9x^2}\right)^2\right]
\ge\frac{291}{400}x.
$$

At $\eta=1$, the threshold gives $a\Delta_N\ge97/40$. This is a sufficient coupling range. Section 6 explains why the particular norm argument loses control at small $x$.

## 1. Local norms and the vacuum equation

Orient links from even to odd vertices. Expand invariant functions in Peter–Weyl blocks

$$
f=\sum_{\mathbf j}\operatorname{Tr}\big(B_{\mathbf j}R_{\mathbf j}(U)\big),
\qquad R_{\mathbf j}=\bigotimes_\ell D^{j_\ell}(U_\ell).
$$

Here $B_{\mathbf j}$ includes the Fourier dimension factor. Write $b_{\mathbf j}=\|B_{\mathbf j}\|_1$ for its trace norm, $\|f\|_{\mathcal A}=\sum b_{\mathbf j}$, and $E_{\mathbf j}=\sum_\ell c_{j_\ell}$. Nonempty support has no degree-one vertex by the singlet rule. It contains a cycle of length at least four, so $E_{\mathbf j}\ge3$. For each link $i$ define

$$
(M_i,N_i)(f)=\sum_{\mathbf j:j_i>0}(E_{\mathbf j},\theta_{j_i})\,b_{\mathbf j}(f),
\qquad \theta_j=\frac{8c_j}{2j+1}.
$$

Use separate maxima on rungs and rails, giving $M_V,M_H,N_V,N_H$. In this notation $N_i$ is a norm component, while $N$ alone is the strip length.

Write $D=-\sum_{\ell,a}(X_\ell^a)^2$ and $\Gamma(f,g)=\sum_{\ell,a}(X_\ell^a f)(X_\ell^a g)$. Let $P$ remove the constant Haar component and $F=D^{-1}P\Gamma$. Seeking the ground state as $\exp u$ with real Haar-mean-zero $u$ reduces the eigenvalue equation to

$$
u=u_0+F(u,u),\qquad u_0=t_0\sum_p\chi_p,\qquad t_0=\frac{2\eta}{3x^2}.
$$

Indeed $e^{-u}D(e^u)=Du-\Gamma(u,u)$, and a fundamental square has energy 3. Its Fourier trace norm is 4. More generally the spin-$j$ character on a square has norm $(2j+1)^2$, since the coefficient is an outer product of two vectors, each a tensor product of two unnormalized maximally entangled pairs of dimension $2j+1$. The alternating orientation ensures this form. Thus $M_V(u_0),N_V(u_0)\le A=24t_0=16\eta/x^2$ and $M_H(u_0),N_H(u_0)\le A/2$.

## 2. A gradient on a shared link

Here are the channel estimates used below, with details also in [the earlier Fourier analysis](../REFINEMENT.md). If spin $j>0$ occurs on a link $uv$, the other edges at each endpoint carry total spin at least $j$. For every neighbor of $u$ other than $v$, its remaining edges carry total spin at least the spin on its link to $u$. This third collection is disjoint from both endpoint stars by bipartiteness and simplicity. Since $c_j\ge3j/2$,

$$
E_{\mathbf j}\ge c_j+\frac92j,\qquad
\frac{\theta_j}{E_{\mathbf j}}\le
\frac{8(j+1)}{(2j+1)(j+11/2)} .
$$

The right side decreases from 1 at $1/2$ to $32/39$ at 1. For an anchor of spin $1/2$ outside a single fundamental square block, there are at least five occupied edges and the ratio is at most $3/(15/4)<32/39$. Indeed four occupied edges must form a square with all spins equal.

For a pair of invariant Fourier blocks with spins $j,k>0$ on the gradient link, abbreviate

$$
p_t=\frac{2t+1}{(2j+1)(2k+1)},\qquad
z_t=\frac{c_t-c_j-c_k}{2},\qquad U=\frac{c_j\theta_k}{6}.
$$

The cost of the gradient in output spin $t=|j-k|,\ldots,j+k$ is at most $p_t|z_t|$ times the input trace norms. To see this, a nonzero left or right singular vector of an invariant coefficient is a singlet at all vertices on its corresponding sublattice. Its one-link reduced density is proportional to identity. For a product of two such vectors the squared projection onto spin $t$ is therefore $p_t$. The gradient inserts the spin dot product, of eigenvalue $z_t$ up to sign. Decomposing the other links gives mutually orthogonal projections. The sum of the rank-one compressed trace norms is at most $p_t$ by Cauchy–Schwarz on the two vectors. Summing the singular values gives the stated estimate. The diagonal compression is valid because only diagonal blocks contribute to the trace, and SU(2) tensor products on each link are multiplicity free.

Put $Z=\sum_t p_t|z_t|$. The following bounds hold.

- $Z\le U$. For $j=1/2$ the two channels give equality. For $j\ge1$ use $\sum p_t z_t^2=c_jc_k/3$, from the normalized trace of the squared dot product, and $\theta_k^2\ge12c_k$. In fact $Z\le U/\sqrt2$ when $j\ge1$.
- If $k=1/2$, then $Z/U=2/(2j+1)$ by symmetry, at most $2/3$ when $j\ge1$.
- In an $N_i$ output estimate for $F$, the factor $\theta_{j_i}/E_{\mathbf j}$ for the **output** block reduces the budget to $\beta U$ where $\beta=71/78$. In detail, an exceptional fundamental square output requires $t=0$ or $1/2$. Such channels together cost at most $U/2$. When $j=1/2$ this follows by substitution at $k=1/2,1$, the only possibilities. When $j\ge1$ at most one such channel exists by parity and $p_t\le1/3$, so its cost is bounded by $\sqrt{p_t c_jc_k/3}\le U/2$. The remaining channels receive the factor $32/39$, giving $\beta=(1+32/39)/2$. The previous large-spin bounds also apply because the output ratio never exceeds 1.

For $M_i(F)$ the factor $E_{\mathbf j}$ simply cancels $D^{-1}$. For $\|\Gamma\|_{\mathcal A}$ use the same unweighted costs without requiring an output anchor.

## 3. Two kinds of anchor

An essential property of a single row is that the total electric energy of **spin-half rungs** in any block is at most the energy of all rails. At each endpoint of such a rung the incident rail spins must sum to at least $1/2$ and therefore cost at least $3/4$. Sum over both ends and every such rung. A rail occurs at most twice.

Use the following caps for a correction $w$,

$$
(r,d,b,c)=\left(\frac{17}{25},\frac{87}{200},\frac{57}{100},\frac{9}{25}\right),
\qquad m=\frac{b+c}{2}=\frac{93}{200}.
$$

Define $\|w\|_*$ as the largest of $M_V/r,M_H/d,N_V/b,N_H/c$. Consider $\|w\|_*\le1$. At a fixed output anchor, count pairs of input blocks first through all blocks of the first input that contain the anchor. For a given first block, sum over the second input at each possible gradient link. In units of the first spin's $c_j/6$, the resulting costs are bounded as follows.

| Second input | Spin-half rung | Other rung | Rail | Average cost at most |
|---|---:|---:|---:|---:|
| $u_0$ | $A$ | $2A/3$ | $A/2$ | $3A/4$ |
| $w$ | $b$ | $b/\sqrt2$ | $c$ | $m$ |

The averaging weights are the first block's Casimirs. Pair each spin-half rung contribution with an equal amount of rail energy using the incidence inequality just proved. Unpaired rails have the smaller cost. For $N_i$ output the average column gains the factor $\beta$. In the two columns for spin-half rungs and rails use the channel discount. For the remaining rungs use $2/3\le3\beta/4$ and $b/\sqrt2\le\beta m$ directly. There is no double use of the discount.

The second charge handles pairs where the first block omits the anchor. The second block must contain it. Reverse the two inputs. When this anchored block is $w$, the table's average bounds still hold after enlarging to all gradient links. When it is $u_0$, the anchor cannot be the gradient link. A rung anchor leaves one rung and two rails in a square. A rail anchor leaves two rungs and one rail. Each square link carries one quarter of its electric energy. Thus the two charges together bound $2F(w,u_0)$ in $M_V,M_H$ by the components of

$$
L=\frac{A}{3}\left(\frac{3r}{4}+\frac{b+2c}{4},\
                    \frac{3d}{4}+\frac{2b+c}{8}\right).
$$

In $N_V,N_H$ the bounds are $\beta L$. Applying the two charges to $F(w,w')$ with both inputs in the unit ball gives $Q=(r,d)m/3$ and $\beta Q$.

## 4. The source and the contraction

Set $B=A^2/12=48t_0^2$. The constant term $F(u_0,u_0)$ has $M$ bounds $S=B(1,11/16)$ and $N$ bounds $T=B(33/52,127/312)$. Here are the complete costs before multiplication by $t_0^2$. The common link of distinct squares is $e$.

| Ordered pair and output | Rung anchor cost | Rail anchor cost | Output ratio for $N$ |
|---|---:|---:|---:|
| Same square | $2\cdot9$ | $9$ | $2/3$ |
| Distinct, anchor $e$ | $2\cdot3$ | $0$ | $32/39$ |
| Distinct, anchor elsewhere, spin 0 at $e$ | $4\cdot3$ | $4\cdot3$ | $2/3$ |
| Distinct, anchor elsewhere, spin 1 at $e$ | $4\cdot3$ | $4\cdot3$ | $6/13$ |

For equal squares $P\Gamma(\chi_p,\chi_p)=-\chi_{1,p}$ by the character product and the Casimirs, with cost 9. Distinct adjacent squares each give $4^2(3/16)=3$ per channel. If the common link is the anchor, only spin one remains there. Otherwise at most two unordered adjacent pairs contain the anchor. All counts can only fall at the boundary.

The map $w\mapsto F(u_0+w,u_0+w)$ has componentwise bounds on $\|w\|_*\le z$ given by

$$
q(z)=(S+Lz+Qz^2,\ T+\beta Lz+\beta Qz^2).
$$

Bilinearity gives derivative bounds $q'(z)$ for a unit increment. At the endpoint $A_*=36/25$, let $R=(r,d,b,c)$. Direct rational arithmetic gives

$$
R-q(1)=\left(\frac{11}{5000},\frac{87}{40000},\frac{257}{390000},\frac{3971}{1040000}\right),
$$

$$
R-q'(1)=\left(\frac{87}{1250},\frac{1071}{20000},\frac{701}{48750},\frac{6647}{520000}\right).
$$

The largest normalized derivative is $54173/55575<1$. For $A\le A_*$ take $z=(A/A_*)^2$. Since $S,T$ scale as $A^2$, $L$ as $A$ and $Q$ is constant, the map sends the radius-$z$ ball into itself with the same contraction bound.

On each finite graph the real invariant Haar-mean-zero space with finite $\|w\|_*$ is complete. Indeed $\max_i M_i\le\|Dw\|_{\mathcal A}\le(3N+1)\max_i M_i$, and $N_i\le M_i$. This comparison is needed only for regularity. Absolute summability with weight $E_{\mathbf j}$ controls two derivatives. The fixed point gives a positive eigenfunction $e^{u_0+w}$, smooth by elliptic regularity. Its ground-state transform has form $\int e^{2u}|\nabla f|^2$ and the compact connected group product gives a unique vacuum.

## 5. The gap

For an excitation $e^u f$ in the physical space let $\lambda$ be its gap in $2h/x$ units. The quotient is smooth and invariant, so weighted absolute convergence holds on the fixed finite graph. Its equation is $(D-\lambda)f=2\Gamma(f,u)$. The first charge in Section 3 without an output anchor gives

$$
6\|\Gamma(f,u)\|_{\mathcal A}
\le (3A/4+m z)\|Df\|_{\mathcal A}.
$$

For $\lambda<3$, removal of the Haar constant bounds the norm of the left side of the transformed equation below by $(1-\lambda/3)\|Df\|_{\mathcal A}$. Since $f$ is nonconstant this yields $\lambda\ge3-3A/4-mz$, also immediate for $\lambda\ge3$. Multiplication by $x/2$ gives the proposition.

## 6. Why the same drift test loses control at weak coupling

At $\eta=1$ let $\mathcal E_0$ be the vacuum energy after adding $2N/x$ to $h$. Use the product of the one-square trials $\exp(\sqrt2\,y_p/x)$ where $y_p=\chi_p/2$. Conditional on all links except the top rails, the face holonomies are independent Haar variables because each top rail belongs to just one square. The off-diagonal gradient terms on shared rungs integrate to zero. Indeed, for each differentiated face factor $\phi_p$, the integral of $\phi_p X\phi_p$ over its top rail is half the derivative of a constant squared norm. Diagonal terms reduce to independent one-square expectations.

For completeness the one-square squared trial has density proportional to $\sqrt{u'(2-u')}\exp(-tu')$ in $u'=1-y$, with $t=2\sqrt2/x$. Integrating the derivative of $u'$ times that density gives $d=\langle u'\rangle\le 3/[2(t+1/4)]$. Integrating the derivative of $(1-y^2)^{3/2}e^{ty}$ gives $t\langle1-y^2\rangle=3(1-d)$. The single trial energy $3\sqrt2/4+(2/x-3\sqrt2/4)d$ is therefore at most $3/\sqrt2-7x/12$ for $0<x\le\sqrt2$.

Now take $u$ to be the true ground-state logarithm at any such $x$. Integrate its equation against **unweighted** Haar measure. Since $\int Du=0$ and each fundamental trace has zero mean,

$$
\int\Gamma(u,u)=\frac{4N}{x^2}-\frac{2\mathcal E_0}{x}
\ \ge N\left(\frac{4}{x^2}-\frac{3\sqrt2}{x}+\frac76\right).
$$

Plancherel gives $\int\Gamma(u,u)=\sum_{\mathbf j} E_{\mathbf j}\|B_{\mathbf j}\|_{\rm HS}^2/\prod_\ell(2j_\ell+1)$. Every nonconstant block has product dimension at least 16 and $\theta_j^2\ge12c_j$. Bounding the Hilbert–Schmidt norm by the trace norm, then the sum of nonnegative squares by the square of the sum, gives

$$
\int\Gamma(u,u)\le\frac{1}{192}\sum_i N_i(u)^2
\le\frac{N}{96}\big[N_V(u)+N_H(u)\big]^2 .
$$

Consequently $(N_V(u)+N_H(u))/2\ge\sqrt{24(4/x^2-3\sqrt2/x+7/6)}$. The expression under the radical decreases up to $x=6/5$, where replacing $\sqrt2$ by $17/12$ still gives a value greater than 9. Neither the maximum nor the arithmetic mean of these two whole-vacuum norms can be less than 3 throughout $0<x\le6/5$. This obstruction concerns the norm comparison alone. The true gap may stay positive.

## Reproduction

From the project directory run **python chain/strong.py** to verify the rational inequalities. Run **python -m unittest -v chain.test_strong** for incidence enumeration, low-spin channel checks, the endpoint margins and scaling. The exact function **strong.exact_bound** returns a fraction, while **strong.bound** returns a floating-point illustration. Outside the stated domain both return **None**.

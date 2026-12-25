# Translation-invariant Gibbs laws and the transported electric spectrum

This supplement extends [the periodic estimate](proof.md) to all translation-invariant Wilson Gibbs laws on $\mathbb Z^4$. We use the same $SU(3)$ action, field $F_{12}$, transporter $H_n$, normalization and Maxwell kernel $K(n)$. All equation numbers without the prefix S refer to that proof.

## S1. Result

For any translation-invariant Gibbs law $\mu$ at $b\ge1$, define $p_\mu,C_\mu$ by the formulas for $p_M,C_M$ with expectation in $\mu$. There is a constant independent of $\mu,b,n$ such that
$$
 \left|b(1-p_\mu)-\tfrac23\right|
 + \sup_{n\ge0}|C_\mu(n)-K(n)|\le C b^{-1/2}. \tag{S1}
$$
This holds in every ordered pair of distinct coordinate directions, without imposing permutation symmetry on $\mu$. In particular, at fixed $b$, any two such laws have plaquette means differing by at most $2Cb^{-3/2}$. This leaves a possible spread at fixed coupling and does not assert that a centered free-box limit is translation invariant.

At every $b>0$ there is a finite positive measure $\nu_\mu$ on $[0,1]$ with
$$
 -C_\mu(n)=\int_{[0,1]}\lambda^{n-1}\,d\nu_\mu(\lambda)\quad(n\ge1),
 \qquad
 \int_{[0,1]}\frac{d\nu_\mu(\lambda)}{1-\lambda}\le C_\mu(0)/2. \tag{S2}
$$
Use $0^0=1$ and write $\rho_\mu$ for its image under $E=-\log\lambda$, with $E=+\infty$ at zero. Uniformly over the laws, for every fixed $0\le u<v<\infty$, along $n\to\infty$ with $n=o(b^{1/8})$,
$$
 n^4\rho_\mu([u/n,v/n])\longrightarrow
                     \frac{v^4-u^4}{24\pi^2}. \tag{S3}
$$
For large $b$ the measure has positive mass at finite energy. Its lower spectral edge is at most $C' b^{-1/8}$. These assertions concern **the transported electric field only**. The transfer space used for (S2) includes functions of the aligned arrays carrying a color index. A straight transporter joins the insertions in the gauge-invariant correlation. No assertion about a neutral physical mass gap follows.

## S2. Crossing positivity without a finite-volume hypothesis

We detail the cut argument adapted from [Jinbo Zhang, #4243, “Coordinate reflections in translation-invariant states”](https://github.com/powerofjinbo/wilson-perimeter/blob/38a7c57fc115c9e8701e7adc8912a5fde8c98c05/submission/wilson_perimeter.tex). A Gibbs law obeys the finite-set conditional Wilson resampling equations. A Haar substitution in these equations makes it invariant under every finite vertex gauge change.

Choose any axis as time. In a finite interval take $g_{k,z}$ to be the time-line transporter from a reference slice at spatial position $z$ to $(k,z)$. Set $X_{k,zw}=g_{k,z}U_{(k,z),(k,w)}g_{k,w}^{-1}$. The law is invariant under common spatial frame changes at the reference vertices. Averaging the test over these frames shows that its expectation is independent of the reference slice, since a change of reference acts pointwise by a common frame change. Hence the aligned arrays have a stationary joint law on every finite set of columns. When resampling any finite patch of spatial links, first fix all other original links, including all time links. The translations into these frames are now fixed and preserve Haar measure separately. Neighboring aligned slices interact through the product of the factors $k(x,y)=\exp(b\operatorname{ReTr}xy^\dagger)$ of Section 2 of the main proof.

For a finite set $J$ of spatial links put $K_J(x,y)=\prod_{e\in J} k(x_e,y_e)$. The two cut denominators on a patch are
$$
 D(x,y)=K_J(x,y) \quad(h=1),\qquad
 D_R(x,y)=\int K_J(x,z)V_R(z)K_J(z,y)\,dz\quad(h=2).
$$
Here $x,y$ are $h$ steps apart. In the second case $z$ consists of the middle links on $J$, $V_R$ is the product of all spatial weights touching this middle patch, and $R$ denotes the needed exterior middle links, possibly enlarged by any finite selection in the same middle slice outside $J$. Integration is against product Haar probability.

**Cut rule.** For a continuous real kernel $M_R(x,y)$ which is positive semidefinite for each $R$,
$$
                 \mu[M_R(x,y)/D_R(x,y)]\ge0. \tag{S4}
$$
For a skew kernel this expectation vanishes. In the bond case omit $R$. Division is pointwise. Common spatial gauge averaging preserves the hypotheses and the expectation, and turns the quotient into a gauge-invariant cylinder $w$ in the original links.

First suppose that $M_R$ is polynomial of bounded degree in the real matrix entries of $x,y$, with continuous parameter coefficients. As an integral operator $K_J$ preserves each bounded-degree polynomial space by the substitution $y_e=x_e h_e$. It is strictly positive there. Indeed its exponential series is a sum of outer products of real monomials with positive coefficients, and vanishing of all these moments implies that a polynomial is orthogonal to itself. Thus each polynomial is $K_J q$ for another polynomial. The inequality $|\langle K_J q,f\rangle|\le\|q\|_2\|K_J f\|_2$, together with $K_J^2\preceq\|K_J\|K_J$ or $D_R\succeq(\min V_R)K_J^2$, gives
$$
 |\langle f,M_R g\rangle|\le A\langle f,D_R f\rangle^{1/2}
                               \langle g,D_R g\rangle^{1/2}
$$
uniformly in $R$ for this fixed patch. On the completion in the $D_R$ seminorm the perturbation is a bounded positive or skew-adjoint operator. The relative bilinear norm of $D_R-t M_R$ is therefore at most $q(t)=1$ for positive $M_R$ and $0\le tA\le1$, or $q(t)=\sqrt{1+t^2A^2}$ in the skew case. Take $t$ small enough that $1-tw>0$.

Use a free cylinder of spatial side $m$ and time length $hL$. In each slab of height $h$ place $p_m\ge c m^3$ translates of the cut on a sparse spatial grid, away from the sides, with disjoint supports within each cut and no middle spatial face touching two patches. Let $W$ be the product of $1-tw$ at all placements. The unperturbed one-step transfer is $T_m=vK_{\rm all}v$ with $v$ the square root of the full spatial weight. In the free cylinder the time links integrate out in the aligned frame. The perturbed slab operator $S$ satisfies $\|S\|\le q(t)^{p_m}\|T_m\|^h$. For $h=1$ tensor the relative form bounds before multiplying by $v$ on each side. For $h=2$ first fix the middle exterior. The middle patches integrate separately to $D_R-tM_R$, all remaining outer crossing factors form a rank-one kernel at that exterior, and the leftover middle weights are positive scalars. Tensor the relative estimates and then use Cauchy–Schwarz in the exterior integral. The two unperturbed quadratic forms integrate to those of $T_m^2$.

The free expectation of $W$ is $\langle v,S^L v\rangle/\langle v,T_m^{hL}v\rangle$. The compact positive $T_m$ has a nonnegative normalized top eigenvector by its pointwise positive kernel. Keeping that term in the denominator bounds the log expectation by $Lp_m\log q(t)+C_m$, with $C_m$ independent of $L$. The DLR conditional law on the cylinder differs by boundary interactions of oscillation at most $C_b(m^3+Lm^2)$. For a positive weight this same bound controls the increase of its log expectation, uniformly in the exterior. Jensen and translation invariance give
$$
 Lp_m\,\mu\log(1-tw)\le Lp_m\log q(t)+C_m+C_b(m^3+Lm^2).
$$
Divide by $Lp_m$, send $L$ to infinity and then $m$ to infinity. The right derivative at zero gives (S4), and both signs of $t$ give zero for skew kernels. To remove the polynomial restriction, approximate a positive kernel by $\sum_{i,j}p_i(x)M_R(x_i,x_j)p_j(y)$ using a partition of unity on a fine net, then uniformly approximate the real $p_i$ by polynomials. This preserves positivity. Antisymmetrize polynomial approximants for skew kernels. The denominator has a positive minimum on the fixed compact patch. No uniform estimate on the polynomial relative norms is required.

## S3. Reflection at every depth

For either a bond or a site, list the two sets of arrays outward from depth zero, with a shared depth-zero array for a site. For real continuous cylinders $F,G$, expectation of $F$ on the left times $G$ on the right is a symmetric positive semidefinite form. We give the depth reduction since adjacent-array positivity alone does not give this assertion.

For a bond at depth zero use (S4) with $K_J(x,y)F(x)F(y)$ and the skew numerator $K_J(x,y)(F(x)G(y)-G(x)F(y))$. For a site at depth at most one integrate its middle patch on $J$ containing the tested links. The diagonal numerator is
$$
 \int V_R(z)[K_J(x,z)F(z,x)] [K_J(y,z)F(z,y)]\,dz
$$
over $D_R$. This is positive semidefinite. Exchanging the tests in the bilinear expression gives a skew difference.

At maximal depth $r\ge2$ let $J$ contain all outermost tested links. Conditionally integrate the links $x$ on $J$ one layer inward on each side. The two patches do not interact. With $z$ the outermost $J$ links, the one-side weight is proportional to $K_J(x,z)H(x,\xi)$, where $\xi$ is retained at depths at most $r-1$ on that side. The factor $H$ is continuous and bounded above and below by positive constants. Approximate the unnormalized integral of $F(x,z,\xi)$ against that weight uniformly in $z,\xi$ by $\int K_J(x,z)p(x,\xi)\,dx$. This is possible by polynomial approximation in $z$ with continuous parameter coefficients and inversion of $K_J$ on polynomials. Replace the test on both reflected copies by $p(x,\xi)/H(x,\xi)$. Conditional normalizers have a fixed positive lower bound and the conditional averages converge uniformly, so their products converge. This reduces the depth.

For a bond at depth one the two integrated patches $x,y$ are adjacent, with conditional weight proportional to
$$
 K_J(x,z)H(x,\xi)K_J(x,y)H(y,\zeta)K_J(y,w).
$$
In the conditional numerator only, approximate the middle kernel by a finite sum $\sum_l p_l(x)p_l(y)$ from its exponential series. For each term absorb $p_l$ into the tests and apply the preceding separate integral approximation. The resulting terms have the form
$\mu[F_l(x,\xi)G_l(y,\zeta)/K_J(x,y)]$
since division cancels the original crossing in the numerator. On enlarging to a patch $J'$ containing the new supports, the numerator over $K_{J'}$ gains the positive semidefinite symmetric factor $K_{J'\setminus J}$. Apply (S4) to the diagonal and to the skew difference. First take the separate approximation errors to zero for the fixed finite sum, then take the kernel truncation error to zero for the original bounded tests. The conditional normalizer stays unchanged throughout. This proves the assertion, also for complex tests by sesquilinear extension.

In the site form with reflection $\theta$ at zero, quotient by null vectors and complete. The forward step $T$ on future cylinders is symmetric and nonnegative by the two reflections and stationarity. Iterating $\|[F\circ\tau^s]\|^2\le\|[F]\|\|[F\circ\tau^{2s}]\|$ and using boundedness of the cylinder proves contractivity before quotient, hence well-definedness and a positive selfadjoint contraction on the completion. We do not restrict the arrays to gauge-invariant tests.

## S4. Substitutions in the main proof

* For (3), (S4) on one bond supplies the deleted form with denominator $k$. It is positive on real vector-valued features by summing components and taking uniform finite-dimensional approximations on the compact set of arguments. Its Cauchy–Schwarz inequality with the two shifted Gaussian features in Section 2 gives the same moment-generating bound. For (4) the identity is pointwise up to its controlled remainder.
* For the thin rectangle put $f_j=f(X_j)$ and $q_s=\mu(f_0 f_s)$ for one real spatial link coordinate. Then $q_{s+2}-2q_{s+1}+q_s=\langle[f_0-f_1],T^s[f_0-f_1]\rangle\ge0$. Stationarity, telescoping and interpolation give (5) for every $s\ge1$.
* For (7)–(8), include in $J$ every argument of the modified links and all their spatial paths. For any real coefficients $c_i$ and parameters $u_i$, the sum over $i,j$ of $c_i c_j$ times the product of the modified crossing factors with parameters $u_i,u_j$ is a positive semidefinite kernel in the two arrays. It is a Gram kernel of a sum of tensor-product features. Unchanged factors on $J$ are included. Dividing by $K_J$ and using (S4) proves positivity in the parameters. The same two-point difference quotient and log derivatives yield (8). Smoothness on a fixed compact patch suffices. Equation (7) uses only (3).
* For (9), the odd row $O_a=O_a(X_0,X_1)$ satisfies $\theta O_a=-O_a(X_{-1},X_0)$. Thus for $h\ge1$,
$$
                 -K_h(a,d)=\langle[O_a],T^{h-1}[O_d]\rangle .
$$
This proves the required symmetry and positivity for all lags. In fact the variance of a sum of $L$ identical rows, divided by $L$, gives $2\sum_{h=1}^{L-1}(1-h/L)(-K_h)(a,a)\le K_0(a,a)$. Monotone convergence removes the weights. The varying-row argument of Section 3 now gives (6) on arbitrary finite blocks, even with $2$ in place of $3$ in the variance estimate.

For (10)–(12) all stencils are finite, and integration by parts in the varied link follows from its conditional Haar density. The derivative of the action is the derivative of its incident plaquettes. Sections 5–6 are counting and Fourier estimates on the infinite lattice. Take $R$ the largest dyadic integer at most $\epsilon^{-1/4}$ without any volume cutoff. The lift can contain the two centers at **any** separation. The same error sum and terminal bounds give (S1). Relabeling the axes in the argument needs only stationarity, the same plaquette weight in each orientation and availability of the cuts in the chosen direction.

## S5. A positive measure for the negative electric correlation

Choose the single row at $z=0$. The spatial path there is empty, so $A_a$ is exactly odd for each basis matrix $B$. In the aligned frame it is the $B$ component of the electric field, and summing the two-point products over an orthonormal basis of eight matrices and dividing by eight gives $C_\mu(n)$. The transfer formula of S4 therefore gives (S2) with $\nu_\mu$ the average of the eight spectral measures of $[O_a]$. The integral bound follows by summing the nonnegative moments with the identical-row variance inequality. In particular the measure has no atom at 1 even in a mixture. Its support can still accumulate there.

For (S3) take any sequence of laws and couplings in that window. Push $n^4 e^{-nE}d\rho_\mu(E)$ forward by $x=e^{-nE}$ to $[0,1]$. Its $j$-th moment for each integer $j\ge0$ is
$$
 -n^4 C_\mu((j+1)n+1)\ \longrightarrow\ \frac1{\pi^2(j+1)^4}
$$
by (S1) and Section 7. These are precisely the moments of the image under $x=e^{-y}$ of $e^{-y}y^3\,dy/(6\pi^2)$ on $y\ge0$. The zeroth moments are bounded and polynomial density gives weak convergence. Integrate $x^{-1}$ on $[e^{-v},e^{-u}]$, whose endpoints have zero limiting mass, to get (S3).

Finally take $n=\lfloor c b^{1/8}\rfloor$ with a sufficiently small fixed $c>0$. By Section 7 and (S1), both $-C_\mu(n)$ and $-C_\mu(2n)$ are bounded above and below by positive absolute multiples of $n^{-4}$ once $b$ is large. Indeed the error after multiplication by $n^4$ is at most $Cc^4$, which can be chosen smaller than $1/(64\pi^2)$. Writing $s=\sup\operatorname{supp}\nu_\mu$, the ratio $(-C_\mu(2n))/(-C_\mu(n))$ is at most $s^n$ by (S2). Its uniform positive lower bound yields $0\le-\log s\le C'b^{-1/8}$. This edge is the one for the inserted time line described in S1.


## S6. The free cube has at most surface-order many exceptional sites

The following conclusion concerns **individual site means**. It allows arbitrary exterior data and does not require translation invariance of the finite law. Fix $b\ge1$ and a cube of side $m$ vertices, with the free Wilson law or any law satisfying Wilson resampling in its interior. The latter includes fixed or random boundary conditions on the outside layer. Let $p(x)$ be the expectation of the normalized real 12 plaquette based at $x$. With the constant $C$ in (S1), for any $\eta>0$,
$$
 \#\{x:\ |b(1-p(x))-2/3|> C b^{-1/2}+\eta\}
                         \le C_{b,\eta} m^3 . \tag{S5}
$$
Count only complete faces. In particular one may take $\eta=b^{-1/2}$. The prefactor need not be uniform in $b$. No conclusion singles out the central site, which could belong to this exceptional set.

Here is a general version. Let $\mathcal G_b$ be the compact set of translation-invariant infinite-volume Gibbs laws. For any weakly open neighborhood $\mathcal O$ of $\mathcal G_b$, at most $C_{b,\mathcal O}m^3$ translates of the finite law viewed from sites of the cube lie outside $\mathcal O$. Extend the law arbitrarily beyond the cube to discuss these translates. This controls proximity to the **set** of invariant states. The approximating state can depend on the site.

**Proof.** For every fixed gauge-averaged polynomial skew quotient $w$ from S2, write $w_x$ for its translate. In a cylinder within the interior use the same sparse placements as in S2, now with a separate real parameter $t_a$ at each placement $a$. Use $1+t_aw_a$ and write $\xi$ for the given law. The relative tensor bound applies to each placement independently. In the product of slab operators the cost in the log expectation is at most
$$
 \tfrac12 A^2\sum_a t_a^2 + C_b(s^3+Ls^2),
$$
where the spatial side is $s$ and the time length is $hL$. Indeed the unmatched free endpoint factor is at most $\|v\|_2^2/\langle v,\phi\rangle^2$ for the unit nonnegative top eigenvector $\phi$ of $T_s$. Both $v$ and the kernel are between $e^{-c_b s^3}$ and $e^{c_b s^3}$. Testing the constant function in the Rayleigh quotient and then using the eigenfunction equation gives $\|\phi\|_\infty\le e^{2c_b s^3}$. Hence $\int\phi\ge1/\|\phi\|_\infty$ and the log endpoint cost is $O_b(s^3)$. The remaining cost comes from boundary interactions as in S2.

Choose $t_a=\gamma\xi(w_a)$, deterministic for the law under consideration. With $\gamma>0$ sufficiently small, $|t_aw_a|\le1/2$ and $\gamma(\|w\|_\infty^2+A^2/2)\le1/2$. Jensen and $\log(1+u)\ge u-u^2$ on this interval give
$$
 \sum_a |\xi(w_a)|^2\le C_{b,w}(s^3+Ls^2).
$$
Use cylinders of spatial side and temporal length comparable to $m$ just inside the cube. Vary the spatial grid offset over the finitely many residue classes and the starting time over the $h$ possible residues. These cover every translate except a fixed-width boundary layer, which costs $O_{b,w}(m^3)$ by boundedness. Thus the same surface bound holds for the sum over all sites of the cube. This independent-strength estimate is also used in the companion argument on the stationary projection.

To finish, a Gibbs law with zero expectation for every translated polynomial skew quotient, in all coordinate directions, is invariant under translations. Indeed the skew part of S3 uses only those vanishing expectations, polynomial approximation, and conditional resampling. It gives site and bond reflection symmetry on aligned arrays even without prior stationarity. For general cylinders average over the finitely many incident vertex gauges first. The averaged cylinder is read on the aligned arrays, and reflection reverses their order up to a common frame change. Composing adjacent site and bond reflections gives unit translations.

The probability laws on the full countable product of compact link spaces form a compact space. Gibbs resampling is a family of closed conditions, tested on continuous cylinders since the specification is local and continuous. Vanishing skew expectations are closed conditions as well. The common zero set of all these conditions is exactly $\mathcal G_b$ by S2 and the preceding paragraph. By a finite subcover of the compact complement of $\mathcal O$, failure to lie in $\mathcal O$ implies that one of **finitely many** resampling or skew tests has absolute defect exceeding a fixed $\delta>0$. The resampling defects vanish outside a fixed-width boundary layer. Each of the finitely many skew tests can exceed $\delta$ at only $O(m^3)$ sites by the squared-sum estimate. This proves the general assertion. Applying it to the strict neighborhood defined by (S1) with the extra $\eta$ proves (S5).

**At differentiability points one can remove the weak-coupling error for an orientation average.** Put $\bar P(x)=\sum_{i<j}\operatorname{ReTr}U_{ij}(x)/18$. Let $p(b)$ be the limiting log partition function per vertex. At any $b>0$ where $p$ is differentiable, for every fixed $\delta>0$,
$$
 \#\{x:\ |\xi(\bar P(x))-p'(b)/18|>\delta\}\le C_{b,\delta}m^3. \tag{S6}
$$
Here the periodic plaquette mean tends to $p'(b)/18$. For completeness, tiling large cubes by side-$s$ cubes costs $O_b(1/s)$ per vertex in omitted bounded interactions, plus a vanishing remainder at fixed $s$. This gives the pressure limit by comparing the limsup and liminf, also for periodic cubes and uniformly in fixed exterior data. Convexity sandwiches each finite-volume derivative between adjacent secant slopes. At a differentiability point these derivatives converge uniformly in the exterior by taking the volume limit first and then shrinking the secants. For an invariant Gibbs law integrate the finite conditional derivative over the exterior. Boundary terms contribute $O_b(1/s)$ and stationarity identifies the bulk derivative with $18\mu(\bar P(0))$. In periodic cubes coordinate symmetry identifies all orientations. Apply the general neighborhood assertion to the resulting common value of the orientation average to get (S6). Convexity permits at most countably many exceptional positive couplings. Neither a fixed oriented mean in an anisotropic state nor the center of a free cube is singled out by this argument.

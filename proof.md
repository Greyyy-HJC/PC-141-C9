# A uniform weak-coupling estimate for the periodic plaquette and a transported two-point function

**Jinchen He · Fermilab · 25 December 2026 · PC-141, YM-C9 · Partial result**

## 1. Statement

Use the defining $SU(3)$ Wilson measure on $(\mathbb Z/M\mathbb Z)^4$, with product Haar reference measure and density proportional to $\exp(bS)$, where $S=\sum_p\operatorname{ReTr}U_p$ counts each elementary square once. Write $U_{ij}(x)$ for the loop based at $x$ going first in positive direction $i$, then $j$, then back in the same order. Matrix products are in path order. Put
$$
 \epsilon=b^{-1/2},\qquad J(U)=\left(\frac{U-U^\dagger}{2i}\right)_0,
 \qquad F_{ij}(x)=\epsilon^{-1}J(U_{ij}(x)).
$$
The subscript removes the trace. Let $H_n$ be the straight transporter from $0$ to $ne_1$ in direction 1, with $H_0=I$. Define
$$
 p_M=\tfrac13\mathbb E\operatorname{ReTr} U_{12}(0),\qquad
 C_M(n)=\tfrac18\mathbb E\operatorname{Tr}
 [F_{12}(0)H_n F_{12}(ne_1)H_n^\dagger].
$$
The dependence on $b$ is implicit. Set $\lambda_j(k)=4\sin^2(k_j/2)$, $\lambda=\sum_j\lambda_j$, and use normalized Lebesgue measure on each Fourier torus. The infinite-lattice Maxwell kernel in the 12 slot along axis 1 is
$$
 K(n)=\int_{[-\pi,\pi]^4} e^{ink_1}
              \frac{\lambda_1+\lambda_2}{\lambda}\,\frac{d^4k}{(2\pi)^4}.
$$

**Theorem.** There is an absolute $C$ such that for $b\ge1$ and either parity of $M\ge5$,
$$
 \left|b(1-p_M)-\tfrac23\right|
 +\max_{0\le n\le\lfloor M/2\rfloor}|C_M(n)-K(n)|
 \le C\big(M^{-4}+b^{-1/2}\big). \tag{1}
$$
In particular, along any sequence with $n\to\infty$, $n/M\to0$ and $n^4/\sqrt b\to0$,
$$
                     n^4 C_M(n)\longrightarrow -1/\pi^2. \tag{2}
$$

[YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) asks for a common limit of central free and periodic plaquettes at each sufficiently large **fixed** $b$. The periodic estimates in [Titov, #6570](https://github.com/OpenRSI-Foundation/physics-commons/issues/6570) and [Sun, #7196](https://github.com/OpenRSI-Foundation/physics-commons/issues/7196) have errors $O(M^{-1/3}+b^{-1/14})$ and $O(M^{-1/2}+b^{-1/10})$ respectively in the normalization of (1). We use the cut and local field equations of [Titov, §§1 and 3](https://github.com/DTitovAI/physics-commons-research/tree/4f8ba07db058fecd6315778267deb988b3553b42/pc-141-ym-c9-central-plaquette), giving all required arguments below. See also [Sun, Theorem 2](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/5298d3e8d83cd6c09cb422efcc12a5e43d0f0c96/ym-c9/proof.md).

The main step is a bound for **arbitrary signed averages** of transported electric plaquettes. It lets us apply the local equations to a difference of two successive smoothed products. One factor stays smoothed while the other is differentiated. A sublinear estimate on thin rectangles makes the errors summable.

Equation (1) allows a residual spread of order $b^{-3/2}$ for $p_M$ at fixed $b$. The free center and uniqueness at fixed coupling remain open. The [stationary extension](stationary.md) treats translation-invariant Gibbs laws. A [second application](neutral.md) estimates the spectral measures of the real and imaginary parts of the ordinary spatial plaquette. Equation (2) concerns a bilocal observable with an inserted transporter. It does not establish a mass gap or a large-distance law at fixed coupling.

## 2. The transfer operator and thin rectangles

Use Frobenius matrix norm and probability $L^q$ norms. Constants are independent of $M,b,n$ and of the averaging scale. Choose one coordinate as time. In an open interval of at most $M-1$ steps, put the temporal links equal to the identity. One can fix the frame at any chosen slice in the interval and propagate in both directions. Conditional on the original temporal links the change of spatial variables preserves product Haar measure. The unused seam gives independent Haar twists at the spatial sites before weighting, hence the projection $\Pi$ onto spatial gauge invariants.

For spatial configurations $X,Y$, with one-slice spatial weight $V$, the transfer kernel is
$$
 T(X,Y)=\sqrt{V(X)V(Y)}\prod_e k(X_e,Y_e),\qquad
 k(X,Y)=e^{b\operatorname{ReTr}XY^\dagger}
       =e^{3b}e^{-b|X-Y|^2/2}.
$$
Here the product runs over positive spatial links. The Gaussian is an inner product of unit vectors $\phi_X(z)=(2b/\pi)^{18/4}e^{-b|z-X|^2}$ on $\mathbb R^{18}$. Thus $T$ is a positive trace-class operator by the square-integrable feature factorization. It commutes with $\Pi$ by simultaneous gauge invariance. The partition function is $Z=\operatorname{Tr}(\Pi T^M)$. For an open block of $h$ steps, the density on its $h+1$ slices is the product of its transfer kernels times $(T^{M-h}\Pi)(X_h,X_0)/Z$. The latter kernel is positive semidefinite, by commutation, positivity and continuity. All these facts hold for odd $M$ as well.

For two consecutive slices, deleting a single $k$ from the joint weight leaves a positive semidefinite kernel by the product rule. Use
$$
 k(X,Y)e^{u\cdot(X-Y)}
 =e^{3b+|u|^2/(2b)}\langle\phi_X,\phi_{Y+u/b}\rangle
$$
for that link in the real matrix coordinates. Cauchy–Schwarz in the deleted form bounds the normalized moment generating function by $e^{|u|^2/(2b)}$, since simultaneous shift of the two features preserves their inner product. Coordinate tails and the choice of time direction give, for every face and fixed finite $q\ge1$,
$$
 \|I-U_p\|_q\le C_q\epsilon,\qquad \|F_p\|_q\le C_q. \tag{3}
$$
For $U=e^{iA}$ close to identity the small logarithm $A$ is Hermitian and traceless. Expansion of the sine gives $|J(U)|^2=|I-U|^2+O(|I-U|^4)$, with the error inequality extended globally by compactness. As $|I-U|^2=6-2\operatorname{ReTr}U$,
$$
 b(1-p_M)=\tfrac43 C_M(0)+O(\epsilon^2). \tag{4}
$$

**Thin rectangles.** For an $s$ by 1 rectangle, $1\le s\le M-1$, let $W$ denote its boundary holonomy. Then
$$
                 \|I-W\|_4\le C s^{5/6}\epsilon. \tag{5}
$$
Choose the long direction as time. For a real coordinate $f$ of one spatial link, with multiplication operator $M_f$, its two-slice product mean at separation $s$ is
$$
 q_s=Z^{-1}\operatorname{Tr}(\Pi T^{M-s}M_f T^s M_f)
     =Z^{-1}\sum_{i\ {\rm invariant},j}
        t_i^{M-s}t_j^s |(M_f)_{ij}|^2 .
$$
Take a common real eigenbasis for $T,\Pi$, writing $t_i\ge0$ for transfer eigenvalues and restricting $i$ to the range of $\Pi$. This formula includes $s=0$ with $0^0=1$. Each summand is convex on the integer interval $[0,M-1]$, including a possible drop to zero after $s=0$. Hence $q_0-q_s\le s(q_0-q_1)$. Both one-slice marginals are the same. Sum the squared coordinate increments to get $\|I-W\|_2\le C\sqrt s\,\epsilon$ by (3). Telescoping unit increments gives $\|I-W\|_8\le Cs\epsilon$. Interpolation with weights $1/3,2/3$ proves (5). Reversing a side or changing a basepoint preserves the norm after the corresponding translation, inversion or conjugation.

## 3. A bound for signed spacetime averages

Take time to be axis 1. For $x=(t,z)$ transport from the origin first along axis 1 to $(t,0)$, then along axes $2,3,4$ in order to $x$. Denote the product by $g_x$. Work on one lift with room for all the paths. For a traceless Hermitian $B$ with $\operatorname{Tr}B^2=1$ put
$$
 f_{ij}(x)=\operatorname{Tr}(B g_x F_{ij}(x) g_x^\dagger).
$$
If the time gauge is fixed by the identity change of frame at slice zero, the values of these variables are unchanged. In that gauge $g_x$ is just the spatial path $G_z(X_t)$ in slice $t$.

**Lemma.** Suppose real weights $c_{t,z}$ have spatial support $|z|_\infty\le l$, $l\ge1$ with $2l<M$ so every row indexes distinct torus sites, and time support in $N$ consecutive steps with $2N\le M-1$. Suppose the steps and slice zero fit in one open temporal lift. Then
$$
 \left\|\sum_{t,z}c_{t,z} f_{12}(t,z)\right\|_2
       \le C\left(\|c\|_{\ell^2}+l\epsilon\|c\|_{\ell^1}\right). \tag{6}
$$
Only the spatial path length matters here. The time support may be far from the origin.

**One step.** For a single spatial row of coefficients $a=(a_z)$ and the outgoing axis-2 link $e_z$ at $z$, write
$$
 B_z(X)=G_z(X)^\dagger B G_z(X),\qquad
 A_a(X,Y)=\epsilon^{-1}\sum_z a_z\operatorname{Tr}\big[B_z(X)J(Y_{e_z}X_{e_z}^\dagger)\big].
$$
This is the desired linear combination on a step. Let $A_a^{\rm rev}(X,Y)=A_a(Y,X)$ and put $O_a=(A_a-A_a^{\rm rev})/2$, $E_a=(A_a+A_a^{\rm rev})/2$. Because $J(U^\dagger)=-J(U)$, telescoping the spatial path and applying (3) to each temporal unit square gives
$$
 \|G_z(X)-G_z(Y)\|_4\le Cl\epsilon,\qquad
 \|E_a\|_2\le Cl\epsilon\|a\|_{\ell^1}. \tag{7}
$$
The second bound uses Hölder with the fourth moment of the scaled field.

In the one-step density change only the indicated arguments of the Gaussian factors, leaving $V$ and $T^{M-1}\Pi$ untouched. Use
$$
 X_{e_z}\mapsto e^{iu\epsilon a_z B_z(X)}X_{e_z},\qquad
 Y_{e_z}\mapsto e^{iv\epsilon a_z B_z(Y)}Y_{e_z}.
$$
The resulting integral is a positive semidefinite kernel in $u,v$. Indeed each modified feature uses only the configuration on its own side, and the other factors form a positive kernel. Its mixed derivative at zero is nonnegative by a two-point difference quotient. The first log derivatives of the product are $A_a,A_a^{\rm rev}$, since $b\epsilon=\epsilon^{-1}$. Its mixed log derivative is
$$
 \sum_z a_z^2\operatorname{ReTr}
   [B_z(X)X_{e_z}Y_{e_z}^\dagger B_z(Y)]\le\sum_z a_z^2 .
$$
Differentiation under the finite-volume integral is legitimate by smoothness and compactness. Thus $-\mathbb E A_a A_a^{\rm rev}\le\|a\|_{\ell^2}^2$, and
$$
 K_0(a,a):=\mathbb E O_a^2\le \|a\|_{\ell^2}^2+\mathbb E E_a^2. \tag{8}
$$

**Several steps.** Write $S_a(X,Y)=T(X,Y)O_a(X,Y)$, a real skew-adjoint kernel. For $1\le h\le M-2$ the product mean of the odd insertions at lag $h$ is
$$
 \begin{aligned}
 K_h(a,d)&=Z^{-1}\operatorname{Tr}
  (\Pi T^{M-h-1} S_a T^{h-1}S_d)\\
 &=-Z^{-1}\sum_{i\ {\rm invariant},j}
       t_i^{M-h-1}t_j^{h-1}(S_a)_{ij}(S_d)_{ij}.
 \end{aligned} \tag{9}
$$
In particular $-K_h$ is a symmetric positive semidefinite form on the whole space of spatial rows. The exponent zero at lag one gives the identity. The sums converge by the Hilbert–Schmidt bounds for the two insertions. The formula concerns an open block, so no insertion was moved through the gauge projection. Integrating off unused slices gives the same block law anywhere within the open lift by commutation of $T$ and $\Pi$.

Consider a separate block of $2N$ steps with the **same** row $a$ at every step. Nonnegativity of the squared sum implies
$$
 0\le 2N K_0(a,a)+2\sum_{h=1}^{2N-1}(2N-h)K_h(a,a),
 \qquad \sum_{h=1}^{N-1}(-K_h)(a,a)\le K_0(a,a).
$$
For the actual block of $N$ steps the rows $a_t$ can vary arbitrarily. Bound each cross term $2K_h(a_t,a_{t+h})$ by the sum of the two diagonal values of $-K_h$. Each row occurs at most twice at each lag. Thus
$$
 \mathbb E\left(\sum_t O_{a_t}(X_t,X_{t+1})\right)^2
          \le 3\sum_t K_0(a_t,a_t).
$$
Apply (7)–(8), and add the even parts by the triangle inequality. This proves (6).

## 4. Local equations in one common frame

Use the ordered coordinate paths above on a rectangular lift containing the origin and $ne_1$, and a buffer around them. They form a tree. Suppose the spatial coordinates of the vertices under consideration have magnitude at most $l$ in maximum norm, with room for adjacent cells. The time coordinates can be arbitrarily far from zero within the lift. For any positive edge $e=(x,i)$ in this region,
$$
       W_e=g_x U_i(x)g_{x+e_i}^\dagger,\qquad
       \|I-W_e\|_4\le C l^{5/6}\epsilon. \tag{10}
$$
Indeed commute the appended $i$-step across each later coordinate segment in reverse order. Each swap of the step with a whole segment changes a path by a conjugated thin rectangle, bounded by (5). There are at most three such segments and all are spatial. Then merge or cancel the step in its own segment, including at negative coordinates. In particular (10) costs no power of $n$.

For scalar cochains use $d=\sum_j e_j\wedge\partial_j$ with forward differences, counting adjoint $d^*$, and $\mathcal L=dd^*+d^*d=\sum_j\partial_j^*\partial_j$ on each slot. Write $d_{pe}$ for the signed incidence of edge $e$ in face $p$. Put $\rho=5/6$. We need a real edge variable $D_e$ with
$$
 \begin{aligned}
 (df)_c&=O_{L^2}(l^\rho\epsilon),&
 (d^*f)_e&=D_e+O_{L^2}(l^\rho\epsilon),\\
 \mathbb E[D_e f_p]&=d_{pe}+O(l^\rho\epsilon)\,\mathbf1_{e\subset\partial p}.
 \end{aligned} \tag{11}
$$
Here $c$ denotes any elementary three-cell. All bounds are local in the transverse radius. The same $B$ is used in $f$ and $D$.

**The cell equation.** In a cell with ordered directions $i<j<k$, compare the paths $ijk$ and $kji$ from one corner. The two chains of changes
$$
 ijk\to jik\to jki\to kji,\qquad
 ijk\to ikj\to kij\to kji
$$
give the same product of three face holonomies, each based at the initial corner by its prefix. Indeed a single factor is the old path times the inverse new path. Subtract the two product expansions about $I$. By (3) and Hölder all terms of degree at least two in the increments are $O_{L^2}(\epsilon^2)$, since extra factors are uniformly bounded. Apply $J$ linearly to the difference and divide by $\epsilon$. The six linear terms give the signed face sum up to an overall sign, with the three opposite faces transported back by one link. Conjugate to the root. Replacing those transports by the tree paths costs $O_{L^2}(l^\rho\epsilon)$ by (3), (10) and Hölder. This proves the first relation.

**Haar variations, including reversed tree edges.** Orient each tree edge away from the root, and every other edge positively. Denote the resulting matrix by $L_e$, its tail by $a$, and the sign relative to positive orientation by $\sigma_e$. Vary only this link, in the original product Haar variables, by
$$
 V_e L_e=i\sigma_e g_a^\dagger B g_a L_e,\qquad
 D_e=-\epsilon^{-1}V_e S .
$$
The path to $a$ excludes $e$, so the coefficient is independent of the varied link. Inversion preserves Haar measure. Thus the divergence is zero, and for smooth $Y$
$$
                       \mathbb E[D_eY]=\epsilon\,\mathbb E[V_eY]. \tag{12}
$$
On an incident face the insertion in the cyclic trace, in the frame at $a$, gives the signed $B$ component of that face at this corner. For the reverse traversal it appears at the end of the inversely traversed link with the opposite sign. Thus the sign is exactly $d_{pe}$. Changing the corner transport to the face-base transport costs $O_{L^2}(l^\rho\epsilon)$ by (10) on at most three links and the fourth moment in (3). Summing the incident faces proves the second relation in (11).

Differentiating $g_y$ gives zero if the path avoids $e$ and $i\sigma_e B g_y$ otherwise, since a tree path uses an edge only in its outward orientation. Consequently the transport derivative in $\operatorname{Tr}(B g_y F_p g_y^\dagger)$ vanishes **exactly**, by the trace of a commutator against $B$. This holds even when the tested face uses the edge. The direct derivative is zero off the boundary. On the boundary, remove the factor $\epsilon^{-1}$ of the field by (12). In the root frame the remaining derivative is the imaginary part of the trace against $B$ of the product of four transported links or inverses with $i d_{pe} B$ inserted at the corner $a$. Setting all four links to $I$ gives $d_{pe}\operatorname{Tr}B^2=d_{pe}$. The error in mean is $O(l^\rho\epsilon)$ by (10). This proves the last relation in (11). In particular no sum over a long path of differentiated transport errors is needed.

## 5. Finite-range filters

On $\mathbb Z^4$ write $\cos\theta=1-\lambda/8$, where $0\le\lambda\le16$ is the multiplier of $\mathcal L$. For integers $r\ge1$ use
$$
 P_r(\lambda)=\left(\frac{\sin(r\theta/2)}{r\sin(\theta/2)}\right)^8,
 \qquad G_r(\lambda)=\frac{P_r(\lambda)-P_{2r}(\lambda)}{\lambda}.
$$
Values at zero are by continuity. The square of the sine ratio is $(1-\cos(r\theta))/(r^2(1-\cos\theta))$, a polynomial of degree $r-1$ in $\cos\theta$. Thus $P_1=1$, $P_r(0)=1$ and $G_r$ is also a polynomial. Use the same symbols for the operators and write $p_r=P_r\delta_0$. The kernels of $P_r,P_{2r},G_r$ and first differences of $G_r$ vanish beyond lattice distance $8r$. With $\nabla$ any forward or backward first difference,
$$
 \begin{aligned}
 \|p_r\|_\infty&\le Cr^{-4},& \|p_r\|_2&\le Cr^{-2},&\|p_r\|_1&\le C,\\
 \|\nabla G_r\delta_0\|_2&\le Cr^{-1},&
 \|\nabla G_r\delta_0\|_1&\le Cr .
 \end{aligned} \tag{13}
$$
These are counting norms. Indeed $\sin(\theta/2)=\sqrt\lambda/4$, $\lambda\asymp |k|^2$ on the Fourier cube, and $|P_r|\le C(1+r|k|)^{-8}$. Integrating this bound or its square gives the first two estimates. For the squared first-difference norm use Plancherel and integrate $|P_r-P_{2r}|^2/\lambda$, bounded in integral by $C r^{-2}$ in dimension four. Cauchy–Schwarz on the support gives the two counting $\ell^1$ bounds.

## 6. Telescoping products

For now take $M\ge128$. Let $R$ be the largest dyadic integer at most $\min(M/128,\epsilon^{-1/4})$. Fix $0\le n\le M/2$ and use a common lift
$$
 [-16R,n+16R]\times[-16R,16R]^3 .
$$
It is injective, with an unused temporal seam. All leading and adjacent stencils below fit inside. For $x=0,ne_1$ and dyadic $r\le R$ put
$$
 A_r(x)=(P_r f)_{12}(x).
$$
For each such center separately, the time support is in at most $8r+1$ consecutive steps, and (6), (13) give
$$
                \|A_r(x)\|_2\le C(r^{-2}+r\epsilon). \tag{14}
$$
This argument never applies the short-block condition to the separation of the two centers.

Write $u_x$ for the unit 12 face at $x$ and $Y_r(y)=A_r(y)+A_{2r}(y)$. With $r<R$ one has the local polynomial identity
$$
 A_r(x)-A_{2r}(x)
 =\langle d^*G_r u_x,d^* f\rangle+\langle dG_r u_x,df\rangle .
$$
The brackets are finite counting pairings. Apply (11) with $l=10r$ on the relevant stencils. Replacing the first $d^* f$ by $D$ and dropping the second pairing costs at most $C r^{1+\rho}\epsilon$ in $L^2$ by (13). Upon multiplication by $Y_r(y)$ and expectation the error is at most
$$
             C(\epsilon r^{-1/6}+\epsilon^2 r^{17/6}). \tag{15}
$$
Use the last relation of (11) in the remaining expectation. Each edge meets at most six faces, each coefficient of $(P_r+P_{2r})u_y$ is at most $Cr^{-4}$, and $\|d^*G_r u_x\|_1\le Cr$. Thus the additional error is at most $C\epsilon r^{1+\rho-4}$, covered by (15). The main term for this ordered pair is
$$
 \langle d^*G_r u_x,d^*(P_r+P_{2r})u_y\rangle .
$$
On the 12 diagonal the symbol of $dd^*$ is $\lambda_1+\lambda_2$. For $x,y$ the two centers in either order, the last pairing therefore equals
$$
 \int e^{ink_1}\frac{\lambda_1+\lambda_2}{\lambda}
                 (P_r^2-P_{2r}^2)\,\frac{d^4k}{(2\pi)^4}. \tag{16}
$$
The integral is real by evenness. The difference of products $A_r(x)A_r(y)-A_{2r}(x)A_{2r}(y)$ is half the sum of $(A_r(x)-A_{2r}(x))Y_r(y)$ and the term with $x,y$ exchanged. Hence (16) with error (15) evaluates its expectation, including when $x=y$.

Sum over dyadic $1\le r<R$. The total error is bounded by $C(\epsilon+\epsilon^2 R^{17/6})\le C'\epsilon$. The terminal product costs at most $C(R^{-4}+R^2\epsilon^2)$ by (14), and the omitted Fourier integral with $P_R^2$ costs $O(R^{-4})$ by (13). Since $R^{-4}\le C(M^{-4}+\epsilon)$, this proves
$$
         |\mathbb E[f_{12}(0) f_{12}(ne_1)]-K(n)|\le C(M^{-4}+\epsilon).
$$
At the second center $g_{ne_1}=H_n$. Sum over an orthonormal basis of the eight traceless Hermitian matrices and divide by eight. This gives (1) for $C_M$. Symmetry gives $K(0)=1/2$, so (4) proves the plaquette assertion. For $5\le M<128$ enlarge the constant using (3)–(4). This also explains why no thermodynamic subsequence is required.

## 7. The separated-point limit

For $n\ge1$ subtract the constant 1 from the Fourier multiplier and perform the first Fourier integral. For $k'=(k_2,k_3,k_4)$ set $2\cosh\omega=2+\lambda_2+\lambda_3+\lambda_4$. The geometric series of $e^{-\omega}$ gives
$$
 K(n)=-\int_{[-\pi,\pi]^3}
   \frac{\lambda_3+\lambda_4}{2\sinh\omega}\,e^{-n\omega}
                 \frac{d^3k'}{(2\pi)^3}.
$$
The value at $k'=0$ is immaterial. Here $\omega\asymp|k'|$ and $\omega/|k'|\to1$. Change variables to $u=nk'$. After multiplication by $n^4$ the integrand is dominated by $C|u|e^{-c|u|}$. Consequently
$$
 \lim_{n\to\infty} -n^4K(n)
 =\int_{\mathbb R^3}\frac{u_3^2+u_4^2}{2|u|}e^{-|u|}\frac{d^3u}{(2\pi)^3}
 =\frac{4\pi}{3(2\pi)^3}\int_0^\infty r^3 e^{-r}\,dr
 =\frac1{\pi^2}.
$$
The error in (1) times $n^4$ vanishes under the hypotheses of (2), proving the claim.

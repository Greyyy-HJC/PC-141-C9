# The two spectral measures of a single spatial SU(3) plaquette

## 1. Result and scope

Use the Wilson convention, transfer cuts and notation of the [main proof](proof.md). Take a direct infinite-volume limit of periodic hypercubes at fixed $b$, or a translation-invariant Wilson Gibbs state covered by the [stationary extension](stationary.md). Put time along axis 4. For the spatial 12 square based at $x$ set
$$
 P(x)=\operatorname{ReTr}U_{12}(x)/3,\qquad
 Q(x)=\operatorname{ImTr}U_{12}(x)/3 .
$$
Use the connected autocovariance in the chosen state, $C_A(t)=\operatorname{Cov}(A(0),A(te_4))$. In a charge-conjugation-invariant state these are the even and odd probes respectively. The estimates do not require that symmetry. Define
$$
 L(t)=\int e^{itk_4}\frac{\lambda_1+\lambda_2}{\lambda}
                   \frac{d^4k}{(2\pi)^4},\qquad t=0,1,\ldots .
$$
In particular $L(0)=1/2$. Here the separation is perpendicular to the face, unlike $K$ in the main proof. For every $t\ge1$ one has $L(t)=-K(t)$ by interchanging coordinates and subtracting the constant Fourier mode.

**Theorem.** Uniformly in the state and the nonnegative integer $t$,
$$
 \begin{aligned}
 b^2 C_P(t)&=\tfrac49 L(t)^2+O(b^{-2/7}),\\
 b^3 C_Q(t)&=\tfrac{10}{81} L(t)^3+O(b^{-2/7}).
 \end{aligned} \tag{N1}
$$
In a periodic hypercube the same estimates hold for $0\le t\le M/2$ with an additional $O(M^{-2})$ in each error.

Write $C_A(t)=\int e^{-tE}d\rho_A(E)$ in infinite volume, including possible atoms at zero and infinity. Set
$$
 (d_P,s_P,c_P)=(8,2,4/(9\pi^4)),\qquad
 (d_Q,s_Q,c_Q)=(12,3,10/(81\pi^6)).
$$
For fixed $0\le u<v<\infty$, as $n\to\infty$ with $n^{d_A}b^{-2/7}\to0$,
$$
 n^{d_A}b^{s_A}\rho_A([u/n,v/n])
       \longrightarrow c_A\frac{v^{d_A}-u^{d_A}}{d_A!}. \tag{N2}
$$
Thus the respective ranges are $n=o(b^{1/28})$ and $n=o(b^{1/42})$. For $0<u<v$ this detects strictly positive energies independently of any stationary mass.

[Yu #4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), [Titov #6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476) and [Sun #7222](https://github.com/OpenRSI-Foundation/physics-commons/issues/7222) use scale-dependent trials for the two charge sectors of [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/). Their energy cutoffs go lower. Here both probes are fixed one-square observables and (N2) specifies the amount of weight. For the related $SU(2)$ spatial plaquette question see [Yu #4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594), [Titov #6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489) and [Sun #7218](https://github.com/OpenRSI-Foundation/physics-commons/issues/7218). The proof below uses no rate from those submissions.

## 2. An approximate Gaussian identity

Take a trace-orthonormal basis $B_a$ and denote the eight components of $F_{12}(0)$ by $X_a$. Put $y=te_4$ and let $Y_a$ be the components of $g_yF_{12}(y)g_y^\dagger$ using the same ordered paths as in the main proof. Its scalar trace polynomials are of course unchanged by this conjugation. The vector $Y$ has the same marginal law as $X$. Indeed the law of each matrix is invariant under conjugation at its own root. Averaging a test over constant conjugations removes the transport, and translation invariance then identifies the averages.

For any fixed real polynomial $H$ of these 16 variables,
$$
 \mathbb E[X_a H]=\tfrac12\mathbb E[\partial_{X_a}H]
              +L(t)\mathbb E[\partial_{Y_a}H]+O_H(\delta),
 \qquad \delta=M^{-2}+b^{-2/7}. \tag{N3}
$$
Use $M^{-1}=0$ in infinite volume. We only need to differentiate from the center at zero. No average around the distant point in a mismatched frame is assumed.

To prove (N3), choose $R$ the largest dyadic integer at most $\min(M/128,\epsilon^{-2/7})$ for $M\ge128$, with no volume cutoff in infinite volume. Use the lift from §6 of the main proof with the long direction now 4. The transfer estimate (6) still uses direction 1 as its auxiliary time. Apply the one-factor telescope to $X_a$ around the origin, with $u_0$ the unit 12 face there and $h_r=d^*G_r u_0$,
$$
 X_a=A_R(0)+\sum_{r<R}\big(\langle h_r,d^*f\rangle+
                         \langle dG_r u_0,df\rangle\big)
$$
over dyadic scales. By (14) the terminal term against $H$ costs $O_H(R^{-2}+R\epsilon)$ since all fixed moments are bounded by (3).

In (11) of the main proof, when the errors are paired against $H$, one can use $C_H\epsilon\sqrt r$ in place of $C_H\epsilon r^{5/6}$ on the scale-$r$ stencil. Indeed every change of frame uses a bounded number of thin rectangles of length $O(r)$. Use their $L^2$ estimate from §2 and bound the remaining field times $H$ in $L^2$ by (3) and Hölder. The cell terms with two or more increments cost $O_H(\epsilon)$ by the same moment bounds. Hence replacing each summand inside the expectation by $\langle h_r,D\rangle$ costs $O_H(\epsilon r^{3/2})$ by (13).

For clarity, the Haar variation in $D$ uses $B_a$. For a tested component $f_p^c$ at either $p=(0,12)$ or $p=(y,12)$, the chain rule gives an incidence derivative and a path derivative. On the support of $h_r$, the direct part of $\epsilon V_e f_p^c$ equals $d_{pe}\delta_{ac}$ up to error $O_{L^2}(\epsilon\sqrt r)\mathbf1_{e\subset\partial p}$. Indeed incidence with a nonzero stencil coefficient puts the entire face in the $O(r)$ box about zero, and (10) there holds in $L^2$ with $\sqrt r$ by the thin-rectangle estimate. The leading trace is $\operatorname{Tr} B_c B_a$. For the path part the commutator against $B_c$ need not vanish, but its magnitude is bounded by $C\epsilon |F_p|$ per edge on the path, zero elsewhere. Each edge occurs at most once. The total cost of these two errors against the derivatives of $H$ is at most $C_H\epsilon r^{3/2}$ using $\|h_r\|_1\le Cr$. In particular the length $t$ never multiplies an error.

Equation (12) now gives the pairing of $h_r$ with $d^*u_0$ and $d^*u_y$ multiplying the corresponding expected derivatives. The sums of these coefficients have symbols $(1-P_R)(\lambda_1+\lambda_2)/\lambda$ at displacements zero and $y$. This follows from polynomial convolution on the lift, including the case $y$ lies beyond the stencil. Removing $P_R$ costs $O(R^{-4})$ by the integrable multiplier bound of §5. The total error is
$$
 O_H(R^{-2}+R\epsilon+\epsilon R^{3/2})=O_H(M^{-2}+b^{-2/7}).
$$
Bounded small volumes follow from (3). This proves (N3).

Use (N3) on a monomial, removing one $X$ factor at a time. For pure $Y$ monomials use equality of the marginal laws and the same argument with $X$ alone. Induction gives Wick's formula to error $O_H(\delta)$ for every fixed joint polynomial. The comparison vector is centered Gaussian with marginal covariances $I_8/2$ and cross covariance $L(t)I_8$. This covariance is positive semidefinite by $|L(t)|\le L(0)$, and the proof includes coincident points.

## 3. Color factors

Write $X=\sum X_a B_a$ also for the matrix, and likewise for $Y$. Expansion at the identity gives, in all fixed finite probability norms,
$$
 b(1-P(0))=\tfrac16\operatorname{Tr}X^2+O(b^{-1}),\qquad
 b^{3/2}Q(0)=-\tfrac1{18}\operatorname{Tr}X^3+O(b^{-1}).
$$
For the second equality use the traceless small logarithm $A$ of $U=e^{iA}$ and $J(U)=A+O(|A|^3)$. The unscaled error is $O(|I-U|^5)$, extended away from the identity by compactness. Equation (3) justifies both remainders. The same formulas hold at $y$ with $Y$.

In the comparison Gaussian, the connected quadratic contraction is $2\cdot8 L(t)^2$. For the cubic let $D_{abc}=\operatorname{Tr}(\{B_a,B_b\}B_c)/2$, where braces denote the anticommutator. This is symmetric, with $\sum_aD_{aac}=0$ since $\sum_a B_a^2=8I/3$. By completeness of the basis after adjoining $I/\sqrt3$,
$$
 \sum_a B_a U B_a=\operatorname{Tr}(U)I-U/3.
$$
Consequently
$$
 \begin{aligned}
 \sum_{abc}D_{abc}^2
 &=\sum_{ab}\left(\tfrac14\operatorname{Tr}\{B_a,B_b\}^2
                      -\tfrac13\delta_{ab}\right)\\
 &=\tfrac12(-8/3+64/3)-8/3=20/3 .
 \end{aligned}
$$
Internal contractions vanish. The six bijections across the two cubic factors give $40L(t)^3$. Division by $6^2$ and $18^2$, respectively, proves (N1). As a one-point check, $b(1-P)$ converges in moments and distribution to $\chi^2_8/12$ along $b,M\to\infty$ or for the indicated infinite states as $b\to\infty$. Indeed Gaussian moments determine the component law by its moment generating function, and the second moments give tightness.

## 4. Passing to spectral windows

Site and bond reflection positivity and translation invariance give a positive contractive one-step transfer in the site form. Explicitly, bond positivity gives a nonnegative symmetric form for the forward step, and iterating Cauchy–Schwarz on its successive doubled powers bounds the norm of the step by one on bounded cylinder classes. The spectral theorem applied to the centered spatial plaquette gives the stated positive measure on $E=-\log\lambda$, with $E=\infty$ for $\lambda=0$. For any fixed $a>0$, (N1) and §7 of the main proof give
$$
 n^{d_A}b^{s_A} C_A(\lfloor an\rfloor)\longrightarrow c_A a^{-d_A}.
$$
For a direct proof of (N2), push $n^{d_A} b^{s_A}e^{-nE}d\rho_A(E)$ to $z=e^{-nE}\in[0,1]$. Its moments of order $j\ge0$ tend to $c_A/(j+1)^{d_A}$. These are the moments of the image under $z=e^{-x}$ of $c_A e^{-x}x^{d_A-1}dx/(d_A-1)!$. Total masses converge and polynomials are dense on the unit interval, so the finite measures converge weakly. The limiting measure has no atoms. Restrict to $[e^{-v},e^{-u}]$, where division by $z$ is bounded, and integrate to obtain (N2). The argument controls a joint shrinking-window limit. It gives no positive lower bound on a mass at fixed $b$.

There is also a uniform two-sided consequence at a small fixed multiple of the endpoint scale. For any fixed $0<u<v$, there are $n_0,B>0$ such that for **every** $n\ge n_0$ and $b\ge B n^{7d_A/2}$ the left side of (N2) lies between half and twice its strictly positive limit. Otherwise for each integer $j$ there would be a violating choice with $n\ge j$ and $b\ge j n^{7d_A/2}$, contrary to (N2). Taking $n=\lfloor (b/B)^{2/(7d_A)}\rfloor$ shows that the infimum of strictly positive finite energy in the support seen by $P$ is $O(b^{-1/28})$, and that seen by $Q$ is $O(b^{-1/42})$. A stationary atom cannot account for these bounds since $u>0$.

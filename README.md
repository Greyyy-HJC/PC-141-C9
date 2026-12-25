# PC-141 · Weak coupling, free boundaries and two single-plaquette spectra

**Jinchen He · Fermilab · 25 December 2026 · Partial results for [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) and [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/)**

[Combined PDF](proof.pdf) · [Periodic estimate](proof.md) · [Stationary and free laws](stationary.md) · [Neutral spectra](neutral.md) · [Checks](check.py) · [Output](check_output.txt) · [Log](log.md)

Consider four-dimensional defining $SU(3)$ with Wilson exponent $b\sum_p\operatorname{ReTr} U_p$. For a 12 square let $P=\operatorname{ReTr} U/3$ and $Q=\operatorname{ImTr} U/3$.

* **Periodic cube.** For its mean $p_M=\mathbb E P$, both parities of $M\ge5$ satisfy $|b(1-p_M)-2/3|\le C(M^{-4}+b^{-1/2})$ for $b\ge1$. The same error controls the full straight-line transported electric two-point function against the lattice Maxwell kernel out to half the period. The weak-coupling bound extends to every translation-invariant Wilson Gibbs law, uniformly in the state and orientation.
* **Free cube.** At most $C_b m^3$ sites of a side-$m$ cube have $|b(1-\mathbb E P(x))-2/3|>(C+1)b^{-1/2}$. This counts individual expectations under general boundary data. At a differentiability point of the pressure, for each fixed tolerance all but surface-order many orientation-averaged site means lie within that tolerance of the limiting periodic mean. The proof controls the number of exceptions. The center may still be one of them.
* **Fixed neutral probes.** For time perpendicular to the face there are two shrinking spectral-window laws for the connected covariances of $P$ and $Q$. In the notation of (N2), their leading constants are $4/(9\pi^4)$ and $10/(81\pi^6)$ with window powers 8 and 12. The respective joint regimes are $n=o(b^{1/28})$ and $n=o(b^{1/42})$. A separate measure for the electric insertion in (S2) uses a transporter and has a different interpretation.

The periodic proof uses a variance bound for signed spacetime averages, sublinear thin-rectangle estimates, and a telescoping difference of products of two finite-range filters. The free-box application uses a compactness argument after summing squared local reflection defects. This last step shares a cut estimate with the companion proof of tail purity. Each manuscript includes the arguments it needs.

**Scope.** The free central-site question, uniqueness at fixed coupling, and a strictly positive mass gap remain open. Constants are existential. Weak coupling and large distances in (N2) are a joint limit. The comparison with earlier work is to the linked results, without a priority claim beyond them.

## Reproduction

Use Python 3.10 or newer, with the standard library only.

```sh
python3 -I -B check.py
python3 -I -B check.py | diff - check_output.txt
sha256sum -c SHA256SUMS
```

The exact calculations compare three-state transfer formulas with full block enumeration, audit negative tree steps and cube orientations, check polynomial telescopes and Fourier coefficients, and evaluate the quadratic and cubic color factors using integer matrix entries. They do not certify the analytic estimates or the limiting arguments.

## Prior work

The periodic comparison uses [Titov #6570](https://github.com/OpenRSI-Foundation/physics-commons/issues/6570) and [Sun #7196](https://github.com/OpenRSI-Foundation/physics-commons/issues/7196). The cut and depth argument builds on [Zhang #4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243). For the two charge sectors compare [Yu #4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), [Titov #6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476) and [Sun #7222](https://github.com/OpenRSI-Foundation/physics-commons/issues/7222). The single-plaquette window problem for the other group, $SU(2)$, appears in [#4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594), [#6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489) and [#7218](https://github.com/OpenRSI-Foundation/physics-commons/issues/7218).

# FractionalLaplacian.jl

Weights of the fractional powers $(-\Delta_h)^{s}$ and $(-\Delta_h)^{-s}$ of
the discrete Laplacian on a uniform grid, in dimensions $d=1$ and $d=2$.

> [!NOTE]
> **Status: no Julia code yet.** The repository currently holds the lecture
> notes with the formulas and algorithms the package will implement. The
> interface shown below is a draft.

## What the package computes

Let $h>0$ be the grid spacing and $e_1,\ldots,e_d$ the coordinate vectors.
For a grid function $\Phi_n=\Phi(hn)$, $n\in\mathbb{Z}^d$, the discrete
Laplacian is

```math
(-\Delta_h)[\Phi]_n
=\frac{1}{h^2}\sum_{j=1}^d\bigl(2\Phi_n-\Phi_{n+e_j}-\Phi_{n-e_j}\bigr).
```

For $0<s<1$, its fractional power acts as

```math
(-\Delta_h)^s[\Phi]_n
=\sum_{m\ne n}\omega_{n-m}^{(s)}(h)\,(\Phi_n-\Phi_m),
```

and, when $2s<d$, the inverse of that power is the convolution

```math
(-\Delta_h)^{-s}[\Phi]_n
=\sum_{m\in\mathbb{Z}^d}\omega_{n-m}^{(-s)}(h)\,\Phi_m.
```

The superscript of a weight is the exponent of the operator it belongs to.
The package computes the weights $\omega_k^{(s)}(h)$ for $k\ne0$, their total
sum (the diagonal coefficient of the positive power), and the weights
$\omega_k^{(-s)}(h)$ for all $k$, including the origin. With $I_m$ the
modified Bessel function of the first kind, the weights are

```math
\begin{aligned}
\omega_k^{(s)}(h)&=\frac{h^{-2s}}{|\Gamma(-s)|}\int_0^\infty
  e^{-2dt}\prod_{j=1}^d I_{|k_j|}(2t)\,\frac{dt}{t^{1+s}},\\
\omega_k^{(-s)}(h)&=\frac{h^{2s}}{\Gamma(s)}\int_0^\infty
  e^{-2dt}\prod_{j=1}^d I_{|k_j|}(2t)\,t^{s-1}\,dt.
\end{aligned}
```

Both families of weights are positive and do not change when the coordinates
of $k$ change sign or are permuted. They scale with the grid as
$\omega_k^{(s)}(h)=h^{-2s}\omega_k^{(s)}(1)$ and
$\omega_k^{(-s)}(h)=h^{2s}\omega_k^{(-s)}(1)$. On the unit grid,
$\omega_k^{(s)}$ is comparable to $|k|^{-d-2s}$ and $\omega_k^{(-s)}$ to
$|k|^{-(d-2s)}$, so the inverse weights are not summable. For sufficiently
regular functions, both discrete operators approximate the continuous
$(-\Delta)^{s}$ and $(-\Delta)^{-s}$ at the grid points with error $O(h^2)$.

## Dimension 1

The weights of the positive power and their total sum have the closed forms

```math
\omega_k^{(s)}(h)=\frac{1}{h^{2s}}\,
  \frac{4^s\,\Gamma(s+\tfrac12)}{\sqrt{\pi}\,|\Gamma(-s)|}\,
  \frac{\Gamma(|k|-s)}{\Gamma(|k|+1+s)}
\quad(k\ne0),
\qquad
\sum_{k\ne0}\omega_k^{(s)}(h)=\frac{1}{h^{2s}}\,
  \frac{4^s\,\Gamma(s+\tfrac12)}{\sqrt{\pi}\,\Gamma(1+s)}.
```

The inverse requires $0<s<\tfrac12$, and then

```math
\omega_k^{(-s)}(h)=h^{2s}\,
  \frac{\Gamma(\tfrac12-s)}{4^s\sqrt{\pi}\,\Gamma(s)}\,
  \frac{\Gamma(|k|+s)}{\Gamma(|k|+1-s)}
\quad(k\in\mathbb{Z}).
```

Both are computed by stable two-term recurrences:

```math
\omega_{k+1}^{(s)}(h)=\frac{k-s}{k+1+s}\,\omega_k^{(s)}(h)\quad(k\ge1),
\qquad
\omega_{k+1}^{(-s)}(h)=\frac{k+s}{k+1-s}\,\omega_k^{(-s)}(h)\quad(k\ge0).
```

For example, the positive power with $s=\tfrac12$ on the unit grid has
$\omega_k^{(1/2)}(1)=\dfrac{4}{\pi(4k^2-1)}$, with total sum $\dfrac{4}{\pi}$.

## Dimension 2

For $m,n\ge0$, the weights on the unit grid are given by series of positive
terms, where the first one excludes $(m,n)=(0,0)$:

```math
\begin{aligned}
\omega_{(m,n)}^{(s)}(1)&=\frac{4^{s-m-n}}{|\Gamma(-s)|}\sum_{r=0}^\infty
  \frac{\Gamma(m+n+2r-s)\,(m+n+2r)!}
       {16^r\,r!\,(m+n+r)!\,(m+r)!\,(n+r)!},\\
\omega_{(m,n)}^{(-s)}(1)&=\frac{4^{-s-m-n}}{\Gamma(s)}\sum_{r=0}^\infty
  \frac{\Gamma(m+n+2r+s)\,(m+n+2r)!}
       {16^r\,r!\,(m+n+r)!\,(m+r)!\,(n+r)!}.
\end{aligned}
```

Each family also satisfies a three-term recurrence that produces every weight
from three starting values. For the positive power the same three values give
the total sum. The recurrences are in the lecture notes.

Neither the series nor the recurrences are usable as they stand in double
precision. The series converge only algebraically: after $R$ terms the tails
are of order $R^{-1-s}$ for the positive power and $R^{s-1}$ for the inverse.
The recurrences amplify rounding errors very quickly. For $s=\tfrac12$, run in
binary64 from correctly rounded starting values, they return
$\omega_{(25,0)}^{(1/2)}(1)\approx-3.05\times10^{-3}$ against a true value of
about $1.02\times10^{-5}$, and $\omega_{(25,0)}^{(-1/2)}(1)\approx-0.749$
against a true value of about $6.37\times10^{-3}$. Delivering accurate
weights in spite of this is the main task of the two-dimensional part of the
package. The method is not chosen yet.

## Draft interface

Nothing below is implemented. Names and signatures may change.

```julia
using FractionalLaplacian

s, h = 0.4, 0.1

ω  = weights1d(s, 100; h)          # ω[k] = ω^(s)_k(h) for k = 1, …, 100
σ1 = totalweight1d(s; h)           # sum of ω^(s)_k(h) over k ≠ 0
ωi = inverseweights1d(s, 100; h)   # ωi[k+1] = ω^(-s)_k(h) for k = 0, …, 100; needs s < 1/2

W  = weights2d(s, 20; h)           # W[m+1, n+1] = ω^(s)_(m,n)(h) for 0 ≤ m, n ≤ 20; W[1, 1] = 0
σ2 = totalweight2d(s; h)           # sum of ω^(s)_k(h) over k ≠ (0, 0)
Wi = inverseweights2d(s, 20; h)    # Wi[m+1, n+1] = ω^(-s)_(m,n)(h) for 0 ≤ m, n ≤ 20
```

## Lecture notes

The mathematics is in [`lecture_notes/lecture_notes.tex`](lecture_notes/lecture_notes.tex),
*Powers of the Discrete Laplacian*: definitions, the formulas above with
proofs, and the error analysis of the two-dimensional recurrences. The notes
also treat fractional gradients, which the package does not cover.

A compiled PDF is attached to every tagged release (`v*`) by the
[lecture notes workflow](.github/workflows/lecture-notes.yml); see the
[releases page](../../releases). To build it locally:

```sh
cd lecture_notes
latexmk -pdf lecture_notes.tex
```

## References

- Ó. Ciaurri, L. Roncal, P. R. Stinga, J. L. Torrea, J. L. Varona.
  *Nonlocal discrete diffusion equations and the fractional discrete
  Laplacian, regularity and applications*. Adv. Math. 330 (2018), 688–738.
  <https://doi.org/10.1016/j.aim.2018.03.023>
- Ó. Ciaurri, L. Roncal, P. R. Stinga, J. L. Torrea, J. L. Varona.
  *Fractional discrete Laplacian versus discretized fractional Laplacian*.
  <https://arxiv.org/abs/1507.04986>
- Ó. Ciaurri. *Harmonic analysis for a multidimensional discrete Laplacian*.
  <https://arxiv.org/abs/2312.16642>
- F. del Teso, J. Endal, E. R. Jakobsen. *Robust numerical methods for
  nonlocal (and local) equations of porous medium type. Part II: Schemes and
  experiments*. SIAM J. Numer. Anal. 56 (2018), 3611–3647.
  <https://doi.org/10.1137/18M1180748>
- P. R. Stinga. *User's guide to the fractional Laplacian and the method of
  semigroups*. Handbook of Fractional Calculus with Applications, Vol. 2,
  De Gruyter (2019), 235–266. <https://doi.org/10.1515/9783110571660-012>

The full bibliography is in [`lecture_notes/references.bib`](lecture_notes/references.bib).

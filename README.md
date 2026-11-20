# DiscreteLaplacianPowers.jl

Weights of the fractional powers $(-\Delta_h)^{s}$ and $(-\Delta_h)^{-s}$ of
the discrete Laplacian on a uniform grid, in dimension $d=1$, $d=2$ and
higher.
The formulas and their proofs are in the
[lecture notes (PDF)](https://github.com/dgomezcastro/DiscreteLaplacianPowers.jl/releases/latest/download/lecture_notes.pdf).

## Installation

The package needs Julia 1.10 or later. The tests run on Julia 1.10 and on the
current stable release.

```julia
using Pkg
Pkg.add(url = "https://github.com/dgomezcastro/DiscreteLaplacianPowers.jl")
```

## Usage

`weightsPDL(s, K, d; h)` returns the weights of $(-\Delta_h)^s$ in dimension
`d`, at the indices with coordinates up to `K`. The sign of `s` selects the
operator: $0<s<1$ is the direct case, and $-1<s<0$ is the inverse case, which
needs $2|s|<d$.

```julia
using DiscreteLaplacianPowers

s, K, h = 0.4, 20, 0.1

# direct case, exponent s
ω  = weightsPDL(s, K, 1; h)     # ω[k] = ω^(s)_k(h) for k = 1, …, K
W  = weightsPDL(s, K, 2; h)     # W[m+1, n+1] = ω^(s)_(m,n)(h) for 0 ≤ m, n ≤ K; W[1, 1] = 0
A  = weightsPDL(s, K, 3; h)     # A[k₁+1, k₂+1, k₃+1] = ω^(s)_k(h) for 0 ≤ k₁, k₂, k₃ ≤ K; A[1, 1, 1] = 0
σ  = totalweight(s, 3; h)       # sum of ω^(s)_k(h) over k ≠ 0, here in dimension 3

# inverse case, exponent -s
ωi = weightsPDL(-s, K, 1; h)    # ωi[k+1] = ω^(-s)_k(h) for k = 0, …, K; dimension 1 needs s < 1/2
Wi = weightsPDL(-s, K, 2; h)    # Wi[m+1, n+1] = ω^(-s)_(m,n)(h) for 0 ≤ m, n ≤ K
Ai = weightsPDL(-s, K, 3; h)    # Ai[k₁+1, k₂+1, k₃+1] = ω^(-s)_k(h) for 0 ≤ k₁, k₂, k₃ ≤ K
```

The grid spacing `h` is a keyword and defaults to 1. It multiplies the
weights of the unit grid by $h^{-2s}$, for both signs of `s`. The total sum
exists only in the direct case, so `totalweight` takes a positive exponent.

The weights are returned at nonnegative indices, in a container that depends
on the dimension.

| Dimension | Result | Indices stored |
| --- | --- | --- |
| 1 | `Vector` | $k=1,\ldots,K$ in the direct case, $k=0,\ldots,K$ in the inverse case |
| 2 | `Symmetric` matrix, from LinearAlgebra | $0\le m,n\le K$ |
| $d\ge3$ | `Array` with $d$ dimensions | $0\le k_i\le K$ for every coordinate |

The weights at the other indices follow by symmetry: they do not change when
coordinates of the index change sign or are permuted. In the direct case the
origin is not a weight: its entry is zero from dimension 2 on, and it is not
stored in dimension 1. A `Symmetric` matrix is indexed like any other matrix.
Only its triangle $m\ge n$ is computed and stored, and `Matrix(W)` gives a
dense copy. From dimension 3 on the whole array is filled, with $(K+1)^d$
entries. The result has the floating-point type of `s` and `h`, so `BigFloat`
arguments give `BigFloat` weights.

Dimensions 1 and 2 also have their own functions, which take $0<s<1$:

| | Dimension 1 | Dimension 2 |
| --- | --- | --- |
| Weights of $(-\Delta_h)^{s}$ | `weights1d(s, K; h)` | `weights2d(s, K; h)` |
| Their total sum | `totalweight1d(s; h)` | `totalweight2d(s; h)` |
| Weights of $(-\Delta_h)^{-s}$ | `inverseweights1d(s, K; h)` | `inverseweights2d(s, K; h)` |

They return what `weightsPDL` and `totalweight` return in those dimensions:
`weightsPDL(s, K, 2)` is `weights2d(s, K)`, and `weightsPDL(-s, K, 2)` is
`inverseweights2d(s, K)`.

### Accuracy in dimension 2 and higher

The one-dimensional weights come from closed forms. From dimension 2 on the
weights are computed by a quadrature, described below, with two optional
parameters.

| Keyword | Meaning | Default |
| --- | --- | --- |
| `rtol` | target relative accuracy of each weight | machine epsilon of the result type |
| `step` | step of the quadrature; its error decays like `exp(-π²/step)` | `π² / (2 + 2d - log(rtol))`, about 0.23 in double precision |

```julia
weights2d(0.5, 25)                           # 247 nodes, relative errors of a few units of roundoff
weights2d(0.5, 25; rtol = 1e-8)              # 83 nodes, relative errors below 1e-8
weights2d(big"0.5", 25; rtol = big"1e-30")   # extended precision
weightsPDL(0.5, 25, 3; rtol = 1e-8)          # the same keywords in any dimension
```

With the defaults, the largest relative error measured against extended
precision was $3.0\times10^{-15}$, over exponents from 0.01 to 0.99,
both signs, dimensions 2 to 5, and indices up to 300 in dimensions 2 and 3.
With a larger `rtol` the relative error is of the order of `rtol`. In the same
measurements it stayed below $2d$ times `rtol`, and below `rtol` in dimension
2 for exponents between 0.2 and 0.8. The largest errors are at the index next
to the origin when $s$ is close to 1 and, for the negative power, at the
origin when $s$ is close to 0.

A table of $1601\times1601$ weights takes about 0.02 seconds, and a
three-dimensional one with $201^3$ entries about 0.05 seconds. In higher
dimension the limit is memory: that three-dimensional table takes 62 MB.

### Tests

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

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

## Dimension 2 and higher

Write $\sigma=s$ for the positive power and $\sigma=-s$ for the negative one.
The Bessel integral above, after the substitution $t=e^x$, is approximated by
the trapezoidal rule with step $\eta$:

```math
\omega_k^{(\sigma)}(1)\simeq
\frac{\eta}{|\Gamma(-\sigma)|}\sum_{j} t_j^{-\sigma}\prod_{i=1}^d B_{|k_i|}(t_j),
\qquad t_j=e^{j\eta},\quad B_m(t)=e^{-2t}I_m(2t).
```

This sum has three useful properties. All its terms are positive, so weights
far from the origin keep their relative accuracy. The nodes $t_j$ do not
depend on $k$, so a whole table of weights costs one pass over a few hundred
nodes. Its error decays like $e^{-\pi^2/\eta}$, and beyond the first and the
last node the terms are geometric, so both tails are summed in closed form.
The keyword `step` is $\eta$, and `rtol` sets where the tails start. The
constant in front of $e^{-\pi^2/\eta}$ grows with the dimension, which is why
the default step decreases with $d$.

The total sum of the positive power follows from three of the weights:

```math
\sum_{k\ne0}\omega_k^{(s)}(1)
=\frac{2d\,\omega_{(1,0,\ldots,0)}^{(s)}(1)
  -2(d-1)\,\omega_{(1,1,0,\ldots,0)}^{(s)}(1)
  -(2+s)\,\omega_{(2,0,\ldots,0)}^{(s)}(1)}{s}.
```

For $d=2$ the coefficients are $4$, $2$ and $2+s$. The lecture notes state and
prove the identity in that case, and the same proof gives it in every
dimension.

In dimension 2 the weights also have a series representation and satisfy a
three-term recurrence, both derived in the lecture notes. Neither is used for
the computation. The series converges only algebraically, and the recurrence
amplifies rounding errors: for $s=\tfrac12$, run in binary64 from correctly
rounded starting values, it returns
$\omega_{(25,0)}^{(1/2)}(1)\approx-3.05\times10^{-3}$, while the value is
$1.0208\times10^{-5}$. The recurrence is used in the tests instead, as an
identity that the computed weights must satisfy.

## Lecture notes

The mathematics is in the lecture notes *Powers of the Discrete Laplacian*:

**[lecture_notes.pdf](https://github.com/dgomezcastro/DiscreteLaplacianPowers.jl/releases/latest/download/lecture_notes.pdf)**
(PDF of the latest release)

They contain the definitions, the formulas above with proofs, the error
analysis of the two-dimensional recurrences, and the quadrature with its
accuracy parameters. The notes also treat fractional gradients, which the
package does not cover.

The source is [`lecture_notes/lecture_notes.tex`](lecture_notes/lecture_notes.tex).
The PDF is compiled and attached to every tagged release (`v*`) by the
[lecture notes workflow](.github/workflows/lecture-notes.yml). The PDFs of
earlier versions are on the [releases page](../../releases). To build it
locally:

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
- L. N. Trefethen, J. A. C. Weideman. *The exponentially convergent
  trapezoidal rule*. SIAM Rev. 56 (2014), 385–458.
  <https://doi.org/10.1137/130932132>

The full bibliography is in [`lecture_notes/references.bib`](lecture_notes/references.bib).

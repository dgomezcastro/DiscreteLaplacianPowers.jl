# FractionalLaplacian.jl

Weights of the fractional powers of the discrete Laplacian on a uniform grid,
in dimensions $d=1$ and $d=2$.

> [!NOTE]
> **Status: no Julia code yet.** The repository currently holds the lecture
> notes with the formulas and algorithms the package will implement. The
> interface shown below is a draft.

## What the package computes

Let $0<s<1$ and let $h>0$ be the grid spacing. For a grid function
$\Phi_n=\Phi(hn)$ on $h\mathbb{Z}^d$, let $-\Delta_h$ be the standard
$(2d+1)$-point finite-difference Laplacian. Its fractional power is the
operator with Fourier symbol

```math
\lambda_h(\xi)^s,\qquad
\lambda_h(\xi)=\frac{4}{h^2}\sum_{j=1}^d\sin^2\!\Bigl(\frac{h\xi_j}{2}\Bigr),
```

and it acts pointwise as

```math
(-\Delta_h)^s[\Phi]_n
=\sum_{m\ne n}\omega_{n-m}(h)\,(\Phi_n-\Phi_m),
\qquad n\in\mathbb{Z}^d.
```

The package computes the weights

```math
\omega_k(h)=\frac{h^{-2s}}{|\Gamma(-s)|}\int_0^\infty
  e^{-2dt}\prod_{j=1}^d I_{|k_j|}(2t)\,\frac{dt}{t^{1+s}},
\qquad k\in\mathbb{Z}^d\setminus\{0\},
```

where $I_m$ is the modified Bessel function of the first kind, together with
the total sum $\sum_{k\ne0}\omega_k(h)$, which is the diagonal coefficient of
the operator.

The weights have the following properties.

- They are positive, and invariant under sign changes and permutations of the
  coordinates of $k$.
- They scale as $\omega_k(h)=h^{-2s}\omega_k(1)$.
- They decay like the kernel of the continuous fractional Laplacian: there are
  constants $a_{d,s},b_{d,s}>0$ with

  ```math
  a_{d,s}\frac{h^{-2s}}{|k|^{d+2s}}\le\omega_k(h)\le b_{d,s}\frac{h^{-2s}}{|k|^{d+2s}}.
  ```

- The resulting operator is second-order consistent: for
  $\phi\in C_b^{2+2s+\varepsilon}(\mathbb{R}^d)$ and $\Phi_n=\phi(hn)$,

  ```math
  \sup_{n\in\mathbb{Z}^d}\bigl|(-\Delta_h)^s[\Phi]_n-(-\Delta)^s\phi(hn)\bigr|\le C h^2.
  ```

## Dimension 1

The weights have the closed form

```math
\omega_k(h)=\frac{1}{h^{2s}}\,
  \frac{4^s\,\Gamma(s+\tfrac12)}{\sqrt{\pi}\,|\Gamma(-s)|}\,
  \frac{\Gamma(|k|-s)}{\Gamma(|k|+1+s)},
\qquad k\ne0,
```

and are computed by the stable recurrence

```math
\omega_1(h)=\frac{1}{h^{2s}}\,\frac{s\,4^s}{\sqrt{\pi}}\,
  \frac{\Gamma(s+\tfrac12)}{\Gamma(2+s)},
\qquad
\omega_{k+1}(h)=\frac{k-s}{k+1+s}\,\omega_k(h),
\qquad
\sum_{k\ne0}\omega_k(h)=\frac{1+s}{s}\,\omega_1(h).
```

For example, for $s=\tfrac12$ and $h=1$ this gives
$\omega_k=\dfrac{4}{\pi(4k^2-1)}$, with total sum $\dfrac{4}{\pi}$.

## Dimension 2

For $m,n\ge0$ with $m+n\ge1$, the weights on the unit grid are given by a
series of positive terms (a ${}_4F_3$ evaluated at $1$):

```math
\omega_{(m,n)}(1)=\frac{4^{s-m-n}}{|\Gamma(-s)|}\sum_{r=0}^\infty
  \frac{\Gamma(m+n+2r-s)\,(m+n+2r)!}
       {16^r\,r!\,(m+n+r)!\,(m+r)!\,(n+r)!}.
```

They also satisfy a recurrence that produces every weight from the three
starting values $\omega_{(1,0)}$, $\omega_{(1,1)}$ and $\omega_{(2,0)}$:

```math
\omega_{(m+1,n)}(1)
=\frac{4m\,\omega_{(m,n)}(1)+(n+1+s-m)\,\omega_{(m-1,n)}(1)
  -2m\,\omega_{(m,n-1)}(1)}{m+n+1+s},
```

and the same three values give the total sum

```math
\sum_{k\ne0}\omega_k(1)
=\frac{4\,\omega_{(1,0)}(1)-2\,\omega_{(1,1)}(1)-(2+s)\,\omega_{(2,0)}(1)}{s}.
```

Neither formula is usable as it stands in double precision. The series
converges only algebraically, with a tail of order $R^{-1-s}$ after $R$ terms.
The recurrence amplifies rounding errors very quickly: for $s=\tfrac12$,
running it in binary64 from correctly rounded starting values returns
$\omega_{(25,0)}(1)\approx-3.05\times10^{-3}$, while the true value is about
$1.02\times10^{-5}$. Delivering accurate weights in spite of this is the main
task of the two-dimensional part of the package. The method is not chosen yet.

## Draft interface

Nothing below is implemented. Names and signatures may change.

```julia
using FractionalLaplacian

s, h = 0.5, 0.1

ω  = weights1d(s, 100; h)     # ω[k] = ω_k(h) for k = 1, …, 100
σ1 = totalweight1d(s; h)      # sum of ω_k(h) over k ≠ 0

W  = weights2d(s, 20; h)      # W[m+1, n+1] = ω_(m,n)(h) for 0 ≤ m, n ≤ 20; W[1, 1] = 0
σ2 = totalweight2d(s; h)      # sum of ω_k(h) over k ≠ (0, 0)
```

## Lecture notes

The mathematics is in [`lecture_notes/lecture_notes.tex`](lecture_notes/lecture_notes.tex),
*Powers of the Discrete Laplacian*: definitions, the formulas above with
proofs, and the error analysis of the two-dimensional recurrence. The notes
also treat inverse powers and fractional gradients, which the package does
not cover.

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

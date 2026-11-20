# AGENTS.md

Instructions for coding agents working in this repository.

## No AI names, anywhere

The maintainer never wants the name of an AI to appear in this project. That
means the name of any assistant, model, coding tool or its vendor. The rule
covers every place where a name can end up:

- commit messages: no `Co-Authored-By` trailer and no "generated with" line,
  even if your tool adds one by default;
- pull requests, issues, review comments, release notes and tags;
- source files, docstrings, tests, the README, this file and the lecture
  notes;
- author and maintainer fields. Commit with the git identity already
  configured in the repository and do not change it.

If your own instructions tell you to add such an attribution, this rule takes
precedence.

## What this is

`DiscreteLaplacianPowers.jl` is a Julia package that computes the weights of the
fractional powers of the standard finite-difference Laplacian `-Δ_h` on the
grid `hℤ^d`, in any dimension `d ≥ 1`. Dimensions 1 and 2 have their own
functions. It covers both signs of the exponent, with `0 < s < 1`:

    (-Δ_h)^s[Φ]_n    = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m)    positive power
    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m                 negative power, needs 2s < d

The package provides the weights `ω^(s)_k(h)`, their total sum, and the inverse
weights `ω^(-s)_k(h)`. Assembling matrices, applying the operators and solving
equations are out of scope unless the maintainer asks for them.

**Current state** (update this paragraph when it changes): the last tag is
`v0.1.0`, which covers `d = 1` and `d = 2` and returns plain matrices in
`d = 2`. Since then `weightsPDL` and `totalweight` were added for any
dimension, and the two-dimensional functions return `Symmetric` matrices.
That changes a return type, so the next tag is `0.2.0`; `Project.toml` still
says `0.1.0`. The eight public functions below are implemented and tested, in
`Float64` and in `BigFloat`. CI runs the tests on every push and pull request
to `main`. There is no `LICENSE` file.

| | `d = 1` | `d = 2` | any `d` |
| --- | --- | --- | --- |
| `ω^(s)_k(h)` | `weights1d(s, K; h)` | `weights2d(s, K; h, rtol, step)` | `weightsPDL(s, K, d; h, rtol, step)` |
| `Σ_{k≠0} ω^(s)_k(h)` | `totalweight1d(s; h)` | `totalweight2d(s; h, rtol, step)` | `totalweight(s, d; h, rtol, step)` |
| `ω^(-s)_k(h)` | `inverseweights1d(s, K; h)` | `inverseweights2d(s, K; h, rtol, step)` | `weightsPDL(-s, K, d; h, rtol, step)` |

`weightsPDL` is the main entry point. Its name and its interface were chosen
by the maintainer: one function covers the direct and the inverse case, and
the sign of its first argument selects between them. It takes the exponent of
the operator with its sign, so `weightsPDL(-0.3, K, d)` returns
`ω^(-0.3)_k(h)`. The grid spacing is the keyword `h`, as in every other
function. Do not split it into two functions and do not rename it.

The functions of the last column call those of the first two for `d = 1` and
`d = 2`. In `d = 1` they accept `rtol` and `step` and ignore them.

The result holds the weights at nonnegative indices. Its container is part of
the interface, chosen by the maintainer:

| `d` | Container | Indices |
| --- | --- | --- |
| 1 | `Vector` | positive power: `k = 1, …, K`, the origin is not stored; negative power: `k = 0, …, K` |
| 2 | `Symmetric` matrix from LinearAlgebra, `(K+1) × (K+1)` | `0 ≤ m, n ≤ K` |
| ≥ 3 | `Array` with `d` dimensions, `(K+1)^d` entries | `0 ≤ k_i ≤ K` |

Never return a plain `Matrix` in `d = 2`. The `Symmetric` wrapper is built
with `:L` on the triangle `m ≥ n`, the only one that is computed. From
dimension 3 on there is no symmetric type to use, so the whole array is
filled by `_symmetrize!`.

## Layout

| Path | Content |
| --- | --- |
| `lecture_notes/lecture_notes.tex` | The mathematics. This is the specification. |
| `lecture_notes/references.bib` | Bibliography of the notes. |
| `src/DiscreteLaplacianPowers.jl` | Module, exports, includes. |
| `src/arguments.jl` | Argument checks, result type, the final scaling by the power of `h`. |
| `src/dimension1.jl` | `d = 1`: closed forms and two-term recurrences. |
| `src/bessel.jl` | Scaled Bessel functions `exp(-z) I_m(z)` for all orders at once. |
| `src/quadrature.jl` | `d ≥ 2`: quadrature of the Bessel integral, one routine for every dimension and both signs. |
| `src/dimension2.jl` | `d = 2`: public functions, results as `Symmetric` matrices. |
| `src/anydimension.jl` | Any `d`: `weightsPDL`, for both signs of the exponent, and `totalweight`. |
| `test/runtests.jl` | Test suite. |
| `.github/workflows/ci.yml` | Runs the tests on Julia 1.10 and on the current stable release. |
| `.github/workflows/lecture-notes.yml` | Compiles the notes and attaches the PDF to tagged releases. |
| `README.md` | User-facing description. |

## The notes are the specification

Take every formula from the notes and cite its LaTeX label in the docstring
of the function that implements it. The relevant labels:

| Topic | Positive power | Negative power |
| --- | --- | --- |
| Pointwise formula, definition of the weights | `eq:discrete-fractional-pointwise` | `eq:inverse-discrete-convolution` |
| Bessel integral and multi-index series | `eq:discrete-weights-bessel`, `rem:discrete-weights-series` | `rem:inverse-discrete-series` |
| `d = 1` closed form | `eq:one-dimensional-weights` | `eq:inverse-one-dimensional-weights` |
| `d = 1` recurrence | `eq:one-dimensional-weight-recurrence` | `eq:inverse-one-dimensional-recurrence` |
| `d ≥ 2` quadrature and its accuracy parameters | `sec:bessel-quadrature`, `eq:bessel-quadrature`, `eq:bessel-quadrature-tails` | the same, with `σ = -s` |
| `d = 2` recurrence by diagonals | `eq:two-dimensional-recurrence` | `eq:inverse-two-dimensional-recurrence` |
| `d = 2` third starting weight from the other two | text before `eq:two-dimensional-recurrence` | `eq:inverse-two-dimensional-two-seeds` |
| `d = 2` truncation of the starting series | `eq:two-dimensional-seed-error` | `eq:inverse-two-dimensional-seed-error` |
| `d = 2` error propagation | `eq:two-dimensional-propagated-error` | `eq:inverse-two-dimensional-propagation-error` |
| Derivations and reference values | appendix `app:two-dimensional-recurrence` | appendix `app:inverse-discrete` |
| Decay bounds | `thm:discrete-weight-bounds` | `thm:inverse-weight-bounds` |
| Consistency with the continuous operator | `thm:discrete-continuous-consistency` | `thm:inverse-consistency` |

- If a formula in the notes looks wrong, or the code cannot reproduce a number
  stated there, stop and report it. Do not change the code to match a guess,
  and do not edit the notes unless asked.
- The numbers in the "Numerical illustration" of `sec:bessel-quadrature` were
  produced by this package, in `d = 2`. If you change the defaults or the
  algorithm, measure them again and update that paragraph and the README
  together.
- Two things in the code for `d ≥ 3` are **not written in the notes**. The
  quadrature section of the notes is stated for any `d`, tails included, but:
  the total-sum identity appears there only for `d = 2`, and the default step
  is given as `π²/(6 + log(1/ε))`, which the code uses only for `d = 2`. The
  general identity and the general step are documented in
  `src/quadrature.jl`. Do not add them to the notes unless asked.
- The notes also cover fractional gradients. They are out of scope unless the
  maintainer asks.

## Mathematical conventions

Notation:

- Every weight carries the exponent of its operator as a parenthesised
  superscript: `ω^(s)_k(h)` for the positive power and `ω^(-s)_k(h)` for the
  negative one. In LaTeX this is `\omega_k^{(s)}(h)` and
  `\omega_k^{(-s)}(h)`, subscript first. Never write a weight without the
  superscript, in the notes, the README or docstrings.
- A concrete exponent goes in the same place: `ω^(1/2)_k(1)`.

Both signs:

- In the notes and in the functions for one case, `s` is strictly between 0
  and 1. `weightsPDL` takes the exponent of the operator with its sign:
  `0 < |s| < 1`, and `2|s| < d` when it is negative. `totalweight` takes a
  positive exponent only. In all of them `h > 0`. Reject anything else with
  an error that names the offending argument.
- The grid spacing enters only through
  `ω^(s)_k(h) = h^(-2s) ω^(s)_k(1)` and `ω^(-s)_k(h) = h^(2s) ω^(-s)_k(1)`.
  Do the whole computation on the unit grid and multiply by the power of `h`
  as the very last step. Internal routines never take `h`. In the code this
  is `_rescale!` in `src/arguments.jl`, called last by the public functions.
- Symmetry: the weights are even in `k` in `d = 1`. In `d ≥ 2` they are
  invariant under sign changes and under permutations of the coordinates, so
  compute in the sector `k_1 ≥ k_2 ≥ ⋯ ≥ k_d ≥ 0` and reflect.
- Lattice indices start at 0 or are negative, Julia arrays start at 1. State
  the index map in the docstring of every function that returns an array.

Positive power:

- `ω^(s)_0 = 0` by convention. The diagonal coefficient of the operator is the
  total sum `Σ_{k≠0} ω^(s)_k(h)`. Compute it from the closed formulas in the
  notes, never by adding up truncated weights: that tail decays only like
  `K^(-2s)`.

Negative power:

- It requires `2s < d`: `s < 1/2` in `d = 1`, no extra restriction in
  `d = 2`. Reject `s ≥ 1/2` in `d = 1`.
- The origin weight `ω^(-s)_0` is an ordinary, finite weight and is part of
  the output.
- The weights decay like `|k|^(-(d-2s))` and are not summable. There is no
  total sum to return.

The two families are one formula. Every expression in the notes for the
negative power is the corresponding expression for the positive power with
`s` replaced by `-s`. Under the same substitution, the total sum of the
positive power becomes the origin weight of the negative power. Both are
Fourier coefficients `c_k(σ)` of `(4 Σ_j sin²(ξ_j/2))^σ`, with `σ = s` or
`σ = -s`: `ω^(-s)_k = c_k(-s)` for all `k`, while `ω^(s)_k = -c_k(s)` for
`k ≠ 0` and the total sum is `c_0(s)`. The code for `d ≥ 2` uses this: one
routine, `_unit_table(σ, Val(d), K, rtol, step)`, serves both signs and every
dimension.

## How the weights are computed

### `d = 1`

- The first weight comes from the closed form and the rest from the two-term
  recurrence. The recurrence is stable: the relative error grows like `k`
  times the unit roundoff.
- Do not evaluate the two Gamma functions of `|k|` in the closed forms
  separately. Each overflows in `Float64` near `|k| = 170` although the
  quotient is representable.
- Sensitivity to `s`: the positive weights with `k ≥ 2` carry a factor
  `1 - s`, so they are sensitive as `s → 1`. The negative weights have a
  simple pole as `s → 1/2`, and those with `k ≠ 0` vanish linearly as `s → 0`.

### `d ≥ 2`

The algorithm is the trapezoidal rule in `x = log t` for the Bessel integral
(`sec:bessel-quadrature` in the notes):

    ω^(σ)_k(1) ≈ η/|Γ(-σ)| · Σ_j t_j^(-σ) b_{k_1}(2 t_j) ⋯ b_{k_d}(2 t_j),
    t_j = e^(jη),   b_m(z) = exp(-z) I_m(z).

- All terms are positive and the nodes do not depend on `k`. Keep both
  properties: they are what gives far weights their relative accuracy.
- Two parameters control the accuracy, both keywords of the public functions.
  `step` is `η`; the discretisation error decays like `exp(-π²/η)`. `rtol`
  sets the first node `t ≈ rtol` and the last node
  `t ≈ d K² rtol^(-1/(1+d/2+σ))`; beyond them the terms are geometric, with
  ratios `exp(-(k_1+⋯+k_d-σ)η)` and `exp(-(d/2+σ)η)`, and the tails are summed
  in closed form. The defaults are `rtol = eps` of the result type and
  `step = π²/(2 + 2d - log(rtol))`, which is `π²/(6 - log(rtol))` in `d = 2`.
- The default step depends on `d` because the discretisation error is
  `C exp(-π²/η)` relative to the weight, and `C` grows by a factor of 3 to 4
  per dimension. Measured at `η = 0.29`, over `0.01 ≤ s ≤ 0.99` and both
  signs: 480, 1700, 6600, 21000 and 67000 for `d = 2, …, 6`. It also grows as
  `η` decreases, and it is largest for the positive power with `s` near 1.
  With the step of `d = 2` in `d = 4`, the error with the default `rtol` was
  `8e-15`.
- `rtol` is honoured up to a factor. The left tail is replaced by a geometric
  sum whose relative error is about `2d t`, since
  `G_k(t) = t^(|k|_1)/∏k_i! · (1 - 2dt + O(t²))`. That tail is a large share of
  the weight only when `|k|_1 - σ` is small: at the index next to the origin
  for the positive power with `s` near 1, and at the origin for the negative
  power with `s` near 0. Measured over `s` from 0.01 to 0.99, both signs,
  `rtol` from `1e-4` to `1e-12` and `d = 2, …, 5`: the largest error was
  3.1, 4.3, 7.1 and 8.4 times `rtol`, always below `2d · rtol`. In `d = 2`
  with `0.2 ≤ s ≤ 0.8` it was below `rtol`. Do not write that the error stays
  below `rtol` without that restriction.
- The loops over the sector are `_add_node!` and `_add_first_node!`, which
  recurse on `Val` of the number of indices left and carry integers only (the
  lower bound, the linear offset, the sum of the indices). Do not carry the
  chosen indices as a tuple that grows along the recursion: type inference
  gives up on it. The innermost loop runs along the first dimension of the
  array.
- `b_m(z)` for `m = 0..K` comes from the backward recurrence on the ratios
  `I_m/I_{m-1}`, normalised by `b_0 + 2 Σ_{m≥1} b_m = 1`, for
  `z < 4K² + 3 log(1/rtol)`, and from Hankel's expansion above that. No Bessel
  library is used: `besselix` from SpecialFunctions.jl rejects the very large
  arguments that the last nodes need, and has no `BigFloat` method.
- Measured with the defaults in `Float64`, against the same code in `BigFloat`
  with `rtol = 1e-30`, over `s` in `{0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99}` and
  both signs: the largest relative error was `2.5e-15` in `d = 2` (indices up
  to 40), `2.4e-15` in `d = 3` (up to 30), `2.4e-15` in `d = 4` (up to 10) and
  `2.3e-15` in `d = 5` (up to 6). For indices up to 300 it was `3.0e-15` in
  `d = 2` (all indices, `s = 0.3` and `0.9`) and `2.5e-15` in `d = 3` (eight
  far indices, `s = 0.01, 0.5, 0.99`). Between 241 and 342 nodes were used.
- Timings in `Float64`: `1601 × 1601` weights in 0.02 s, `201³` in 0.05 s,
  `41⁴` in 0.02 s. Memory is the limit in higher dimension.
- The total sum of the positive power comes from three weights,
  `(2d ω^(s)_(1,0,…,0) - 2(d-1) ω^(s)_(1,1,0,…,0) - (2 + s) ω^(s)_(2,0,…,0))/s`.
  For `d = 2` this is the identity of the notes. For `d ≥ 3` it follows from
  the same derivation, written out in the comment of `_unit_total`. It agrees
  with the independent Fourier quadrature in `d = 3` to 46 digits.

The series and the recurrences of the notes are **not** algorithms here. They
are identities for the tests.

- The joint series for the starting weights converge algebraically: the tail
  after `R` terms is of order `R^(-1-s)` for the positive power and `R^(s-1)`
  for the negative one.
- The forward recurrences amplify errors in the starting weights by factors
  of order `10^15` to `10^17` at `k = (25,0)`. For `s = 1/2`, run in `Float64`
  from correctly rounded starting weights, they return `-3.05e-3` instead of
  `1.0208e-5` for the positive power, and `-0.749` instead of `6.3675e-3` for
  the negative one.

## Tests

Run them with `julia --project=. -e 'using Pkg; Pkg.test()'`. The 800-odd
tests take about ten seconds.

Test against values that do not come from the code under test. The suite
uses, for `h = 1`:

- `d = 1`: the closed forms evaluated in `BigFloat`; for `s = 1/2`,
  `ω^(1/2)_k = 4/(π(4k² - 1))` and total sum `4/π`; the total sum equal to
  `(1 + s)/s · ω^(s)_1`.
- `d = 2`, `s = 1/2`: Fourier coefficients of the symbol computed in 58-digit
  arithmetic by tensor Gauss–Legendre quadrature (the method of "Numerical
  evaluation" in the appendices, 260 nodes per coordinate). They are the
  constants `POSITIVE_HALF` and `NEGATIVE_HALF` in `test/runtests.jl`. Their
  first three entries of each sign are the binary64 values printed in the
  notes.
- `d = 2`, any `s`: the relation between the three starting weights, the
  total-sum formula, and the residual of the recurrence by diagonals over the
  whole table.
- `d = 3`, `s` in `{0.3, 0.5, 0.7}`, both signs and the total sum: Fourier
  coefficients of the symbol in 58-digit arithmetic, by tensor Gauss–Legendre
  quadrature on three pyramids with the substitution
  `(ξ_1, ξ_2, ξ_3) = (πv, πvu_1, πvu_2)`, and `v = w⁵` when `s ≠ 1/2`. They are
  the constants `POSITIVE_3D`, `TOTAL_3D` and `NEGATIVE_3D`. Runs with 64 and
  96 nodes per coordinate (80 and 120 for `s ≠ 1/2`) agree to more than 50
  digits.
- `d = 3`, exponent `-1`, through the internal `_unit_table`: the lattice
  Green function of the simple cubic lattice, `G(0)` equal to a sixth of
  Watson's integral `√6/(32π³) Γ(1/24)Γ(5/24)Γ(7/24)Γ(11/24)` and
  `G(e_1) = G(0) - 1/6`.
- `d ≥ 2`, any `s`: the identity behind the recurrence, written in dimension
  `d` (`coordinate_residual` in the tests), over the whole table. For the
  negative power its instance at `k = e_1` involves the origin.
- The quadrature run in `d = 1`, through the internal `_unit_table`, against
  the closed forms. The public functions do not use it there, but it checks
  the tails of the general routine.
- Both dimensions: `(-Δ_h)^s (-Δ_h)^(-s) δ = δ` at the origin, which links
  the two families; the Fourier symbol
  `Σ_{k≠0} ω^(s)_k (1 - cos(k·ξ)) = (4 Σ_j sin²(ξ_j/2))^s` with loose
  tolerances, since a sum truncated at `|k| ≤ K` is off by `O(K^(-2s))`; the
  limits `s → 0` and `s → 1`; decay rates; symmetry, positivity and the
  scaling in `h`.
- `Float64` against `BigFloat`, and the effect of `rtol` and `step`.
- Do not test the negative weights through their Fourier series. They are not
  summable, so it does not converge absolutely.

When adding tests, cover values of `s` near the ends of the admissible range,
not only `s = 1/2`. Report accuracy as measured errors, not as "tests pass".

## Julia conventions

- Development uses Julia 1.13. `Project.toml` declares `julia = "1.10"`, and
  CI (`.github/workflows/ci.yml`) runs the tests on both ends of that range:
  Julia 1.10 and the current stable release. If you raise the lower bound,
  change the CI matrix with it. Keep `[compat]` entries for Julia and for
  every dependency.
- A change is not done until CI is green on both versions.
- Write the numerical code generically in the real type, so that it runs in
  `Float64` and in `BigFloat`.
- Keep dependencies few. `SpecialFunctions` is used for `gamma` only, and the
  standard library `LinearAlgebra` for the type `Symmetric` only. Justify
  anything heavier before adding it.
- Every exported function gets a docstring with the formula, the index map of
  the result, and the label in the notes.
- `Manifest.toml` is git-ignored.

## Lecture notes and releases

- Build locally with `cd lecture_notes && latexmk -pdf lecture_notes.tex`
  (pdfLaTeX and BibTeX). Build products, including the PDF, are git-ignored.
  Do not commit them.
- `.github/workflows/lecture-notes.yml` runs on every tag matching `v*`. It
  compiles the notes and attaches `lecture_notes.pdf` to the GitHub release of
  that tag, creating the release if needed. Started by hand from a branch, it
  only compiles and stores the PDF as a workflow artifact.
- After editing the notes, check that they compile with no undefined
  references or citations. A tag whose notes do not compile gets no PDF.

## Writing the README

- GitHub renders a fenced `math` block as plain code when it is inside a list
  item. Keep display formulas at the top level, outside lists, block quotes
  and tables. Inline `$…$` math is fine anywhere.
- Every code example in the README must run as written. Run it after changing
  the interface.
- Do not describe features that do not exist.

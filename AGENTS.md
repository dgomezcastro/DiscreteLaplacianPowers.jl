# AGENTS.md

Instructions for coding agents working in this repository.

## What this is

`FractionalLaplacian.jl` is a Julia package that computes the weights of the
fractional powers of the standard finite-difference Laplacian `-Δ_h` on the
grid `hℤ^d`, for `d = 1` and `d = 2`. It covers both signs of the exponent,
with `0 < s < 1`:

    (-Δ_h)^s[Φ]_n    = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m)    positive power
    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m                 negative power, needs 2s < d

The package provides the weights `ω^(s)_k(h)`, their total sum, and the inverse
weights `ω^(-s)_k(h)`. Assembling matrices, applying the operators and solving
equations are out of scope unless the maintainer asks for them.

**Current state** (update this paragraph when it changes): there is no Julia
code yet. No `Project.toml`, `src/` or `test/` exists. The repository holds
the lecture notes, the README, and the workflow that releases the notes.

## Layout

| Path | Content |
| --- | --- |
| `lecture_notes/lecture_notes.tex` | The mathematics. This is the specification. |
| `lecture_notes/references.bib` | Bibliography of the notes. |
| `.github/workflows/lecture-notes.yml` | Compiles the notes and attaches the PDF to tagged releases. |
| `README.md` | User-facing description. The interface in it is a draft. |
| `Project.toml`, `src/FractionalLaplacian.jl`, `test/runtests.jl` | To be created, standard Julia package layout. |

## The notes are the specification

Take every formula from the notes and cite its LaTeX label in the docstring
of the function that implements it. The relevant labels:

| Topic | Positive power | Negative power |
| --- | --- | --- |
| Pointwise formula, definition of the weights | `eq:discrete-fractional-pointwise` | `eq:inverse-discrete-convolution` |
| Bessel integral and multi-index series | `eq:discrete-weights-bessel`, `rem:discrete-weights-series` | `rem:inverse-discrete-series` |
| `d = 1` closed form | `eq:one-dimensional-weights` | `eq:inverse-one-dimensional-weights` |
| `d = 1` recurrence | `eq:one-dimensional-weight-recurrence` | `eq:inverse-one-dimensional-recurrence` |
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

- `s` is strictly between 0 and 1 and `h > 0`. Reject anything else with an
  error that names the offending argument.
- The grid spacing enters only through
  `ω^(s)_k(h) = h^(-2s) ω^(s)_k(1)` and `ω^(-s)_k(h) = h^(2s) ω^(-s)_k(1)`.
  Do the whole computation on the unit grid and multiply by the power of `h`
  as the very last step. Internal routines (starting weights, series,
  recurrences, total sums) never take `h`.
- Symmetry: the weights are even in `k` in `d = 1`. In `d = 2` they are
  invariant under sign changes and under swapping the two coordinates, so
  compute in the sector `m ≥ n ≥ 0` and reflect.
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
`s` replaced by `-s`: the `d = 1` closed form and recurrence, the `d = 2`
series and recurrence. Under the same substitution, the total sum of the
positive power becomes the origin weight of the negative power. The reason is
that both are Fourier coefficients `c_k(σ)` of `(4 Σ_j sin²(ξ_j/2))^σ`, with
`σ = s` or `σ = -s`: `ω^(-s)_k = c_k(-s)` for all `k`, while
`ω^(s)_k = -c_k(s)` for `k ≠ 0` and the total sum is `c_0(s)`. Consider writing
the numerical core once, for a signed exponent.

## Numerical facts

These were checked in Julia against the notes. They constrain the design.

### `d = 1`

- Use the two-term recurrences. They are stable: the relative error grows like
  `k` times the unit roundoff.
- Do not evaluate the two Gamma functions of `|k|` in the closed forms
  separately. Each overflows in `Float64` near `|k| = 170` although the
  quotient is representable.
- Sensitivity to `s`: the positive weights with `k ≥ 2` carry a factor
  `1 - s`, so they are sensitive as `s → 1`. The negative weights have a
  simple pole as `s → 1/2`, and those with `k ≠ 0` vanish linearly as `s → 0`.

### `d = 2`

- **Starting series.** The joint series for the three starting weights have
  positive terms but converge algebraically. The tail after `R` terms is
  bounded by `B_R`, of order `R^(-1-s)` for the positive power and `R^(s-1)`
  for the negative one. For `s = 1/2`, `B_1000 ≈ 1.3e-6` and `≈ 4.0e-3`
  respectively. Summing in `Float64` in increasing `r` also stagnates
  (near `2e-11` for the positive power at `s = 1/2`), because late terms fall
  below half an ulp of the partial sum. Full double precision needs a tail
  correction, an acceleration, or another method.
- **Forward recurrences.** Both recurrences amplify errors in the starting
  weights by factors of order `10^15` to `10^17` at `k = (25,0)`. For
  `s = 1/2`, run in `Float64` from correctly rounded starting weights:
  - positive power: `ω^(s)_(10,0)` is right to about 9 digits, but `ω^(s)_(25,0)`
    comes out as `-3.05e-3` against a true `1.0208e-5`. One ulp more in
    `ω^(s)_(1,0)` moves it to `-9.14e-3`.
  - negative power: `ω^(-s)_(25,0)` comes out as `-0.749` against a true
    `6.3675e-3`. One ulp more in `ω^(-s)_(1,0)` moves it to `1.14`.

  A plain `Float64` forward recurrence is therefore not an acceptable general
  algorithm for either sign.
- **Fourier quadrature.** For `s = 1/2`, the substitution
  `(ξ_1, ξ_2) = (πv, πvu)` described under "Numerical evaluation" in the
  appendices, with a tensor Gauss–Legendre rule of 400 nodes per direction in
  plain `Float64`, reproduced the starting weights of both signs to about 13
  digits and gave the two true values at `(25,0)` quoted above. Repeating it
  with 600 nodes changed the results by about `1e-14` in absolute terms. This
  was only tried at `s = 1/2`. For other `s` the transformed integrand keeps an
  algebraic factor `v^(1+2s)` or `v^(1-2s)` at `v = 0`, which Gauss–Legendre
  does not resolve to high order.
- **Open decision.** How to compute accurate `d = 2` weights for large `|k|`
  is not settled. Candidates are the recurrence in extended precision with
  the working precision chosen from the error growth, the positive series per
  index with a tail correction, and quadrature of the Fourier or Bessel
  integral. Do not settle this silently. Present the options to the maintainer
  with measured accuracy and cost.

## Tests

Test against values that do not come from the code under test. All values
below are for `h = 1`.

Positive power:

- `d = 1`, `s = 1/2`: `ω^(s)_k = 4/(π(4k² - 1))` and the total sum is `4/π`.
- `d = 1`, any `s`: the total sum equals `(1 + s)/s · ω^(s)_1`.
- `d = 2`, `s = 1/2`, binary64 reference values from the notes:
  `ω^(s)_(1,0) = 0.2801859114563488`, `ω^(s)_(1,1) = 0.047013465725521515`,
  `ω^(s)_(2,0) = 0.02745012627660079`. The total sum is `≈ 1.9161827974`.
  Further values, good to the digits shown: `ω^(s)_(3,2) ≈ 3.277848e-3`,
  `ω^(s)_(10,0) ≈ 1.6141211e-4`, `ω^(s)_(25,0) ≈ 1.02084292e-5`.
- `d = 2`, any `s`:
  `ω^(s)_(2,0) = (2(1 - s) ω^(s)_(1,0) - (s + 4) ω^(s)_(1,1))/(s + 2)`, and the total sum
  is `(4 ω^(s)_(1,0) - 2 ω^(s)_(1,1) - (2 + s) ω^(s)_(2,0))/s`.
- Fourier symbol, any `d`:
  `Σ_{k≠0} ω^(s)_k (1 - cos(k·ξ)) = (4 Σ_j sin²(ξ_j/2))^s`. This holds for the
  full sum. A sum truncated at `|k| ≤ K` is off by `O(K^(-2s))`, so use loose
  tolerances.
- Limits: as `s → 1` the weights at the `2d` nearest neighbours tend to 1,
  all others to 0, and the total sum to `2d`. As `s → 0` all weights tend to 0
  and the total sum to 1.

Negative power:

- `d = 1`, any `s < 1/2`: `ω^(-s)_0 = Γ(1/2 - s)/(4^s √π Γ(1 - s))`, which is
  the total-sum formula of the positive power with `s` replaced by `-s`.
- `d = 2`, `s = 1/2`, binary64 reference values from the notes:
  `ω^(-s)_(0,0) = 0.6428822482944577`,
  `ω^(-s)_(1,0) = 0.16383654895303268`,
  `ω^(-s)_(1,1) = 0.1050697167961308`. Further values, good to the digits
  shown: `ω^(-s)_(2,0) ≈ 0.0825104253818`, `ω^(-s)_(10,0) ≈ 0.015935967`,
  `ω^(-s)_(25,0) ≈ 0.0063674765`.
- `d = 2`, any `s`:
  `ω^(-s)_(0,0) = (2(1 - s) ω^(-s)_(1,0) + (2 - s) ω^(-s)_(1,1))/s`.
- Limit: as `s → 0` the origin weight tends to 1 and all others to 0.
- Do not test the negative weights through their Fourier series. They are not
  summable, so it does not converge absolutely.

Both signs:

- Positivity, the symmetries above, the scaling in `h`, and the decay rates
  `|k|^(-d-2s)` and `|k|^(-(d-2s))`.
- `Float64` results against the same code run in `BigFloat`.
- Values of `s` near the ends of the admissible range, not only `s = 1/2`.

Report accuracy as measured errors, not as "tests pass".

## Julia conventions

- Standard package layout. Once the package exists, run the tests with
  `julia --project=. -e 'using Pkg; Pkg.test()'`.
- Development uses Julia 1.13. There are no `[compat]` bounds yet. When
  creating `Project.toml`, declare them for Julia and for every dependency.
- Write the numerical code generically in the real type, so that it runs in
  `Float64` and in `BigFloat`.
- Keep dependencies few. `SpecialFunctions` for `gamma` and `loggamma` is
  fine. Justify anything heavier before adding it.
- Every exported function gets a docstring with the formula, the index map of
  the result, and the label in the notes.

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
- When functions land, replace the "Draft interface" section with real, tested
  usage, and update the status note there and the "Current state" paragraph
  here.
- Do not describe features that do not exist.

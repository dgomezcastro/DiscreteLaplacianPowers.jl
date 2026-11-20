# AGENTS.md

Instructions for coding agents working in this repository.

## What this is

`FractionalLaplacian.jl` is a Julia package that computes the weights
`ω_k(h)` of the fractional power `(-Δ_h)^s`, `0 < s < 1`, of the standard
finite-difference Laplacian on the grid `hℤ^d`, for `d = 1` and `d = 2`:

    (-Δ_h)^s[Φ]_n = Σ_{m ≠ n} ω_{n-m}(h) (Φ_n - Φ_m).

The package provides the weights and their total sum. Assembling matrices,
applying the operator and solving equations are out of scope unless the
maintainer asks for them.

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

| Topic | Label in `lecture_notes.tex` |
| --- | --- |
| Pointwise formula, definition of the weights | `eq:discrete-fractional-pointwise` |
| Bessel integral and multi-index series | `eq:discrete-weights-bessel`, `rem:discrete-weights-series` |
| `d = 1` closed form, recurrence, total sum | `eq:one-dimensional-weights`, `eq:one-dimensional-weight-recurrence` |
| `d = 2` recurrence by diagonals | `eq:two-dimensional-recurrence` |
| `d = 2` truncation and error propagation | `eq:two-dimensional-seed-error`, `eq:two-dimensional-propagated-error` |
| `d = 2` derivations and reference values | appendix `app:two-dimensional-recurrence` |
| Decay bounds, consistency | `thm:discrete-weight-bounds`, `thm:discrete-continuous-consistency` |

- If a formula in the notes looks wrong, or the code cannot reproduce a number
  stated there, stop and report it. Do not change the code to match a guess,
  and do not edit the notes unless asked.
- The notes also cover inverse powers `(-Δ_h)^{-s}` and fractional gradients.
  Both are out of scope unless the maintainer asks.

## Mathematical conventions

- `s` is strictly between 0 and 1 and `h > 0`. Reject anything else with an
  error that names the offending argument.
- `ω_0 = 0` by convention. The diagonal coefficient of the operator is the
  total sum `Σ_{k≠0} ω_k(h)`. Compute it from the closed formulas in the
  notes, never by adding up truncated weights: that tail decays only like
  `K^(-2s)`.
- `ω_k(h) = h^(-2s) ω_k(1)`. Compute on the unit grid and scale once.
- Symmetry: `ω_{-k} = ω_k` in `d = 1`. In `d = 2` the weights are invariant
  under sign changes and under swapping the two coordinates, so compute in the
  sector `m ≥ n ≥ 0` and reflect.
- Lattice indices start at 0 or are negative, Julia arrays start at 1. State
  the index map in the docstring of every function that returns an array.

## Numerical facts

These were checked in Julia against the notes. They constrain the design.

### `d = 1`

- Use the recurrence `ω_{k+1} = (k - s)/(k + 1 + s) ω_k`. It is stable: the
  relative error grows like `k` times the unit roundoff.
- Do not evaluate `Γ(|k| - s)` and `Γ(|k| + 1 + s)` separately. Each overflows
  in `Float64` near `|k| = 170` although the quotient is representable.
- For fixed `k ≥ 2`, the weights are sensitive to `s` as `s → 1` because of
  the factor `1 - s`.

### `d = 2`

- **Starting weights.** The joint series for `ω_(1,0)`, `ω_(1,1)`, `ω_(2,0)`
  has positive terms but converges algebraically. The tail after `R` terms is
  bounded by `B_R = O(R^(-1-s))`: for `s = 1/2`, `B_R ≈ 1.3e-6` at `R = 10^3`
  and `≈ 4.2e-11` at `R = 10^6`. Summing in `Float64` in increasing `r` also
  stagnates near `2e-11`, because late terms fall below half an ulp of the
  partial sum. Full double precision needs a tail correction, an acceleration,
  or another method, such as the Fourier quadrature described under
  "Numerical evaluation" in the appendix.
- **Forward recurrence.** `eq:two-dimensional-recurrence` amplifies errors in
  the starting weights by factors up to about `10^15` at `k = (25,0)`. For `s = 1/2`, run in
  `Float64` from correctly rounded starting weights, it gives `ω_(10,0)` to
  about 9 digits but returns `ω_(25,0) ≈ -3.05e-3` against a true value of
  `1.0208e-5`. Changing `ω_(1,0)` by one ulp moves that result to `-9.14e-3`.
  A plain `Float64` forward recurrence is therefore not an acceptable general
  algorithm.
- **Open decision.** How to compute accurate `d = 2` weights for large `|k|`
  is not settled. Candidates are the recurrence in extended precision with
  the working precision chosen from the error growth, the positive series per
  index with a tail correction, and quadrature of the Fourier or Bessel
  integral. Do not settle this silently. Present the options to the maintainer
  with measured accuracy and cost.

## Tests

Test against values that do not come from the code under test. Available
checks for `h = 1`:

- `d = 1`, `s = 1/2`: `ω_k = 4/(π(4k² - 1))` and the total sum is `4/π`.
- `d = 1`, any `s`: the total sum equals `(1 + s)/s · ω_1`.
- `d = 2`, `s = 1/2`, binary64 reference values from the notes:
  `ω_(1,0) = 0.2801859114563488`, `ω_(1,1) = 0.047013465725521515`,
  `ω_(2,0) = 0.02745012627660079`. The total sum is `≈ 1.9161827974`.
  For sanity checks only: `ω_(3,2) ≈ 3.277848e-3`, `ω_(10,0) ≈ 1.614121e-4`,
  `ω_(25,0) ≈ 1.0208e-5`.
- `d = 2`, any `s`:
  `ω_(2,0) = (2(1 - s) ω_(1,0) - (s + 4) ω_(1,1))/(s + 2)`, and the total sum
  is `(4 ω_(1,0) - 2 ω_(1,1) - (2 + s) ω_(2,0))/s`.
- Fourier symbol, any `d`:
  `Σ_{k≠0} ω_k (1 - cos(k·ξ)) = (4 Σ_j sin²(ξ_j/2))^s`. This holds for the
  full sum. A sum truncated at `|k| ≤ K` is off by `O(K^(-2s))`, so use loose
  tolerances.
- Limits: as `s → 1` the weights at the `2d` nearest neighbours tend to 1,
  all others to 0, and the total sum to `2d`. As `s → 0` all weights tend to 0
  and the total sum to 1.
- Structure: positivity, the symmetries above, the scaling in `h`, and decay
  like `|k|^(-d-2s)`.
- `Float64` results against the same code run in `BigFloat`.

Cover values of `s` near 0 and near 1, not only `s = 1/2`. Report accuracy as
measured errors, not as "tests pass".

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

## Keeping the documents honest

- When functions land, replace the "Draft interface" section of `README.md`
  with real, tested usage, and update the status note there and the "Current
  state" paragraph here.
- Do not describe features that do not exist.

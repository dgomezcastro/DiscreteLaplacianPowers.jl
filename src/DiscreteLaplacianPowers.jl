"""
    DiscreteLaplacianPowers

Weights of the fractional powers `(-Δ_h)^s` and `(-Δ_h)^(-s)`, `0 < s < 1`, of
the discrete Laplacian on the uniform grid `hℤ^d`, in any dimension `d ≥ 1`.

    (-Δ_h)^s[Φ]_n    = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m)        direct case
    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m                     inverse case, needs 2s < d

[`weightsPDL`](@ref)`(s, K, d; h)` covers both cases in every dimension: a
positive exponent gives the weights of the direct case and a negative one
those of the inverse case. [`totalweight`](@ref)`(s, d; h)` is the total sum
of the direct case. Dimensions 1 and 2 also have their own functions:

| | `d = 1` | `d = 2` |
| --- | --- | --- |
| `ω^(s)_k(h)` | [`weights1d`](@ref) | [`weights2d`](@ref) |
| `Σ_{k≠0} ω^(s)_k(h)` | [`totalweight1d`](@ref) | [`totalweight2d`](@ref) |
| `ω^(-s)_k(h)` | [`inverseweights1d`](@ref) | [`inverseweights2d`](@ref) |

The weights are returned at nonnegative indices: as a `Vector` in dimension
1, as a `Symmetric` matrix in dimension 2, and as an array with `d`
dimensions from dimension 3 on.

The formulas and their proofs are in `lecture_notes/lecture_notes.tex`. Each
docstring cites the label of the formula it implements.
"""
module DiscreteLaplacianPowers

using LinearAlgebra: Symmetric
using SpecialFunctions: gamma

export weightsPDL, totalweight
export weights1d, totalweight1d, inverseweights1d
export weights2d, totalweight2d, inverseweights2d

include("arguments.jl")
include("dimension1.jl")
include("bessel.jl")
include("quadrature.jl")
include("dimension2.jl")
include("anydimension.jl")

end # module

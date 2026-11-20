"""
    PowersDiscreteLaplacian

Weights of the fractional powers `(-Δ_h)^s` and `(-Δ_h)^(-s)`, `0 < s < 1`, of
the discrete Laplacian on the uniform grid `hℤ^d`, for `d = 1` and `d = 2`.

    (-Δ_h)^s[Φ]_n    = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m)
    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m            (needs 2s < d)

| | `d = 1` | `d = 2` |
| --- | --- | --- |
| `ω^(s)_k(h)` | [`weights1d`](@ref) | [`weights2d`](@ref) |
| `Σ_{k≠0} ω^(s)_k(h)` | [`totalweight1d`](@ref) | [`totalweight2d`](@ref) |
| `ω^(-s)_k(h)` | [`inverseweights1d`](@ref) | [`inverseweights2d`](@ref) |

The formulas and their proofs are in `lecture_notes/lecture_notes.tex`. Each
docstring cites the label of the formula it implements.
"""
module PowersDiscreteLaplacian

using SpecialFunctions: gamma

export weights1d, totalweight1d, inverseweights1d
export weights2d, totalweight2d, inverseweights2d

include("arguments.jl")
include("dimension1.jl")
include("bessel.jl")
include("dimension2.jl")

end # module

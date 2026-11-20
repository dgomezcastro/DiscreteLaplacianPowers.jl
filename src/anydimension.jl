# Any dimension d ≥ 1 and both signs of the exponent. Dimensions 1 and 2 go
# to their own functions; from dimension 3 on the result is an array with d
# dimensions.

"""
    weightsPDL(s, K, d; h = 1, rtol = eps, step = π² / (2 + 2d - log(rtol)))

Weights of the power `(-Δ_h)^s` of the discrete Laplacian on the grid `hℤ^d`,
in dimension `d ≥ 1` and with grid spacing `h`. The sign of the exponent `s`
selects the operator.

Direct case, `0 < s < 1`: the weights `ω^(s)_k(h)` of

    (-Δ_h)^s[Φ]_n = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m),    n, m ∈ ℤ^d.

Inverse case, `-1 < s < 0`, which needs `2|s| < d`: the weights `ω^(s)_k(h)`
of the convolution

    (-Δ_h)^s[Φ]_n = Σ_m ω^(s)_{n-m}(h) Φ_m,    n, m ∈ ℤ^d.

The superscript of a weight is the exponent of its operator, so
`weightsPDL(-0.3, K, d)` returns `ω^(-0.3)_k(h)`, the weights of
`(-Δ_h)^(-0.3)`. In both cases the grid spacing enters through
`ω^(s)_k(h) = h^(-2s) ω^(s)_k(1)`.

# Result

The result holds the weights at the indices with coordinates between 0 and
`K`. Its type depends on the dimension:

| `d` | Result | Index map |
| --- | --- | --- |
| 1, direct | `Vector` of length `K` | `ω[k] = ω^(s)_k(h)` for `k = 1, …, K` |
| 1, inverse | `Vector` of length `K + 1` | `ω[k+1] = ω^(s)_k(h)` for `k = 0, …, K` |
| 2 | `Symmetric` matrix, `(K+1) × (K+1)` | `W[m+1, n+1] = ω^(s)_(m,n)(h)` |
| ≥ 3 | `Array` with `d` dimensions, `(K+1)^d` entries | `W[k_1+1, …, k_d+1] = ω^(s)_k(h)` |

The weights at the other indices follow by symmetry: they do not change when
coordinates of the index change sign or are permuted. In the direct case the
origin is not a weight, `ω^(s)_0 = 0` by convention: its entry is zero for
`d ≥ 2`, and it is not stored for `d = 1`. In the inverse case the weight of
the origin is part of the result. For `d ≥ 3` the array does not change when
its dimensions are permuted.

# Method

Dimension 1 uses the closed forms of [`weights1d`](@ref) and
[`inverseweights1d`](@ref), and ignores `rtol` and `step`. Dimension 2 is
[`weights2d`](@ref) or [`inverseweights2d`](@ref). For `d ≥ 3` the weights come
from the same quadrature (`eq:bessel-quadrature` in the lecture notes, with
`σ = s`) of the Bessel integral (`eq:discrete-weights-bessel` and
`eq:inverse-discrete-convolution`),

    ω^(s)_k(1) = 1/|Γ(-s)| ∫_0^∞ e^(-2dt) I_{k_1}(2t) ⋯ I_{k_d}(2t) t^(-1-s) dt,

followed by the scaling by `h^(-2s)`.

# Accuracy

The keywords `rtol` and `step` are those of [`weights2d`](@ref). The default
step decreases with the dimension, because the constant in the discretisation
error grows with it. With the defaults the relative error of every weight is a
few units of roundoff. With a larger `rtol` it is of the order of `rtol`, and
was measured below `2d · rtol` in dimensions up to 5.

The array has `(K+1)^d` entries: in double precision, 62 MB for `K = 200` in
dimension 3.

# Example

```jldoctest
julia> W = weightsPDL(0.5, 10, 3);

julia> size(W)
(11, 11, 11)

julia> W[4, 3, 2] == W[2, 4, 3]
true

julia> weightsPDL(0.5, 10, 1) == weights1d(0.5, 10)
true

julia> weightsPDL(-0.5, 10, 2) == inverseweights2d(0.5, 10)
true

julia> weightsPDL(0.5, 10, 2; h = 0.1) ≈ 10 * weightsPDL(0.5, 10, 2)
true
```

Throws a `DomainError` unless `0 < |s| < 1`, `2|s| < d` when `s < 0`, `K ≥ 0`,
`d ≥ 1`, `h > 0`, `0 < rtol < 1` and `step > 0`.

See also [`totalweight`](@ref).
"""
function weightsPDL(s::Real, K::Integer, d::Integer; h::Real = 1,
                    rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol, d))
    _check_dimension(d); _check_signed_exponent(s, d); _check_index(K); _check_spacing(h)
    _check_accuracy(rtol, step)
    if d == 1
        return s > 0 ? weights1d(s, K; h) : inverseweights1d(-s, K; h)
    elseif d == 2
        return s > 0 ? weights2d(s, K; h, rtol, step) : inverseweights2d(-s, K; h, rtol, step)
    end
    T = _realtype(s, h)
    σ = T(s)
    W = _symmetrize!(_unit_table(σ, Val(Int(d)), Int(K), T(rtol), T(step)))
    return _rescale!(W, T(h), σ)
end

"""
    totalweight(s, d; h = 1, rtol = eps, step = π² / (2 + 2d - log(rtol)))

Total sum `Σ_{k≠0} ω^(s)_k(h)` of the weights of `(-Δ_h)^s`, `0 < s < 1`, in
dimension `d ≥ 1`. It is the diagonal coefficient of the operator:

    (-Δ_h)^s[Φ]_n = totalweight(s, d; h) Φ_n - Σ_{m ≠ n} ω^(s)_{n-m}(h) Φ_m.

Dimension 1 uses the closed form of [`totalweight1d`](@ref), and ignores
`rtol` and `step`. For `d ≥ 2` it is computed from three weights by the
identity

    Σ_{k≠0} ω^(s)_k(1) = (2d ω^(s)_(1,0,…,0) - 2(d-1) ω^(s)_(1,1,0,…,0)
                           - (2 + s) ω^(s)_(2,0,…,0)) / s,

which for `d = 2` is the display after `eq:two-dimensional-recurrence` in the
lecture notes, and in general follows from the derivation in
`app:two-dimensional-recurrence`. It is not obtained by adding up weights,
whose tail decays only like `K^(-2s)`.

This sum exists only in the direct case. The weights of the inverse case,
[`weightsPDL`](@ref) with `s < 0`, are not summable, so a negative exponent is
rejected here.

The keywords `rtol` and `step` are those of [`weights2d`](@ref). Throws a
`DomainError` unless `0 < s < 1`, `d ≥ 1`, `h > 0`, `0 < rtol < 1` and
`step > 0`.
"""
function totalweight(s::Real, d::Integer; h::Real = 1,
                     rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol, d))
    _check_exponent(s); _check_dimension(d); _check_spacing(h); _check_accuracy(rtol, step)
    d == 1 && return totalweight1d(s; h)
    T = _realtype(s, h)
    σ = T(s)
    return _unit_total(σ, Val(Int(d)), T(rtol), T(step)) * T(h)^(-2σ)
end

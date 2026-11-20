# Dimension 2: the quadrature of `quadrature.jl`, returned as a `Symmetric`
# matrix.

"""
    weights2d(s, K; h = 1, rtol = eps, step = π² / (6 - log(rtol)))

Weights of the positive power `(-Δ_h)^s`, `0 < s < 1`, in dimension 2:

    (-Δ_h)^s[Φ]_n = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m),    n, m ∈ ℤ².

Returns the `(K+1) × (K+1)` matrix `W`, of type `Symmetric` from
LinearAlgebra, with `W[m+1, n+1] = ω^(s)_(m,n)(h)` for `0 ≤ m, n ≤ K`. The
other quadrants follow from `ω^(s)_(±m,±n) = ω^(s)_(m,n)`. `W[1, 1] = 0`, the
convention `ω^(s)_0 = 0`. Only the triangle `m ≥ n` is computed and stored;
`Matrix(W)` gives a dense copy.

# Method

The weights are computed from the Bessel integral
(`eq:discrete-weights-bessel` in the lecture notes),

    ω^(s)_(m,n)(1) = 1/|Γ(-s)| ∫_0^∞ e^(-4t) I_m(2t) I_n(2t) t^(-1-s) dt,

by the trapezoidal rule in the variable `x = log t` (`eq:bessel-quadrature`),
and then scaled, `ω^(s)_k(h) = h^(-2s) ω^(s)_k(1)`. All terms of the sum are
positive, so far weights keep their relative accuracy.

# Accuracy

- `rtol`: target relative accuracy. It sets where the sum is cut and replaced
  by geometric tails, and the accuracy of the Bessel functions. The default is
  the machine epsilon of the result type.
- `step`: step of the trapezoidal rule in `log t`. The discretisation error
  decays like `exp(-π²/step)`. The default is tied to `rtol` so that this
  error stays below it, and is about `0.23` in double precision.

With the defaults the relative error of every weight is a few units of
roundoff. A larger `rtol` uses fewer nodes, and the relative error is then of
the order of `rtol`: it was measured below `rtol` for `s` between 0.2 and 0.8,
and below `3.1 rtol` for all `s`. The largest errors are at the index `(1, 0)`
when `s` is close to 1. Passing `step` alone changes only the discretisation
error.

# Example

```jldoctest
julia> W = weights2d(0.5, 25);

julia> W[2, 1] ≈ 0.2801859114563488
true

julia> W[26, 1] ≈ 1.020842918806304e-5
true

julia> W[1, 26] == W[26, 1]
true
```

Throws a `DomainError` unless `0 < s < 1`, `K ≥ 0`, `h > 0`, `0 < rtol < 1`
and `step > 0`.

See also [`totalweight2d`](@ref), [`inverseweights2d`](@ref), and
[`weightsPDL`](@ref) for any dimension.
"""
function weights2d(s::Real, K::Integer; h::Real = 1,
                   rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol, 2))
    _check_exponent(s); _check_index(K); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    W = _unit_table(σ, Val(2), Int(K), T(rtol), T(step))
    return Symmetric(_rescale!(W, T(h), σ), :L)
end

"""
    totalweight2d(s; h = 1, rtol = eps, step = π² / (6 - log(rtol)))

Total sum `Σ_{k≠0} ω^(s)_k(h)` of the weights of `(-Δ_h)^s` in dimension 2.
It is the diagonal coefficient of the operator:

    (-Δ_h)^s[Φ]_n = totalweight2d(s; h) Φ_n - Σ_{m ≠ n} ω^(s)_{n-m}(h) Φ_m.

Computed from three weights by the identity

    Σ_{k≠0} ω^(s)_k(1) = (4 ω^(s)_(1,0) - 2 ω^(s)_(1,1) - (2 + s) ω^(s)_(2,0)) / s

(the display after `eq:two-dimensional-recurrence` in the lecture notes). It
is not obtained by adding up weights, whose tail decays only like `K^(-2s)`.

This sum exists only for the positive power. The weights of the negative
power are not summable, so there is no analogue for [`inverseweights2d`](@ref).

The keywords `rtol` and `step` are those of [`weights2d`](@ref). Throws a
`DomainError` unless `0 < s < 1`, `h > 0`, `0 < rtol < 1` and `step > 0`.
"""
function totalweight2d(s::Real; h::Real = 1,
                       rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol, 2))
    _check_exponent(s); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    return _unit_total(σ, Val(2), T(rtol), T(step)) * T(h)^(-2σ)
end

"""
    inverseweights2d(s, K; h = 1, rtol = eps, step = π² / (6 - log(rtol)))

Weights of the negative power `(-Δ_h)^(-s)`, `0 < s < 1`, in dimension 2:

    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m,    n, m ∈ ℤ².

Returns the `(K+1) × (K+1)` matrix `W`, of type `Symmetric` from
LinearAlgebra, with `W[m+1, n+1] = ω^(-s)_(m,n)(h)` for `0 ≤ m, n ≤ K`, origin
included. The other quadrants follow from `ω^(-s)_(±m,±n) = ω^(-s)_(m,n)`.
Only the triangle `m ≥ n` is computed and stored. The weights decay like
`|k|^(-(2-2s))` and are not summable.

The weights are computed from the Bessel integral
(`eq:inverse-discrete-convolution` in the lecture notes),

    ω^(-s)_(m,n)(1) = 1/Γ(s) ∫_0^∞ e^(-4t) I_m(2t) I_n(2t) t^(s-1) dt,

by the trapezoidal rule in `x = log t` (`eq:bessel-quadrature` with `σ = -s`),
and then scaled, `ω^(-s)_k(h) = h^(2s) ω^(-s)_k(1)`.

The keywords `rtol` and `step` are those of [`weights2d`](@ref). The number of
nodes grows as `s` approaches 1, where the weights blow up. Throws a
`DomainError` unless `0 < s < 1`, `K ≥ 0`, `h > 0`, `0 < rtol < 1` and
`step > 0`.

# Example

```jldoctest
julia> W = inverseweights2d(0.5, 25);

julia> W[1, 1] ≈ 0.6428822482944577
true

julia> W[26, 1] ≈ 0.006367476498936015
true
```

See also [`weights2d`](@ref), and [`weightsPDL`](@ref) for any dimension.
"""
function inverseweights2d(s::Real, K::Integer; h::Real = 1,
                          rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol, 2))
    _check_exponent(s); _check_index(K); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    W = _unit_table(-σ, Val(2), Int(K), T(rtol), T(step))
    return Symmetric(_rescale!(W, T(h), -σ), :L)
end

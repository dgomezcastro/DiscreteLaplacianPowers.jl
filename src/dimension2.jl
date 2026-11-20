# Dimension 2: trapezoidal rule in x = log t for the Bessel integral.
#
# For σ = s (positive power, k ≠ 0) or σ = -s (negative power, any k),
#
#   ω^(σ)_(m,n)(1) = 1/|Γ(-σ)| ∫_0^∞ b_m(2t) b_n(2t) t^(-1-σ) dt,
#   b_m(z) = exp(-z) I_m(z),
#
# (`eq:discrete-weights-bessel` and its analogue for the negative power).
# With t = e^x and nodes t_j = e^(jη),
#
#   ω^(σ)_(m,n)(1) ≈ η/|Γ(-σ)| Σ_j t_j^(-σ) b_m(2 t_j) b_n(2 t_j),
#
# (`eq:bessel-quadrature`). All terms are positive and the nodes do not depend
# on (m, n). Everything is computed on the unit grid. The public functions
# multiply by the power of `h` as their last step.

_default_rtol(s::Real, h::Real) = eps(_realtype(s, h))

# The discretisation error of the trapezoidal rule decays like exp(-π²/step),
# with a constant measured to be below 100. This choice makes exp(-π²/step)
# equal to exp(-6) ≈ 0.0025 times the tolerance, so the error stays below it.
# (An invalid `rtol` gets a dummy step here and is reported by `_check_accuracy`.)
_default_step(rtol::Real) = 0 < rtol < 1 ? π^2 / (6 - log(rtol)) : one(float(rtol))

# 1 + r + r² + ⋯ with r = exp(-a), a > 0
_geometric(a) = -inv(expm1(-a))

"""
    _unit_table2d(σ, K, rtol, step)

Matrix `W` with `W[m+1, n+1] = ω^(σ)_(m,n)(1)` for `0 ≤ m, n ≤ K`, where
`σ = s` for the positive power and `σ = -s` for the negative one. For `σ > 0`
the entry `W[1, 1]` is set to zero.

The sum over the nodes `t_j = exp(j * step)` is cut at `t ≈ rtol` on the left
and at `t ≈ 2K² rtol^(-1/(2+σ))` on the right. Beyond those nodes the terms
are geometric to relative accuracy `rtol`, with ratios `exp(-(m+n-σ) step)`
and `exp(-(1+σ) step)`, and are summed in closed form
(`eq:bessel-quadrature-tails` in the lecture notes).
"""
function _unit_table2d(σ::T, K::Int, rtol::T, step::T) where {T<:AbstractFloat}
    L = Float64(-log(rtol))
    η = step
    jfirst = floor(Int, -L / Float64(η))
    jlast = ceil(Int, (log(2.0 * max(K, 1)^2) + L / (2 + Float64(σ))) / Float64(η))

    W = zeros(T, K + 1, K + 1)
    b = Vector{T}(undef, K + 1)
    ratios = Vector{T}(undef, K)
    tol = rtol / 16
    tiny = floatmin(T)
    righttail = _geometric((1 + σ) * η)

    for j in jfirst:jlast
        t = exp(j * η)
        _scaled_besseli!(b, ratios, 2t, K, L, tol)
        # b is decreasing in the order: skip the orders that have underflowed
        M = K
        @inbounds while M > 0 && b[M+1] < tiny
            M -= 1
        end
        w = η * t^(-σ)
        if j == jfirst
            # this node carries the whole left tail, one geometric sum per entry
            @inbounds for n in 0:M, m in n:M
                (m == 0 && σ > 0) && continue
                W[m+1, n+1] += w * _geometric((m + n - σ) * η) * b[m+1] * b[n+1]
            end
        else
            j == jlast && (w *= righttail)
            @inbounds for n in 0:M
                wb = w * b[n+1]
                @simd for m in n:M
                    W[m+1, n+1] += wb * b[m+1]
                end
            end
        end
    end

    σ > 0 && (W[1, 1] = zero(T))
    scale = inv(abs(gamma(-σ)))
    @inbounds for n in 0:K, m in n:K
        W[m+1, n+1] *= scale
        W[n+1, m+1] = W[m+1, n+1]
    end
    return W
end

"""
    weights2d(s, K; h = 1, rtol = eps, step = π² / (6 - log(rtol)))

Weights of the positive power `(-Δ_h)^s`, `0 < s < 1`, in dimension 2:

    (-Δ_h)^s[Φ]_n = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m),    n, m ∈ ℤ².

Returns the `(K+1) × (K+1)` matrix `W` with
`W[m+1, n+1] = ω^(s)_(m,n)(h)` for `0 ≤ m, n ≤ K`. The other quadrants follow
from `ω^(s)_(±m,±n) = ω^(s)_(m,n)`, and `W` is symmetric. `W[1, 1] = 0`, the
convention `ω^(s)_0 = 0`.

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
roundoff. A larger `rtol` uses fewer nodes, and the relative error stays
below `rtol`. Passing `step` alone changes only the discretisation error.

# Example

```jldoctest
julia> W = weights2d(0.5, 25);

julia> W[2, 1] ≈ 0.2801859114563488
true

julia> W[26, 1] ≈ 1.020842918806304e-5
true
```

Throws a `DomainError` unless `0 < s < 1`, `K ≥ 0`, `h > 0`, `0 < rtol < 1`
and `step > 0`.

See also [`totalweight2d`](@ref), [`inverseweights2d`](@ref).
"""
function weights2d(s::Real, K::Integer; h::Real = 1,
                   rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol))
    _check_exponent(s); _check_index(K); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    return _rescale!(_unit_table2d(σ, Int(K), T(rtol), T(step)), T(h), σ)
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
                       rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol))
    _check_exponent(s); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    W = _unit_table2d(σ, 2, T(rtol), T(step))
    return (4 * W[2, 1] - 2 * W[2, 2] - (2 + σ) * W[3, 1]) / σ * T(h)^(-2σ)
end

"""
    inverseweights2d(s, K; h = 1, rtol = eps, step = π² / (6 - log(rtol)))

Weights of the negative power `(-Δ_h)^(-s)`, `0 < s < 1`, in dimension 2:

    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m,    n, m ∈ ℤ².

Returns the `(K+1) × (K+1)` matrix `W` with
`W[m+1, n+1] = ω^(-s)_(m,n)(h)` for `0 ≤ m, n ≤ K`, origin included. The
other quadrants follow from `ω^(-s)_(±m,±n) = ω^(-s)_(m,n)`, and `W` is
symmetric. The weights decay like `|k|^(-(2-2s))` and are not summable.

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
"""
function inverseweights2d(s::Real, K::Integer; h::Real = 1,
                          rtol::Real = _default_rtol(s, h), step::Real = _default_step(rtol))
    _check_exponent(s); _check_index(K); _check_spacing(h); _check_accuracy(rtol, step)
    T = _realtype(s, h)
    σ = T(s)
    return _rescale!(_unit_table2d(-σ, Int(K), T(rtol), T(step)), T(h), -σ)
end

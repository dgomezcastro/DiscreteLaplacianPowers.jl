# Dimension 1: closed forms and two-term recurrences.
#
# Everything is computed on the unit grid. The public functions multiply by
# the power of `h` as their last step.

# ω^(s)_1(1) = s 4^s Γ(s + 1/2) / (√π Γ(2 + s))
_first_weight1d(σ::T) where {T} = σ * T(4)^σ * gamma(σ + T(1) / 2) / (sqrt(T(π)) * gamma(2 + σ))

# Σ_{k≠0} ω^(s)_k(1) = 4^s Γ(s + 1/2) / (√π Γ(1 + s))
_unit_total1d(σ::T) where {T} = T(4)^σ * gamma(σ + T(1) / 2) / (sqrt(T(π)) * gamma(1 + σ))

# ω^(-s)_0(1) = Γ(1/2 - s) / (4^s √π Γ(1 - s))
_origin_inverse1d(σ::T) where {T} = gamma(T(1) / 2 - σ) / (T(4)^σ * sqrt(T(π)) * gamma(1 - σ))

function _unit_weights1d(σ::T, K::Int) where {T}
    ω = Vector{T}(undef, K)
    K == 0 && return ω
    ω[1] = _first_weight1d(σ)
    for k in 1:K-1
        ω[k+1] = (k - σ) / (k + 1 + σ) * ω[k]
    end
    return ω
end

function _unit_inverseweights1d(σ::T, K::Int) where {T}
    ω = Vector{T}(undef, K + 1)
    ω[1] = _origin_inverse1d(σ)
    for k in 0:K-1
        ω[k+2] = (k + σ) / (k + 1 - σ) * ω[k+1]
    end
    return ω
end

"""
    weights1d(s, K; h = 1)

Weights of the positive power `(-Δ_h)^s`, `0 < s < 1`, in dimension 1:

    (-Δ_h)^s[Φ]_n = Σ_{m ≠ n} ω^(s)_{n-m}(h) (Φ_n - Φ_m).

Returns the vector `ω` of length `K` with `ω[k] = ω^(s)_k(h)` for
`k = 1, …, K`. The weights are even, `ω^(s)_{-k} = ω^(s)_k`, and
`ω^(s)_0 = 0` by convention, so the origin is not stored.

The first weight comes from the closed form and the rest from the recurrence

    ω^(s)_1(1) = s 4^s Γ(s + 1/2) / (√π Γ(2 + s)),
    ω^(s)_{k+1}(1) = (k - s)/(k + 1 + s) ω^(s)_k(1),

(`eq:one-dimensional-weight-recurrence` in the lecture notes), followed by the
scaling `ω^(s)_k(h) = h^(-2s) ω^(s)_k(1)`. The result has the floating-point
type of `s` and `h`.

Throws a `DomainError` unless `0 < s < 1`, `K ≥ 0` and `h > 0`.

See also [`totalweight1d`](@ref), [`inverseweights1d`](@ref).
"""
function weights1d(s::Real, K::Integer; h::Real = 1)
    _check_exponent(s); _check_index(K); _check_spacing(h)
    T = _realtype(s, h)
    σ = T(s)
    return _rescale!(_unit_weights1d(σ, Int(K)), T(h), σ)
end

"""
    totalweight1d(s; h = 1)

Total sum `Σ_{k≠0} ω^(s)_k(h)` of the weights of `(-Δ_h)^s` in dimension 1.
It is the diagonal coefficient of the operator:

    (-Δ_h)^s[Φ]_n = totalweight1d(s; h) Φ_n - Σ_{m ≠ n} ω^(s)_{n-m}(h) Φ_m.

Computed from the closed form `h^(-2s) 4^s Γ(s + 1/2) / (√π Γ(1 + s))`, the
display after `eq:one-dimensional-weight-recurrence` in the lecture notes. It
is not obtained by adding up weights, whose tail decays only like `K^(-2s)`.

This sum exists only for the positive power. The weights of the negative
power are not summable, so there is no analogue for [`inverseweights1d`](@ref).

Throws a `DomainError` unless `0 < s < 1` and `h > 0`.
"""
function totalweight1d(s::Real; h::Real = 1)
    _check_exponent(s); _check_spacing(h)
    T = _realtype(s, h)
    σ = T(s)
    return _unit_total1d(σ) * T(h)^(-2σ)
end

"""
    inverseweights1d(s, K; h = 1)

Weights of the negative power `(-Δ_h)^(-s)` in dimension 1, which requires
`0 < s < 1/2`:

    (-Δ_h)^(-s)[Φ]_n = Σ_m ω^(-s)_{n-m}(h) Φ_m.

Returns the vector `ω` of length `K + 1` with `ω[k+1] = ω^(-s)_k(h)` for
`k = 0, …, K`. The weights are even, `ω^(-s)_{-k} = ω^(-s)_k`. They decay like
`|k|^(-(1-2s))` and are not summable.

The origin weight comes from the closed form and the rest from the recurrence

    ω^(-s)_0(1) = Γ(1/2 - s) / (4^s √π Γ(1 - s)),
    ω^(-s)_{k+1}(1) = (k + s)/(k + 1 - s) ω^(-s)_k(1),

(`eq:inverse-one-dimensional-recurrence` in the lecture notes), followed by
the scaling `ω^(-s)_k(h) = h^(2s) ω^(-s)_k(1)`.

Throws a `DomainError` unless `0 < s < 1/2`, `K ≥ 0` and `h > 0`.

See also [`weights1d`](@ref).
"""
function inverseweights1d(s::Real, K::Integer; h::Real = 1)
    _check_exponent(s); _check_index(K); _check_spacing(h)
    2s < 1 || throw(DomainError(s, "the negative power in dimension 1 needs the exponent `s` to satisfy s < 1/2"))
    T = _realtype(s, h)
    σ = T(s)
    return _rescale!(_unit_inverseweights1d(σ, Int(K)), T(h), -σ)
end

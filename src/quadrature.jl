# Dimension d ≥ 2: trapezoidal rule in x = log t for the Bessel integral
# (`sec:bessel-quadrature` in the lecture notes).
#
# For σ = s (positive power, k ≠ 0) or σ = -s (negative power, any k),
#
#   ω^(σ)_k(1) = 1/|Γ(-σ)| ∫_0^∞ G_k(t) t^(-1-σ) dt,
#   G_k(t) = b_{k_1}(2t) ⋯ b_{k_d}(2t),    b_m(z) = exp(-z) I_m(z),
#
# (`eq:discrete-weights-bessel` and `eq:inverse-discrete-convolution`). With
# t = e^x and nodes t_j = e^(jη),
#
#   ω^(σ)_k(1) ≈ η/|Γ(-σ)| Σ_j t_j^(-σ) G_k(t_j),
#
# (`eq:bessel-quadrature`). All terms are positive and the nodes do not depend
# on k. Everything is computed on the unit grid. The public functions multiply
# by the power of `h` as their last step.

_default_rtol(s::Real, h::Real) = eps(_realtype(s, h))

# The discretisation error of the trapezoidal rule is C exp(-π²/step) relative
# to the weight. The constant C grows slowly as the step decreases, and by a
# factor between 3 and 4 with each further dimension: at step 0.29 it was
# measured at about 500 in dimension 2 and 67000 in dimension 6. This choice
# makes exp(-π²/step) equal to exp(-2 - 2d) times the tolerance, which keeps
# the error of the order of the tolerance in every dimension. In dimension 2
# it is the step π²/(6 + log(1/ε)) of the lecture notes.
# (An invalid `rtol` gets a dummy step here and is reported by `_check_accuracy`.)
_default_step(rtol::Real, d::Integer) =
    0 < rtol < 1 ? π^2 / (2 + 2d - log(rtol)) : one(float(rtol))

# 1 + r + r² + ⋯ with r = exp(-a), a > 0
_geometric(a) = -inv(expm1(-a))

# Add w b[k_1+1] ⋯ b[k_N+1] to W[k_1+1, …, k_N+1] over the sector
# M ≥ k_1 ≥ ⋯ ≥ k_N ≥ 0. The indices are chosen from the last one to the
# first one, so the innermost loop runs along the first dimension of `W`.
# `Val(R)` is the number of indices still to choose, `lo` the index chosen
# just before, which bounds the next one from below, and `offset` the linear
# index of the entry whose remaining indices are zero.
function _add_node!(W::Array{T}, b::Vector{T}, w::T, M::Int, lo::Int, offset::Int,
                    ::Val{1}) where {T}
    @inbounds @simd for m in lo:M
        W[offset+m] += w * b[m+1]
    end
    return nothing
end
function _add_node!(W::Array{T}, b::Vector{T}, w::T, M::Int, lo::Int, offset::Int,
                    ::Val{R}) where {T,R}
    stride = size(W, 1)^(R - 1)
    @inbounds for m in lo:M
        _add_node!(W, b, w * b[m+1], M, m, offset + m * stride, Val(R - 1))
    end
    return nothing
end

# The same for the first node, which carries the whole left tail: each entry
# gets the geometric sum of ratio exp(-(|k|_1 - σ) η). `total` is the sum of
# the indices already chosen. For σ > 0 the origin is not a weight and is
# skipped.
function _add_first_node!(W::Array{T}, b::Vector{T}, w::T, η::T, σ::T, M::Int, lo::Int,
                          offset::Int, total::Int, ::Val{1}) where {T}
    @inbounds for m in lo:M
        (m + total == 0 && σ > 0) && continue
        W[offset+m] += w * _geometric((m + total - σ) * η) * b[m+1]
    end
    return nothing
end
function _add_first_node!(W::Array{T}, b::Vector{T}, w::T, η::T, σ::T, M::Int, lo::Int,
                          offset::Int, total::Int, ::Val{R}) where {T,R}
    stride = size(W, 1)^(R - 1)
    @inbounds for m in lo:M
        _add_first_node!(W, b, w * b[m+1], η, σ, M, m, offset + m * stride, total + m,
                         Val(R - 1))
    end
    return nothing
end

"""
    _unit_table(σ, Val(d), K, rtol, step)

Array `W` with `d` dimensions and `K + 1` entries along each, holding
`W[k_1+1, …, k_d+1] = ω^(σ)_k(1)` in the sector `K ≥ k_1 ≥ ⋯ ≥ k_d ≥ 0`, where
`σ = s` for the positive power and `σ = -s` for the negative one. The entries
outside the sector are zero: they follow by permuting the indices. For `σ > 0`
the origin `W[1, …, 1]` is set to zero.

The sum over the nodes `t_j = exp(j * step)` is cut at `t ≈ rtol` on the left
and at `t ≈ d K² rtol^(-1/(1+d/2+σ))` on the right. Beyond those nodes the
terms are geometric to relative accuracy `rtol`, with ratios
`exp(-(k_1+⋯+k_d-σ) step)` and `exp(-(d/2+σ) step)`, and are summed in closed
form (`eq:bessel-quadrature-tails` in the lecture notes).
"""
function _unit_table(σ::T, ::Val{N}, K::Int, rtol::T, step::T) where {T<:AbstractFloat,N}
    L = Float64(-log(rtol))
    η = step
    jfirst = floor(Int, -L / Float64(η))
    jlast = ceil(Int, (log(Float64(N) * max(K, 1)^2) + L / (1 + N / 2 + Float64(σ))) / Float64(η))

    W = zeros(T, ntuple(_ -> K + 1, Val(N)))
    b = Vector{T}(undef, K + 1)
    ratios = Vector{T}(undef, K)
    tol = rtol / 16
    tiny = floatmin(T)
    prefactor = η / abs(gamma(-σ))
    righttail = _geometric((T(N) / 2 + σ) * η)

    for j in jfirst:jlast
        t = exp(j * η)
        _scaled_besseli!(b, ratios, 2t, K, L, tol)
        # b is decreasing in the order: skip the orders that have underflowed
        M = K
        @inbounds while M > 0 && b[M+1] < tiny
            M -= 1
        end
        w = prefactor * t^(-σ)
        if j == jfirst
            _add_first_node!(W, b, w, η, σ, M, 0, 1, 0, Val(N))
        else
            # the last node carries the whole right tail
            j == jlast && (w *= righttail)
            _add_node!(W, b, w, M, 0, 1, Val(N))
        end
    end

    σ > 0 && (W[1] = zero(T))
    return W
end

# Indices in decreasing order, without allocating.
_sorted(k::Tuple{}) = k
_sorted(k::Tuple) = _insert(first(k), _sorted(Base.tail(k)))
_insert(i::Int, k::Tuple{}) = (i,)
_insert(i::Int, k::Tuple) = i >= first(k) ? (i, k...) : (first(k), _insert(i, Base.tail(k))...)

# Fill the whole array from the sector k_1 ≥ ⋯ ≥ k_d: the weights do not
# change when the coordinates of the index are permuted.
function _symmetrize!(W::Array)
    @inbounds for I in CartesianIndices(W)
        J = CartesianIndex(_sorted(Tuple(I)))
        I == J || (W[I] = W[J])
    end
    return W
end

# Total sum Σ_{k≠0} ω^(s)_k(1) in dimension d ≥ 2, from three weights:
#
#   Σ_{k≠0} ω^(s)_k(1) = (2d ω^(s)_(1,0,…,0) - 2(d-1) ω^(s)_(1,1,0,…,0)
#                          - (2 + s) ω^(s)_(2,0,…,0)) / s.
#
# For d = 2 this is the display after `eq:two-dimensional-recurrence` in the
# lecture notes. The derivation in `app:two-dimensional-recurrence` gives the
# general case: with λ = 2d - 2 Σ_j cos ξ_j and c_k the Fourier coefficients
# of λ^s, the identity ∂_{ξ_1}(λ^(s+1)) = (s+1) λ^s ∂_{ξ_1}λ reads
#
#   (k_1+1+s) c_{k+e_1} + k_1 Σ_{j≥2} c_{k+e_j}
#       = 2d k_1 c_k - (k_1-1-s) c_{k-e_1} - k_1 Σ_{j≥2} c_{k-e_j}.
#
# At k = e_1, with c_k = -ω^(s)_k(1) for k ≠ 0 and c_0 the total sum, and by
# the symmetry c_{e_1±e_j} = c_(1,1,0,…,0), this is the formula above.
function _unit_total(σ::T, ::Val{N}, rtol::T, step::T) where {T<:AbstractFloat,N}
    W = _unit_table(σ, Val(N), 2, rtol, step)
    # linear indices in a 3 × ⋯ × 3 array: (1,0,…,0) ↦ 2, (2,0,…,0) ↦ 3, (1,1,0,…,0) ↦ 5
    return (2N * W[2] - 2 * (N - 1) * W[5] - (2 + σ) * W[3]) / σ
end

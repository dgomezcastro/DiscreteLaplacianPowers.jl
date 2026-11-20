# Exponentially scaled modified Bessel functions b_m(z) = exp(-z) I_m(z) for
# all orders m = 0, …, K at once.
#
# With z = 2t these are the factors of the heat kernel of the unit grid,
# G_k(t) = Π_j b_{|k_j|}(2t)  (`eq:discrete-heat-bessel` in the lecture notes).

"""
    _scaled_besseli!(b, ratios, z, K, L, tol)

Fill `b[m+1] = exp(-z) I_m(z)` for `m = 0, …, K`, for `z > 0`, with relative
accuracy of the order of `tol`. `L = -log(rtol)` sets how far the recurrence
starts and where the large-argument expansion takes over. `ratios` is a work
vector of length at least `K`.

Two regimes, see "Evaluation by quadrature of the Bessel integral" in the
lecture notes (`sec:bessel-quadrature`):

- `z < 4K² + 3L`: backward recurrence for the ratios `I_m / I_{m-1}`,
  normalised by `b_0 + 2 Σ_{m≥1} b_m = 1`;
- otherwise: Hankel's expansion for large argument.
"""
function _scaled_besseli!(b::Vector{T}, ratios::Vector{T}, z::T, K::Int, L::Float64, tol::T) where {T<:AbstractFloat}
    if z >= 4 * K^2 + 3L
        _besseli_large_argument!(b, z, K, tol)
    else
        _besseli_backward!(b, ratios, z, K, L)
    end
    return b
end

# Backward recurrence. With ρ_m = I_m / I_{m-1}, the relation
# I_{m-1} = I_{m+1} + (2m/z) I_m gives ρ_m = 1 / (2m/z + ρ_{m+1}), which is
# stable downwards. The same sweep accumulates q_m = Σ_{j≥m} I_j / I_{m-1}
# through q_m = ρ_m (1 + q_{m+1}), so that exp(z) = I_0 (1 + 2 q_1).
function _besseli_backward!(b::Vector{T}, ratios::Vector{T}, z::T, K::Int, L::Float64) where {T<:AbstractFloat}
    N = K + ceil(Int, sqrt(2L * Float64(z))) + ceil(Int, 2L)
    ρ = zero(T)
    q = zero(T)
    @inbounds for m in N:-1:1
        ρ = inv(2m / z + ρ)
        q = ρ * (1 + q)
        m <= K && (ratios[m] = ρ)
    end
    p = inv(1 + 2q)
    @inbounds b[1] = p
    @inbounds for m in 1:K
        p *= ratios[m]
        b[m+1] = p
    end
    return b
end

# Hankel's expansion, DLMF 10.40.1:
#   exp(-z) I_m(z) ~ (2πz)^(-1/2) Σ_k (-1)^k a_k(m) / z^k,
#   a_k(m) = (4m² - 1)(4m² - 9)⋯(4m² - (2k-1)²) / (k! 8^k).
# The series is asymptotic: it is summed until a term is below the tolerance
# or the terms stop decreasing.
function _besseli_large_argument!(b::Vector{T}, z::T, K::Int, tol::T) where {T<:AbstractFloat}
    prefactor = inv(sqrt(2 * T(π) * z))
    @inbounds for m in 0:K
        μ = T(4) * m^2
        term = one(T)
        acc = one(T)
        k = 0
        while true
            k += 1
            next = -term * (μ - (2k - 1)^2) / (8 * k * z)
            abs(next) >= abs(term) && break
            term = next
            acc += term
            abs(term) <= tol * abs(acc) && break
        end
        b[m+1] = prefactor * acc
    end
    return b
end

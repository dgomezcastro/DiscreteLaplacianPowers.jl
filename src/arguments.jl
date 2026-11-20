# Argument checks and type selection shared by all public functions.

# Floating-point type of the result: wide enough for both the exponent and the
# grid spacing.
_realtype(s::Real, h::Real) = float(promote_type(typeof(s), typeof(h)))

function _check_exponent(s::Real)
    0 < s < 1 || throw(DomainError(s, "the exponent `s` must satisfy 0 < s < 1"))
    return nothing
end

# Exponent of either sign, for the functions that cover the direct and the
# inverse case: 0 < s < 1, or -1 < s < 0 with 2|s| < d.
function _check_signed_exponent(s::Real, d::Integer)
    0 < abs(s) < 1 || throw(DomainError(s, "the exponent `s` must satisfy 0 < |s| < 1"))
    (s > 0 || 2 * abs(s) < d) ||
        throw(DomainError(s, "the inverse case needs the exponent `s` to satisfy 2|s| < d, " *
                             "that is s > -1/2 in dimension 1"))
    return nothing
end

function _check_spacing(h::Real)
    (h > 0 && isfinite(h)) ||
        throw(DomainError(h, "the grid spacing `h` must be positive and finite"))
    return nothing
end

function _check_index(K::Integer)
    K >= 0 || throw(DomainError(K, "the largest index `K` must be nonnegative"))
    return nothing
end

function _check_dimension(d::Integer)
    d >= 1 || throw(DomainError(d, "the dimension `d` must be at least 1"))
    return nothing
end

function _check_accuracy(rtol::Real, step::Real)
    0 < rtol < 1 || throw(DomainError(rtol, "the tolerance `rtol` must satisfy 0 < rtol < 1"))
    (step > 0 && isfinite(step)) ||
        throw(DomainError(step, "the quadrature step `step` must be positive and finite"))
    return nothing
end

# The grid spacing enters only here, as the last operation of every public
# function: ω^(σ)_k(h) = h^(-2σ) ω^(σ)_k(1).
_rescale!(ω::AbstractArray{T}, h::T, σ::T) where {T} = (ω .*= h^(-2σ); ω)

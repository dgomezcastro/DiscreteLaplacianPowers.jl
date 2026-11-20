using DiscreteLaplacianPowers
using Test
using SpecialFunctions: gamma

# Reference values do not come from the code under test:
# - closed forms, evaluated in BigFloat;
# - identities proved in the lecture notes;
# - for d = 2 and s = 1/2, Fourier coefficients of λ^(±1/2) computed in 58-digit
#   arithmetic by tensor Gauss–Legendre quadrature after the substitution
#   (ξ_1, ξ_2) = (πv, πvu) (see "Numerical evaluation" in the appendices of the
#   notes). Their first three entries coincide with the binary64 values
#   printed in the notes.

relerr(a, b) = abs(a - b) / abs(b)

# entry of a first-quadrant table at any index of ℤ²
at(W, i, j) = W[abs(i)+1, abs(j)+1]

# closed forms in d = 1, evaluated in BigFloat and rounded
function exact1d(s, k)
    σ = big(s)
    return Float64(big(4)^σ * gamma(σ + big(1) / 2) / (sqrt(big(π)) * abs(gamma(-σ))) *
                   gamma(k - σ) / gamma(k + 1 + σ))
end
function exactinverse1d(s, k)
    σ = big(s)
    return Float64(gamma(big(1) / 2 - σ) / (big(4)^σ * sqrt(big(π)) * gamma(σ)) *
                   gamma(k + σ) / gamma(k + 1 - σ))
end

# largest residual of the recurrence by diagonals, relative to the size of its terms;
# σ = s (eq:two-dimensional-recurrence) or σ = -s (eq:inverse-two-dimensional-recurrence)
function recurrence_residual(W, σ)
    K = size(W, 1) - 1
    worst = 0.0
    for m in 1:K-1, n in 0:m
        (σ > 0 && (m, n) == (1, 0)) && continue      # that instance involves the origin
        terms = (4m * at(W, m, n), (n + 1 + σ - m) * at(W, m - 1, n),
                 -2m * at(W, m, n - 1), -(m + n + 1 + σ) * at(W, m + 1, n))
        worst = max(worst, abs(sum(terms)) / sum(abs, terms))
    end
    return worst
end

const POSITIVE_HALF = Dict(
    (1, 0) => 2.801859114563488e-01, (1, 1) => 4.701346572552152e-02,
    (2, 0) => 2.745012627660079e-02, (3, 2) => 3.277847995284474e-03,
    (10, 0) => 1.614121126077603e-04, (25, 0) => 1.020842918806304e-05)
const NEGATIVE_HALF = Dict(
    (0, 0) => 6.428822482944577e-01, (1, 0) => 1.638365489530327e-01,
    (1, 1) => 1.050697167961308e-01, (2, 0) => 8.251042538176018e-02,
    (3, 2) => 4.366664009570319e-02, (10, 0) => 1.593596667234096e-02,
    (25, 0) => 6.367476498936015e-03)

@testset "DiscreteLaplacianPowers.jl" begin

    @testset "d = 1, positive power" begin
        @testset "s = 1/2: ω_k = 4/(π(4k² - 1))" begin
            ω = weights1d(0.5, 500)
            @test all(isapprox(ω[k], 4 / (π * (4k^2 - 1)); rtol = 1e-13) for k in 1:500)
            @test totalweight1d(0.5) ≈ 4 / π rtol = 1e-15
        end
        @testset "closed form, s = $s" for s in (0.01, 0.3, 0.5, 0.77, 0.99)
            ω = weights1d(s, 2000)
            @test all(relerr(ω[k], exact1d(s, k)) < 1e-12 for k in (1, 2, 3, 10, 100, 1000, 2000))
            @test totalweight1d(s) ≈ (1 + s) / s * ω[1] rtol = 1e-14
            @test all(>(0), ω)
            @test issorted(ω; rev = true)
        end
        @testset "decay like k^(-1-2s)" begin
            s = 0.4
            ω = weights1d(s, 4000)
            @test ω[4000] / ω[2000] ≈ 2.0^(-1 - 2s) rtol = 1e-5
        end
        @testset "Fourier symbol" begin
            # Σ_{k≠0} ω_k (1 - cos kξ) = (4 sin²(ξ/2))^s, truncated at K with tail O(K^(-2s))
            s, K = 0.8, 20_000
            ω = weights1d(s, K)
            for ξ in (0.3, 1.0, π)
                @test 2 * sum(ω[k] * (1 - cos(k * ξ)) for k in 1:K) ≈ (4 * sin(ξ / 2)^2)^s rtol = 1e-5
            end
        end
        @testset "limits in s" begin
            ω = weights1d(1 - 1e-9, 3)
            @test ω[1] ≈ 1 atol = 1e-7
            @test ω[2] ≈ 0 atol = 1e-7
            @test totalweight1d(1 - 1e-9) ≈ 2 atol = 1e-7
            @test weights1d(1e-9, 3)[1] ≈ 0 atol = 1e-7
            @test totalweight1d(1e-9) ≈ 1 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.35, 0.02
            @test weights1d(s, 20; h) ≈ h^(-2s) .* weights1d(s, 20) rtol = 1e-14
            @test totalweight1d(s; h) ≈ h^(-2s) * totalweight1d(s) rtol = 1e-14
        end
    end

    @testset "d = 1, negative power" begin
        @testset "closed form, s = $s" for s in (0.01, 0.25, 0.4, 0.49)
            ω = inverseweights1d(s, 2000)
            @test length(ω) == 2001
            @test all(relerr(ω[k+1], exactinverse1d(s, k)) < 1e-12 for k in (0, 1, 2, 10, 100, 1000, 2000))
            @test all(>(0), ω)
            @test issorted(ω; rev = true)
        end
        @testset "limit s → 0" begin
            ω = inverseweights1d(1e-9, 3)
            @test ω[1] ≈ 1 atol = 1e-7
            @test ω[2] ≈ 0 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.3, 0.02
            @test inverseweights1d(s, 20; h) ≈ h^(2s) .* inverseweights1d(s, 20) rtol = 1e-14
        end
        @testset "(-Δ)^s (-Δ)^(-s) δ = δ at the origin" begin
            # Σ_{k≠0} ω^(s)_k (ω^(-s)_0 - ω^(-s)_k) = 1; the terms decay like k^(-2)
            s, K = 0.3, 1_000_000
            ω, ωi = weights1d(s, K), inverseweights1d(s, K)
            @test totalweight1d(s) * ωi[1] - 2 * sum(ω[k] * ωi[k+1] for k in 1:K) ≈ 1 atol = 1e-5
        end
    end

    @testset "d = 2, positive power" begin
        @testset "s = 1/2 against Fourier quadrature" begin
            W = weights2d(0.5, 25)
            @test all(relerr(at(W, m, n), ref) < 1e-13 for ((m, n), ref) in POSITIVE_HALF)
            @test totalweight2d(0.5) ≈ 1.9161827973657 rtol = 1e-13
        end
        @testset "structure" begin
            W = weights2d(0.3, 30)
            @test size(W) == (31, 31)
            @test W == W'
            @test W[1, 1] == 0
            @test all(W[m+1, n+1] > 0 for m in 0:30, n in 0:30 if (m, n) != (0, 0))
            @test all(W[m+2, n+1] < W[m+1, n+1] for m in 1:29, n in 0:30)   # decreasing along rows
            @test weights2d(0.3, 0) == zeros(1, 1)
        end
        @testset "identities of the notes, s = $s" for s in (0.02, 0.3, 0.5, 0.7, 0.98)
            W = weights2d(s, 60)
            ω10, ω11, ω20 = W[2, 1], W[2, 2], W[3, 1]
            @test ω20 ≈ (2 * (1 - s) * ω10 - (s + 4) * ω11) / (s + 2) rtol = 1e-12
            @test totalweight2d(s) ≈ (4ω10 - 2ω11 - (2 + s) * ω20) / s rtol = 1e-14
            @test recurrence_residual(W, s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = weights2d(s, 16)
            Wbig = weights2d(big(s), 16; rtol = big"1e-30")
            @test Wbig isa Matrix{BigFloat}
            @test maximum(relerr(W[m+1, n+1], Wbig[m+1, n+1]) for m in 0:16, n in 0:16 if (m, n) != (0, 0)) < 1e-13
            @test relerr(totalweight2d(s), totalweight2d(big(s); rtol = big"1e-30")) < 1e-13
        end
        @testset "decay like |k|^(-2-2s)" begin
            s = 0.4
            W = weights2d(s, 400)
            @test W[401, 1] / W[201, 1] ≈ 2.0^(-2 - 2s) rtol = 1e-3
            @test W[401, 401] / W[201, 201] ≈ 2.0^(-2 - 2s) rtol = 1e-3
        end
        @testset "Fourier symbol" begin
            # Σ_{k≠0} ω_k (1 - cos(k·ξ)) = (4 sin²(ξ_1/2) + 4 sin²(ξ_2/2))^s, tail O(K^(-2s))
            s, K = 0.8, 150
            W = weights2d(s, K)
            for (ξ1, ξ2) in ((π, π), (1.0, 0.4), (0.0, 2.0))
                total = sum((m == 0 ? 1 : 2) * (n == 0 ? 1 : 2) * W[m+1, n+1] * (1 - cos(m * ξ1) * cos(n * ξ2))
                            for m in 0:K, n in 0:K)
                @test total ≈ (4 * sin(ξ1 / 2)^2 + 4 * sin(ξ2 / 2)^2)^s rtol = 1e-3
            end
        end
        @testset "limits in s" begin
            W = weights2d(1 - 1e-9, 2)
            @test W[2, 1] ≈ 1 atol = 1e-7
            @test W[2, 2] ≈ 0 atol = 1e-7
            @test W[3, 1] ≈ 0 atol = 1e-7
            @test totalweight2d(1 - 1e-9) ≈ 4 atol = 1e-7
            @test maximum(weights2d(1e-9, 2)) < 1e-8
            @test totalweight2d(1e-9) ≈ 1 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.35, 0.02
            @test weights2d(s, 8; h) ≈ h^(-2s) .* weights2d(s, 8) rtol = 1e-14
            @test totalweight2d(s; h) ≈ h^(-2s) * totalweight2d(s) rtol = 1e-14
        end
    end

    @testset "d = 2, negative power" begin
        @testset "s = 1/2 against Fourier quadrature" begin
            W = inverseweights2d(0.5, 25)
            @test all(relerr(at(W, m, n), ref) < 1e-13 for ((m, n), ref) in NEGATIVE_HALF)
        end
        @testset "structure" begin
            W = inverseweights2d(0.3, 30)
            @test size(W) == (31, 31)
            @test W == W'
            @test all(>(0), W)
            @test all(W[m+2, n+1] < W[m+1, n+1] for m in 0:29, n in 0:30)
            @test size(inverseweights2d(0.3, 0)) == (1, 1)
        end
        @testset "identities of the notes, s = $s" for s in (0.02, 0.3, 0.5, 0.7, 0.98)
            W = inverseweights2d(s, 60)
            ω00, ω10, ω11 = W[1, 1], W[2, 1], W[2, 2]
            @test ω00 ≈ (2 * (1 - s) * ω10 + (2 - s) * ω11) / s rtol = 1e-12
            @test recurrence_residual(W, -s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = inverseweights2d(s, 16)
            Wbig = inverseweights2d(big(s), 16; rtol = big"1e-30")
            @test Wbig isa Matrix{BigFloat}
            @test maximum(relerr.(W, Wbig)) < 1e-13
        end
        @testset "decay like |k|^(-(2-2s))" begin
            s = 0.4
            W = inverseweights2d(s, 400)
            @test W[401, 1] / W[201, 1] ≈ 2.0^(-(2 - 2s)) rtol = 1e-3
            @test W[401, 401] / W[201, 201] ≈ 2.0^(-(2 - 2s)) rtol = 1e-3
        end
        @testset "limit s → 0" begin
            W = inverseweights2d(1e-9, 2)
            @test W[1, 1] ≈ 1 atol = 1e-7
            @test W[2, 1] ≈ 0 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.35, 0.02
            @test inverseweights2d(s, 8; h) ≈ h^(2s) .* inverseweights2d(s, 8) rtol = 1e-14
        end
        @testset "(-Δ)^s (-Δ)^(-s) δ = δ at the origin, s = $s" for s in (0.3, 0.7)
            # Σ_{k≠0} ω^(s)_k (ω^(-s)_0 - ω^(-s)_k) = 1; the terms decay like |k|^(-4)
            K = 300
            W, Wi = weights2d(s, K), inverseweights2d(s, K)
            cross = sum((m == 0 ? 1 : 2) * (n == 0 ? 1 : 2) * W[m+1, n+1] * Wi[m+1, n+1] for m in 0:K, n in 0:K)
            @test totalweight2d(s) * Wi[1, 1] - cross ≈ 1 atol = 1e-4
        end
    end

    @testset "accuracy controls" begin
        Wref = weights2d(0.5, 12)
        Wiref = inverseweights2d(0.5, 12)
        worst(W, R) = maximum(relerr(W[i], R[i]) for i in eachindex(R) if R[i] != 0)
        @testset "defaults are converged" begin
            @test worst(weights2d(0.5, 12; step = 0.1), Wref) < 1e-13
            @test worst(weights2d(0.5, 12; rtol = 1e-18, step = 0.2), Wref) < 1e-13
            @test worst(inverseweights2d(0.5, 12; step = 0.1), Wiref) < 1e-13
        end
        @testset "rtol is honoured, s = $s" for s in (0.1, 0.5, 0.9)
            R, Ri, total = weights2d(s, 30), inverseweights2d(s, 30), totalweight2d(s)
            for rtol in (1e-4, 1e-8, 1e-12)
                @test worst(weights2d(s, 30; rtol), R) < rtol
                @test worst(inverseweights2d(s, 30; rtol), Ri) < rtol
                @test relerr(totalweight2d(s; rtol), total) < rtol
            end
        end
        @testset "error of a coarse step" begin
            # exp(-π²/0.5) ≈ 3e-9: converged to that level, and not better than roundoff
            err = worst(weights2d(0.5, 12; step = 0.5), Wref)
            @test 1e-13 < err < 1e-6
        end
        @testset "single precision" begin
            W32 = weights2d(0.5f0, 12)
            @test W32 isa Matrix{Float32}
            @test worst(W32, Wref) < 1f-5
            @test worst(inverseweights2d(0.5f0, 12), Wiref) < 1f-5
        end
    end

    @testset "arguments" begin
        @testset "result type" begin
            @test weights1d(1 // 2, 3) isa Vector{Float64}
            @test weights1d(big"0.5", 3) isa Vector{BigFloat}
            @test weights1d(0.5, 3; h = big"0.1") isa Vector{BigFloat}
            @test inverseweights1d(big"0.25", 3) isa Vector{BigFloat}
            @test totalweight1d(big"0.5") isa BigFloat
            @test totalweight2d(1 // 2) isa Float64
            @test weights1d(0.5, 0) == Float64[]
            @test weights1d(big"0.3", 40) ≈ weights1d(0.3, 40) rtol = 1e-14
        end
        @testset "invalid exponent" begin
            for s in (0, 1, -0.2, 1.5, NaN)
                @test_throws DomainError weights1d(s, 3)
                @test_throws DomainError totalweight1d(s)
                @test_throws DomainError inverseweights1d(s, 3)
                @test_throws DomainError weights2d(s, 3)
                @test_throws DomainError totalweight2d(s)
                @test_throws DomainError inverseweights2d(s, 3)
            end
            @test_throws DomainError inverseweights1d(0.5, 3)       # needs 2s < d = 1
            @test_throws DomainError inverseweights1d(0.8, 3)
            @test inverseweights2d(0.8, 3) isa Matrix{Float64}      # fine in d = 2
            # the checks come before any computation and name the argument
            @test_throws "exponent `s`" weights2d(1.5, 3)
            @test_throws "exponent `s`" totalweight1d(-1)
            @test_throws "grid spacing `h`" totalweight2d(0.5; h = -2)
            @test_throws "grid spacing `h`" inverseweights1d(0.25, 3; h = 0)
            # every admissible combination is accepted
            for s in (1e-6, 0.25, 0.49), h in (1e-6, 1, 37.5)
                @test all(isfinite, weights1d(s, 3; h))
                @test isfinite(totalweight1d(s; h))
                @test all(isfinite, inverseweights1d(s, 3; h))
                @test all(isfinite, weights2d(s, 3; h))
                @test isfinite(totalweight2d(s; h))
                @test all(isfinite, inverseweights2d(s, 3; h))
            end
        end
        @testset "invalid grid spacing, index and accuracy" begin
            for h in (0, -1.0, -Inf, Inf, NaN)
                @test_throws DomainError weights1d(0.3, 3; h)
                @test_throws DomainError totalweight1d(0.3; h)
                @test_throws DomainError inverseweights1d(0.3, 3; h)
                @test_throws DomainError weights2d(0.3, 3; h)
                @test_throws DomainError totalweight2d(0.3; h)
                @test_throws DomainError inverseweights2d(0.3, 3; h)
            end
            @test_throws DomainError weights1d(0.5, -1)
            @test_throws DomainError inverseweights1d(0.25, -1)
            @test_throws DomainError weights2d(0.5, -1)
            @test_throws DomainError inverseweights2d(0.5, -1)
            for rtol in (0, 1, -1e-3, NaN)
                @test_throws DomainError weights2d(0.5, 3; rtol)
            end
            for step in (0, -0.1, Inf, NaN)
                @test_throws DomainError weights2d(0.5, 3; step)
                @test_throws DomainError totalweight2d(0.5; step)
            end
        end
    end
end

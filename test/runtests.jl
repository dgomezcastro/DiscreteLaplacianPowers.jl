using DiscreteLaplacianPowers
using Test
using LinearAlgebra: Symmetric, issymmetric
using SpecialFunctions: gamma

# Reference values do not come from the code under test:
# - closed forms, evaluated in BigFloat;
# - identities proved in the lecture notes;
# - for d = 2 and s = 1/2, Fourier coefficients of λ^(±1/2) computed in 58-digit
#   arithmetic by tensor Gauss–Legendre quadrature after the substitution
#   (ξ_1, ξ_2) = (πv, πvu) (see "Numerical evaluation" in the appendices of the
#   notes). Their first three entries coincide with the binary64 values
#   printed in the notes;
# - for d = 3, Fourier coefficients of λ^(±s) computed in the same way: 58-digit
#   arithmetic, [0,π]³ split into three pyramids, and the substitution
#   (ξ_1, ξ_2, ξ_3) = (πv, πvu_1, πvu_2), with v = w⁵ when s is not 1/2. With 64
#   and 96 nodes per coordinate (80 and 120 for s ≠ 1/2) the results agree to
#   more than 50 digits;
# - for d = 3 and the exponent -1, outside the range of the package, the
#   lattice Green function of the simple cubic lattice at the origin, which
#   is Watson's integral in the closed form of Glasser and Zucker.

relerr(a, b) = abs(a - b) / abs(b)

# entry of a table of nonnegative indices at any index of ℤ^d
at(W, k::Integer...) = W[(abs.(k) .+ 1)...]

# number of points of ℤ^d that reflections map to the nonnegative index k
multiplicity(k) = prod(i -> i == 0 ? 1 : 2, k)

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

# largest residual, relative to the size of its terms, of the identity behind that
# recurrence (first display in the derivation in app:two-dimensional-recurrence),
# written in dimension d with c_k = ∓ω^(σ)_k:
#   (k_1+1+σ) c_{k+e_1} + (k_1-1-σ) c_{k-e_1} + k_1 Σ_{j≥2} (c_{k+e_j} + c_{k-e_j}) = 2d k_1 c_k
function coordinate_residual(W, σ)
    d, K = ndims(W), size(W, 1) - 1
    e(j) = ntuple(i -> Int(i == j), d)
    worst = 0.0
    for I in CartesianIndices(ntuple(_ -> 1:K, d))
        k = Tuple(I) .- 1
        k[1] >= 1 || continue
        (σ > 0 && sum(k) == 1) && continue           # that instance involves the origin
        terms = [(k[1] + 1 + σ) * at(W, (k .+ e(1))...), (k[1] - 1 - σ) * at(W, (k .- e(1))...),
                 -2d * k[1] * at(W, k...)]
        for j in 2:d
            push!(terms, k[1] * at(W, (k .+ e(j))...), k[1] * at(W, (k .- e(j))...))
        end
        worst = max(worst, abs(sum(terms)) / sum(abs, terms))
    end
    return worst
end

# all the orders of the dimensions of an array with d dimensions
orders(d) = d == 1 ? [(1,)] : [(p[1:i-1]..., d, p[i:end]...) for p in orders(d - 1) for i in 1:d]

const POSITIVE_HALF = Dict(
    (1, 0) => 2.801859114563488e-01, (1, 1) => 4.701346572552152e-02,
    (2, 0) => 2.745012627660079e-02, (3, 2) => 3.277847995284474e-03,
    (10, 0) => 1.614121126077603e-04, (25, 0) => 1.020842918806304e-05)
const NEGATIVE_HALF = Dict(
    (0, 0) => 6.428822482944577e-01, (1, 0) => 1.638365489530327e-01,
    (1, 1) => 1.050697167961308e-01, (2, 0) => 8.251042538176018e-02,
    (3, 2) => 4.366664009570319e-02, (10, 0) => 1.593596667234096e-02,
    (25, 0) => 6.367476498936015e-03)

# d = 3: s = 1/2 at several indices, and three indices for s = 0.3 and s = 0.7
const POSITIVE_3D = Dict(
    0.5 => Dict((1, 0, 0) => 2.200013630254526e-01, (1, 1, 0) => 2.356385171085263e-02,
                (1, 1, 1) => 7.733171423961059e-03, (2, 0, 0) => 1.278065995180400e-02,
                (3, 2, 1) => 4.941198871268599e-04, (5, 5, 5) => 1.758931540826230e-05,
                (10, 0, 0) => 1.050756077394142e-05),
    0.3 => Dict((1, 0, 0) => 9.701307934202136e-02, (2, 1, 0) => 3.496252680329173e-03),
    0.7 => Dict((1, 0, 0) => 4.243951603760388e-01, (2, 1, 0) => 4.176593581639965e-03))
const TOTAL_3D = Dict(0.3 => 1.673403068124599, 0.5 => 2.387602242859590, 0.7 => 3.434061774134194)
const NEGATIVE_3D = Dict(
    0.5 => Dict((0, 0, 0) => 4.553440516444301e-01, (1, 0, 0) => 5.741034450116506e-02,
                (1, 1, 0) => 2.344451319862199e-02, (1, 1, 1) => 1.442247987066742e-02,
                (2, 0, 0) => 1.534132559352488e-02, (3, 2, 1) => 3.547257772224056e-03,
                (5, 5, 5) => 6.702684709293486e-04, (10, 0, 0) => 5.105487805481363e-04),
    0.3 => Dict((0, 0, 0) => 6.151956997213263e-01, (1, 0, 0) => 4.285207069896070e-02,
                (2, 1, 0) => 5.385104846939531e-03),
    0.7 => Dict((0, 0, 0) => 3.464853790765257e-01, (1, 0, 0) => 6.758486772242592e-02,
                (2, 1, 0) => 1.703782139545702e-02))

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
            @test W isa Symmetric{Float64,Matrix{Float64}}
            @test size(W) == (31, 31)
            @test issymmetric(W)
            @test Matrix(W) == permutedims(Matrix(W))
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
            @test coordinate_residual(W, s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = weights2d(s, 16)
            Wbig = weights2d(big(s), 16; rtol = big"1e-30")
            @test Wbig isa Symmetric{BigFloat,Matrix{BigFloat}}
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
            @test W isa Symmetric{Float64,Matrix{Float64}}
            @test size(W) == (31, 31)
            @test issymmetric(W)
            @test Matrix(W) == permutedims(Matrix(W))
            @test all(>(0), W)
            @test all(W[m+2, n+1] < W[m+1, n+1] for m in 0:29, n in 0:30)
            @test size(inverseweights2d(0.3, 0)) == (1, 1)
        end
        @testset "identities of the notes, s = $s" for s in (0.02, 0.3, 0.5, 0.7, 0.98)
            W = inverseweights2d(s, 60)
            ω00, ω10, ω11 = W[1, 1], W[2, 1], W[2, 2]
            @test ω00 ≈ (2 * (1 - s) * ω10 + (2 - s) * ω11) / s rtol = 1e-12
            @test recurrence_residual(W, -s) < 1e-13
            @test coordinate_residual(W, -s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = inverseweights2d(s, 16)
            Wbig = inverseweights2d(big(s), 16; rtol = big"1e-30")
            @test Wbig isa Symmetric{BigFloat,Matrix{BigFloat}}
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

    @testset "any dimension: containers" begin
        @testset "the sign of the exponent selects the direct or the inverse case" begin
            # in dimensions 1 and 2 these are the functions above
            s, K, h = 0.3, 12, 0.5
            @test weightsPDL(s, K, 1; h) == weights1d(s, K; h)
            @test weightsPDL(s, K, 2; h) == weights2d(s, K; h)
            @test weightsPDL(s, K, 2; rtol = 1e-6) == weights2d(s, K; rtol = 1e-6)
            @test totalweight(s, 1; h) == totalweight1d(s; h)
            @test totalweight(s, 2; h) == totalweight2d(s; h)
            @test weightsPDL(-s, K, 1; h) == inverseweights1d(s, K; h)
            @test weightsPDL(-s, K, 2; h) == inverseweights2d(s, K; h)
            @test weightsPDL(-s, K, 2; step = 0.3) == inverseweights2d(s, K; step = 0.3)
            # the two signs are different operators
            @test weightsPDL(s, K, 3) != weightsPDL(-s, K, 3)
            @test weightsPDL(s, K, 3)[1] == 0
            @test weightsPDL(-s, K, 3)[1] > 0
        end
        @testset "grid spacing: ω^(s)_k(h) = h^(-2s) ω^(s)_k(1) for both signs, d = $d" for d in (1, 2, 3, 4)
            K, h = 5, 0.2
            for s in (0.35, -0.35)
                @test weightsPDL(s, K, d; h) ≈ h^(-2s) .* weightsPDL(s, K, d) rtol = 1e-14
                @test weightsPDL(s, K, d; h = 1) == weightsPDL(s, K, d)
            end
            @test totalweight(0.35, d; h) ≈ h^(-0.7) * totalweight(0.35, d) rtol = 1e-14
        end
        @testset "vector, symmetric matrix, array" begin
            @test weightsPDL(0.5, 4, 1) isa Vector{Float64}
            @test weightsPDL(0.5, 4, 2) isa Symmetric{Float64,Matrix{Float64}}
            @test weightsPDL(0.5, 4, 3) isa Array{Float64,3}
            @test weightsPDL(0.5, 2, 5) isa Array{Float64,5}
            @test weightsPDL(-0.25, 4, 1) isa Vector{Float64}
            @test weightsPDL(-0.5, 4, 2) isa Symmetric{Float64,Matrix{Float64}}
            @test weightsPDL(-0.5, 4, 3) isa Array{Float64,3}
            @test length(weightsPDL(0.5, 4, 1)) == 4
            @test length(weightsPDL(-0.25, 4, 1)) == 5
            @test size(weightsPDL(0.5, 4, 2)) == (5, 5)
            @test size(weightsPDL(0.5, 4, 3)) == (5, 5, 5)
            @test size(weightsPDL(-0.5, 2, 5)) == (3, 3, 3, 3, 3)
            @test weightsPDL(0.5, 0, 3) == zeros(1, 1, 1)
            @test size(weightsPDL(-0.5, 0, 3)) == (1, 1, 1)
        end
        @testset "the triangle that is not stored" begin
            # only m ≥ n is computed; the other triangle is read through the symmetry
            W = weights2d(0.6, 9)
            @test all(W[m+1, n+1] == W[n+1, m+1] for m in 0:9, n in 0:9)
            @test all(W[m+1, n+1] > 0 for m in 0:9, n in 0:9 if (m, n) != (0, 0))
            @test Matrix(W) isa Matrix{Float64}
            @test Matrix(W) == [at(W, m, n) for m in 0:9, n in 0:9]
        end
    end

    @testset "d = 3, positive power" begin
        @testset "s = $s against Fourier quadrature" for s in (0.3, 0.5, 0.7)
            W = weightsPDL(s, 10, 3)
            @test all(relerr(at(W, k...), ref) < 1e-13 for (k, ref) in POSITIVE_3D[s])
            @test totalweight(s, 3) ≈ TOTAL_3D[s] rtol = 1e-13
        end
        @testset "structure" begin
            W = weightsPDL(0.3, 12, 3)
            @test size(W) == (13, 13, 13)
            @test all(W == permutedims(W, order) for order in orders(3))
            @test W[1, 1, 1] == 0
            @test all(W[I] > 0 for I in CartesianIndices(W) if Tuple(I) != (1, 1, 1))
            @test all(W[m+2, n+1, p+1] < W[m+1, n+1, p+1] for m in 1:11, n in 0:12, p in 0:12)
        end
        @testset "identities, s = $s" for s in (0.02, 0.3, 0.5, 0.7, 0.98)
            W = weightsPDL(s, 14, 3)
            ω100, ω110, ω200 = W[2, 1, 1], W[2, 2, 1], W[3, 1, 1]
            @test totalweight(s, 3) ≈ (6ω100 - 4ω110 - (2 + s) * ω200) / s rtol = 1e-14
            @test coordinate_residual(W, s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = weightsPDL(s, 10, 3)
            Wbig = weightsPDL(big(s), 10, 3; rtol = big"1e-30")
            @test Wbig isa Array{BigFloat,3}
            @test maximum(relerr(W[I], Wbig[I]) for I in CartesianIndices(W) if Tuple(I) != (1, 1, 1)) < 1e-13
            @test relerr(totalweight(s, 3), totalweight(big(s), 3; rtol = big"1e-30")) < 1e-13
        end
        @testset "decay like |k|^(-3-2s)" begin
            s = 0.4
            W = weightsPDL(s, 120, 3)
            @test W[121, 1, 1] / W[61, 1, 1] ≈ 2.0^(-3 - 2s) rtol = 2e-3
            @test W[121, 121, 121] / W[61, 61, 61] ≈ 2.0^(-3 - 2s) rtol = 2e-3
        end
        @testset "Fourier symbol" begin
            # Σ_{k≠0} ω_k (1 - cos(k·ξ)) = (4 Σ_j sin²(ξ_j/2))^s, tail O(K^(-2s))
            s, K = 0.8, 40
            W = weightsPDL(s, K, 3)
            for ξ in ((π, π, π), (1.0, 0.4, 2.0), (0.0, 2.0, 0.0))
                total = sum(multiplicity(Tuple(I) .- 1) * W[I] * (1 - prod(cos.((Tuple(I) .- 1) .* ξ)))
                            for I in CartesianIndices(W))
                @test total ≈ sum(4 .* sin.(ξ ./ 2) .^ 2)^s rtol = 3e-3
            end
        end
        @testset "limits in s" begin
            W = weightsPDL(1 - 1e-9, 2, 3)
            @test W[2, 1, 1] ≈ 1 atol = 1e-7
            @test W[2, 2, 1] ≈ 0 atol = 1e-7
            @test W[3, 1, 1] ≈ 0 atol = 1e-7
            @test totalweight(1 - 1e-9, 3) ≈ 6 atol = 1e-7
            @test maximum(weightsPDL(1e-9, 2, 3)) < 1e-8
            @test totalweight(1e-9, 3) ≈ 1 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.35, 0.02
            @test weightsPDL(s, 6, 3; h) ≈ h^(-2s) .* weightsPDL(s, 6, 3) rtol = 1e-14
            @test totalweight(s, 3; h) ≈ h^(-2s) * totalweight(s, 3) rtol = 1e-14
        end
    end

    @testset "d = 3, negative power" begin
        @testset "s = $s against Fourier quadrature" for s in (0.3, 0.5, 0.7)
            W = weightsPDL(-s, 10, 3)
            @test all(relerr(at(W, k...), ref) < 1e-13 for (k, ref) in NEGATIVE_3D[s])
        end
        @testset "structure" begin
            W = weightsPDL(-0.3, 12, 3)
            @test size(W) == (13, 13, 13)
            @test all(W == permutedims(W, order) for order in orders(3))
            @test all(>(0), W)
            @test all(W[m+2, n+1, p+1] < W[m+1, n+1, p+1] for m in 0:11, n in 0:12, p in 0:12)
        end
        @testset "identities, s = $s" for s in (0.02, 0.3, 0.5, 0.7, 0.98)
            # at k = e_1 the identity involves the origin: s ω_0 = 6 ω_(1,0,0) - 4 ω_(1,1,0) - (2-s) ω_(2,0,0)
            W = weightsPDL(-s, 14, 3)
            @test s * W[1, 1, 1] ≈ 6 * W[2, 1, 1] - 4 * W[2, 2, 1] - (2 - s) * W[3, 1, 1] rtol = 1e-12
            @test coordinate_residual(W, -s) < 1e-13
        end
        @testset "against 30-digit arithmetic, s = $s" for s in (0.02, 0.5, 0.98)
            W = weightsPDL(-s, 10, 3)
            Wbig = weightsPDL(-big(s), 10, 3; rtol = big"1e-30")
            @test Wbig isa Array{BigFloat,3}
            @test maximum(relerr.(W, Wbig)) < 1e-13
        end
        @testset "lattice Green function" begin
            # exponent -1: G(0) = (1/(2π)³) ∫ dξ / (6 - 2 Σ_j cos ξ_j) is a sixth of Watson's
            # integral √6/(32π³) Γ(1/24) Γ(5/24) Γ(7/24) Γ(11/24), and 6 G(0) - 6 G(e_1) = 1
            unit_table, default_step = DiscreteLaplacianPowers._unit_table, DiscreteLaplacianPowers._default_step
            G = unit_table(-1.0, Val(3), 1, eps(), default_step(eps(), 3))
            watson = sqrt(big(6)) / (32 * big(π)^3) * gamma(big(1) / 24) * gamma(big(5) / 24) *
                     gamma(big(7) / 24) * gamma(big(11) / 24)
            @test relerr(G[1, 1, 1], watson / 6) < 1e-14
            @test relerr(G[2, 1, 1], watson / 6 - big(1) / 6) < 1e-14
        end
        @testset "decay like |k|^(-(3-2s))" begin
            s = 0.4
            W = weightsPDL(-s, 120, 3)
            @test W[121, 1, 1] / W[61, 1, 1] ≈ 2.0^(-(3 - 2s)) rtol = 2e-3
            @test W[121, 121, 121] / W[61, 61, 61] ≈ 2.0^(-(3 - 2s)) rtol = 2e-3
        end
        @testset "limit s → 0" begin
            W = weightsPDL(-1e-9, 2, 3)
            @test W[1, 1, 1] ≈ 1 atol = 1e-7
            @test W[2, 1, 1] ≈ 0 atol = 1e-7
        end
        @testset "grid spacing" begin
            s, h = 0.35, 0.02
            @test weightsPDL(-s, 6, 3; h) ≈ h^(2s) .* weightsPDL(-s, 6, 3) rtol = 1e-14
        end
        @testset "(-Δ)^s (-Δ)^(-s) δ = δ at the origin, s = $s" for s in (0.3, 0.7)
            # Σ_{k≠0} ω^(s)_k (ω^(-s)_0 - ω^(-s)_k) = 1; the terms decay like |k|^(-6)
            K = 40
            W, Wi = weightsPDL(s, K, 3), weightsPDL(-s, K, 3)
            cross = sum(multiplicity(Tuple(I) .- 1) * W[I] * Wi[I] for I in CartesianIndices(W))
            @test totalweight(s, 3) * Wi[1, 1, 1] - cross ≈ 1 atol = 1e-5
        end
    end

    @testset "d = $d" for (d, K) in ((4, 6), (5, 3))
        @testset "s = $s" for s in (0.03, 0.5, 0.97)
            W, Wi = weightsPDL(s, K, d), weightsPDL(-s, K, d)
            @test size(W) == size(Wi) == ntuple(_ -> K + 1, d)
            @test all(W == permutedims(W, order) for order in orders(d))
            @test all(Wi == permutedims(Wi, order) for order in orders(d))
            @test W[1] == 0
            @test all(>(0), W[2:end])
            @test all(>(0), Wi)
            @test coordinate_residual(W, s) < 1e-13
            @test coordinate_residual(Wi, -s) < 1e-13
            # the identity at k = e_1, which involves the origin, for both signs
            ω1, ω11, ω2 = W[2], W[K+3], W[3]            # (1,0,…,0), (1,1,0,…,0), (2,0,…,0)
            @test totalweight(s, d) ≈ (2d * ω1 - 2 * (d - 1) * ω11 - (2 + s) * ω2) / s rtol = 1e-14
            @test s * Wi[1] ≈ 2d * Wi[2] - 2 * (d - 1) * Wi[K+3] - (2 - s) * Wi[3] rtol = 1e-12
            Wbig, Wibig = weightsPDL(big(s), K, d; rtol = big"1e-30"), weightsPDL(-big(s), K, d; rtol = big"1e-30")
            @test maximum(relerr(W[i], Wbig[i]) for i in 2:length(W)) < 1e-13
            @test maximum(relerr.(Wi, Wibig)) < 1e-13
            @test relerr(totalweight(s, d), totalweight(big(s), d; rtol = big"1e-30")) < 1e-13
        end
        @testset "limits in s" begin
            @test totalweight(1 - 1e-9, d) ≈ 2d atol = 1e-7
            @test totalweight(1e-9, d) ≈ 1 atol = 1e-7
        end
    end

    @testset "the quadrature in dimension 1 against the closed forms" begin
        # the public functions do not use it there, but its tails are those of any dimension
        unit_table, default_step = DiscreteLaplacianPowers._unit_table, DiscreteLaplacianPowers._default_step
        for s in (0.01, 0.3, 0.5, 0.77, 0.99)
            W = unit_table(s, Val(1), 150, eps(), default_step(eps(), 1))
            @test all(relerr(W[k+1], exact1d(s, k)) < 1e-13 for k in 1:150)
        end
        for s in (0.01, 0.25, 0.4, 0.49)
            W = unit_table(-s, Val(1), 150, eps(), default_step(eps(), 1))
            @test all(relerr(W[k+1], exactinverse1d(s, k)) < 1e-13 for k in 0:150)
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
        @testset "rtol is honoured, d = $d, s = $s" for (d, K) in ((2, 30), (3, 12), (4, 6)),
                                                          s in (0.01, 0.1, 0.5, 0.9, 0.99)
            # the error is of the order of rtol: the left tail contributes up to about 2d rtol
            # at the index next to the origin when s is close to 1, and at the origin for the
            # negative power when s is close to 0
            R, Ri, total = weightsPDL(s, K, d), weightsPDL(-s, K, d), totalweight(s, d)
            for rtol in (1e-4, 1e-8, 1e-12)
                @test worst(weightsPDL(s, K, d; rtol), R) < 2d * rtol
                @test worst(weightsPDL(-s, K, d; rtol), Ri) < 2d * rtol
                @test relerr(totalweight(s, d; rtol), total) < 2d * rtol
            end
        end
        @testset "rtol in the middle of the range, d = 2, s = $s" for s in (0.2, 0.5, 0.8)
            R, Ri = weights2d(s, 30), inverseweights2d(s, 30)
            for rtol in (1e-4, 1e-8, 1e-12)
                @test worst(weights2d(s, 30; rtol), R) < rtol
                @test worst(inverseweights2d(s, 30; rtol), Ri) < rtol
            end
        end
        @testset "error of a coarse step" begin
            # exp(-π²/0.5) ≈ 3e-9: converged to that level, and not better than roundoff
            err = worst(weights2d(0.5, 12; step = 0.5), Wref)
            @test 1e-13 < err < 1e-6
            # the constant in front grows with the dimension
            err3 = worst(weightsPDL(0.5, 12, 3; step = 0.5), weightsPDL(0.5, 12, 3))
            @test err < err3 < 1e-4
        end
        @testset "the default step decreases with the dimension" begin
            default_step = DiscreteLaplacianPowers._default_step
            @test default_step(1e-8, 2) == π^2 / (6 - log(1e-8))
            @test issorted([default_step(eps(), d) for d in 1:8]; rev = true)
            @test worst(weightsPDL(0.5, 12, 3; step = 0.1), weightsPDL(0.5, 12, 3)) < 1e-13
            @test worst(weightsPDL(-0.5, 12, 3; rtol = 1e-18, step = 0.2), weightsPDL(-0.5, 12, 3)) < 1e-13
        end
        @testset "single precision" begin
            W32 = weights2d(0.5f0, 12)
            @test W32 isa Symmetric{Float32,Matrix{Float32}}
            @test worst(W32, Wref) < 1f-5
            @test worst(inverseweights2d(0.5f0, 12), Wiref) < 1f-5
            W32 = weightsPDL(0.5f0, 8, 3)
            @test W32 isa Array{Float32,3}
            @test worst(W32, weightsPDL(0.5, 8, 3)) < 1f-5
            @test worst(weightsPDL(-0.5f0, 8, 3), weightsPDL(-0.5, 8, 3)) < 1f-5
            @test totalweight(0.5f0, 3) isa Float32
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
            @test weightsPDL(1 // 2, 3, 3) isa Array{Float64,3}
            @test weightsPDL(0.5, 3, 3; h = big"0.1") isa Array{BigFloat,3}
            @test totalweight(1 // 2, 3) isa Float64
            @test totalweight(big"0.5", 4) isa BigFloat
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
                for d in (1, 2, 3)
                    @test_throws DomainError totalweight(s, d)
                end
            end
            # weightsPDL takes the exponent with its sign: 0 < |s| < 1, and 2|s| < d when s < 0
            for s in (0, 1, -1, 1.5, -1.5, Inf, -Inf, NaN), d in (1, 2, 3)
                @test_throws DomainError weightsPDL(s, 3, d)
            end
            for s in (-0.5, -0.8, -0.99)
                @test_throws DomainError weightsPDL(s, 3, 1)
                @test weightsPDL(s, 3, 2) isa Symmetric{Float64,Matrix{Float64}}
                @test weightsPDL(s, 3, 3) isa Array{Float64,3}
            end
            @test_throws "0 < |s| < 1" weightsPDL(1.5, 3, 2)
            @test_throws "2|s| < d" weightsPDL(-0.7, 3, 1)
            for s in (-0.3, -0.7), d in (1, 2, 3)                  # the total sum is for the direct case
                @test_throws DomainError totalweight(s, d)
            end
            @test_throws DomainError inverseweights1d(0.5, 3)       # needs 2s < d = 1
            @test_throws DomainError inverseweights1d(0.8, 3)
            @test inverseweights2d(0.8, 3) isa Symmetric{Float64,Matrix{Float64}}   # fine in d = 2
            # the checks come before any computation and name the argument
            @test_throws "exponent `s`" weights2d(1.5, 3)
            @test_throws "exponent `s`" totalweight1d(-1)
            @test_throws "grid spacing `h`" totalweight2d(0.5; h = -2)
            @test_throws "grid spacing `h`" inverseweights1d(0.25, 3; h = 0)
            # every admissible combination is accepted
            for s in (1e-6, 0.25, 0.49), h in (1e-6, 1, 37.5)
                @test all(isfinite, weightsPDL(s, 3, 1; h))
                @test all(isfinite, weightsPDL(-s, 3, 1; h))
                @test all(isfinite, weights1d(s, 3; h))
                @test isfinite(totalweight1d(s; h))
                @test all(isfinite, inverseweights1d(s, 3; h))
                @test all(isfinite, weights2d(s, 3; h))
                @test isfinite(totalweight2d(s; h))
                @test all(isfinite, inverseweights2d(s, 3; h))
                @test all(isfinite, weightsPDL(s, 3, 3; h))
                @test isfinite(totalweight(s, 3; h))
                @test all(isfinite, weightsPDL(-s, 3, 3; h))
            end
        end
        @testset "invalid dimension" begin
            for d in (0, -1)
                @test_throws DomainError weightsPDL(0.5, 3, d)
                @test_throws DomainError totalweight(0.5, d)
                @test_throws DomainError weightsPDL(-0.25, 3, d)
            end
            @test_throws "dimension `d`" weightsPDL(0.5, 3, 0)
            @test_throws "dimension `d`" totalweight(0.5, -2)
        end
        @testset "invalid grid spacing, index and accuracy" begin
            for h in (0, -1.0, -Inf, Inf, NaN)
                @test_throws DomainError weights1d(0.3, 3; h)
                @test_throws DomainError totalweight1d(0.3; h)
                @test_throws DomainError inverseweights1d(0.3, 3; h)
                @test_throws DomainError weights2d(0.3, 3; h)
                @test_throws DomainError totalweight2d(0.3; h)
                @test_throws DomainError inverseweights2d(0.3, 3; h)
                for d in (1, 2, 3)
                    @test_throws DomainError weightsPDL(0.3, 3, d; h)
                    @test_throws DomainError totalweight(0.3, d; h)
                    @test_throws DomainError weightsPDL(-0.3, 3, d; h)
                end
            end
            @test_throws DomainError weights1d(0.5, -1)
            @test_throws DomainError inverseweights1d(0.25, -1)
            @test_throws DomainError weights2d(0.5, -1)
            @test_throws DomainError inverseweights2d(0.5, -1)
            for d in (1, 2, 3)
                @test_throws DomainError weightsPDL(0.5, -1, d)
                @test_throws DomainError weightsPDL(-0.25, -1, d)
            end
            for rtol in (0, 1, -1e-3, NaN)
                @test_throws DomainError weights2d(0.5, 3; rtol)
                @test_throws DomainError weightsPDL(0.5, 3, 3; rtol)
                @test_throws DomainError totalweight(0.5, 3; rtol)
                @test_throws DomainError weightsPDL(-0.5, 3, 3; rtol)
            end
            for step in (0, -0.1, Inf, NaN)
                @test_throws DomainError weights2d(0.5, 3; step)
                @test_throws DomainError totalweight2d(0.5; step)
                @test_throws DomainError weightsPDL(0.5, 3, 3; step)
                @test_throws DomainError totalweight(0.5, 3; step)
                @test_throws DomainError weightsPDL(-0.5, 3, 3; step)
            end
        end
    end
end

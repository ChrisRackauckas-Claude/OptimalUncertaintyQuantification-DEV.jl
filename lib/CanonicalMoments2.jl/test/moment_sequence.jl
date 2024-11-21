using CanonicalMoments2, InteractiveUtils, Statistics
import CanonicalMoments2: _moment_center_transform, _sequence_center_transform, AbstractMomentSequence, AbstractCompactSupportMomentSequence

seq_types = filter(x->!isabstracttype(x), subtypes(AbstractMomentSequence))
compact_seq_types = filter(x->!isabstracttype(x), subtypes(AbstractCompactSupportMomentSequence))

#normal distribution, central -> raw and raw -> central
μN = 5.0
σN = 3.0
rawsN = (
    μN,
    μN^2+σN^2,
    μN^3+3μN*σN^2,
    μN^4+ 6μN^2*σN^2 + 3σN^4
)
centralsN = (0.0, σN^2, 0.0, 3*σN^4)

#uniform distribution, central -> raw and raw -> central
# Analytical raw/cenral moments from https://mathworld.wolfram.com/UniformDistribution.html
n = 5
as = (-10, 0, 10)
bs = ((-1, 0, 1), (1,), (20,))
uniform_raw_moment(a, b, n) =  (b^(n+1) - a^(n+1)) / ((n+1)*(b-a))
uniform_central_moment(a, b, n) = ( (a-b)^n  + (b-a)^n) / (2^(n+1)*(n+1))

@testset "Center Transforms" begin
    for i in eachindex(centralsN)
        @test _moment_center_transform(centralsN[1:i], μN, 0) ≈ rawsN[i]
        @test _moment_center_transform(rawsN[1:i], 0, μN) ≈ centralsN[i]
    end
end

@testset "Sequence Center Transforms" begin
    @test _sequence_center_transform(centralsN, μN, 0) isa NTuple
    @test _sequence_center_transform([centralsN...], μN, 0) ≈ [rawsN...]
    @test _sequence_center_transform([rawsN...], 0, μN) ≈ [centralsN...]

    for (a, _b) in zip(as, bs)
        for b in _b
            raws = map(1:n) do i
                uniform_raw_moment(a, b, i)
            end
            centrals = map(1:n) do i
                uniform_central_moment(a, b, i)
            end
    
            @test _sequence_center_transform([centrals...], raws[1], 0) ≈ [raws...]
            @test _sequence_center_transform([raws...], 0, raws[1]) ≈ [centrals...]
        end
    end
end

@testset "Getters" begin
    for T in seq_types
        m = rand(n)
        mseq = T(m)
        @test order(mseq) == n
        @test moments(mseq) == m
    end

    for T in compact_seq_types
        m = rand(n)
        lb, ub = (-1.0, 1.0)
        mseq = T(m, lb, ub)
        @test order(mseq) == n
        @test lbound(mseq) == lb
        @test ubound(mseq) == ub
        @test moments(mseq) == m
    end
end

@testset "Verity Bounds" begin
    for T in compact_seq_types
        @test_throws AssertionError T(rand(n), 1, -1)
    end
end

@testset "Statistics Interface" begin
    μ = rand()
    @test mean(RawMomentSequence([μ; rand(n)])) == μ
end

@testset "Sequence Conversion" begin
    a = 3
    b = 5
    raws = map(1:n) do i
        uniform_raw_moment(a, b, i)
    end
    centrals = map(1:n) do i
        uniform_central_moment(a, b, i)
    end

    cms = CentralMomentSequence(centrals)
    rms = RawMomentSequence(raws)
    μ = mean(rms)

    @test RawMomentSequence(cms, μ) ≈ rms  # Central -> Raw
    @test CentralMomentSequence(rms) ≈ cms  # Raw -> Central

    nrms = NormedRawMomentSequence(rms, a, b)
    @test all(0 .≤ moments(nrms) .≤ 1)
    @test NormedRawMomentSequence(cms, μ, a, b) ≈ nrms
end





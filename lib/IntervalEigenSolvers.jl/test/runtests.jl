using IntervalEigenSolvers, IntervalArithmetic, LinearAlgebra
using Test

import IntervalEigenSolvers: sign_changes, spectral_radius

function verify_rand_eigvals(A, λ_int, N = 1000)
    map(1:N) do i
        _A = rand.(A)
        vals = eigvals(_A)
        all(vals .∈ λ_int)
    end |> all
end

function verify_rand_eigvecs(A, V_int, N = 1000)
    map(1:N) do i
        _A = rand.(A)
        V = eigvecs(_A)
        map(eachcol(V), eachcol(V_int)) do v, v_int
            all(v .∈ v_int) || all(-v .∈ v_int)
        end |> all
    end |> all
end

function example1()
    a = [
        2975..3025,
        4965..5035,
        6955..7045,
        8945..9055
    ]

    b = -[
        -(1985..2015),
        -(2980..3020),
        -(3975..4025)
    ]
    λtruth = [
        12560.8377..12720.2273,
        7002.2827..7126.8283,
        3337.0784..3443.3128,
        842.9250..967.1083
    ] |> reverse

    SymTridiagonal(a, b), λtruth
end

@testset "Utils" begin
    @test spectral_radius(Diagonal([1, 2, -10, 100])) == 100
    @test spectral_radius(Diagonal([1, 2, -10, 100, -101])) == 101
    @test spectral_radius(Diagonal([1, 2, -10, 100, -101] .+ interval(-5,5))) == 106
end

@testset "SymTriDiagonal" begin
    v = [-1,1,2,-3,4]
    @test sum(sign_changes([-1,1,2,-3,4])) == 3

    A, λtruth = example1()
    λ = eigvals(A)
    
    @test issorted(sup.(λ))

    lb = inf.(λtruth) - inf.(λ)
    ub = sup.(λtruth) - sup.(λ)
    
    @test all(lb .< 0)
    @test all(ub .> 0)
    @test lb ≈ zero(lb) atol=1e-3
    @test ub ≈ zero(ub) atol=1e-3
    
    @test verify_rand_eigvals(A, λ)
end

@testset "Symmetric" begin

    A, λtruth = example1()
    λ = eigvals(Singh2024(), Symmetric(A))
    @test issorted(sup.(λ))
    @test all(λtruth .⊂ λ)
    @test verify_rand_eigvals(A, λ)
    
    for alg in (Singh2024(), Hartman2021())
        Q = eigvecs(alg, Symmetric(A), λ)
        for v ∈ eachcol(Q)
            normalize!(v)
        end

        @test verify_rand_eigvecs(A, Q)
    end


    As = [
        interval(5.86, 6.14) interval(1.95, 2.05) interval(0.18, 0.22) interval(0.29, 0.31) interval(0.08, 0.12) interval(0.47, 0.53);
        interval(1.95, 2.05) interval(7.84, 8.16) interval(0.96, 1.04) interval(0.07, 0.13) interval(0.69, 0.71) interval(0.28, 0.32);
        interval(0.18, 0.22) interval(0.96, 1.04) interval(3.80, 4.20) interval(0.18, 0.22) interval(0.54, 0.66) interval(0.06, 0.14);
        interval(0.29, 0.31) interval(0.07, 0.13) interval(0.18, 0.22) interval(5.86, 6.14) interval(0.05, 0.15) interval(0.49, 0.51);
        interval(0.08, 0.12) interval(0.69, 0.71) interval(0.54, 0.66) interval(0.05, 0.15) interval(2.80, 3.20) interval(0.56, 0.64);
        interval(0.47, 0.53) interval(0.28, 0.32) interval(0.06, 0.14) interval(0.49, 0.51) interval(0.56, 0.64) interval(6.84, 7.16)
    ] 
    
    λs = [
        interval(9.3389, 9.9993),
        interval(6.8028, 7.4632),
        interval(5.4824, 6.1428),
        interval(4.6176, 5.278),
        interval(3.4633, 4.1237),
        interval(2.3128, 2.9742),
    ]

    ρs = [
        0.2065,
        0.2029,
        0.28991,
        1.3673,
        0.4580,
        1.4930
    ]

    vs = [
        [0.4668..0.7946, 1..1, 0.1645..0.2988, 0.0648..0.2263, 0.1089..0.2276, 0.1631..0.4953],
    ]
end

using CanonicalMoments, Polynomials

@testset "Quadratic Eq" begin
    truth = [3.0, -1.0]
    C = coeffs(fromroots(truth))

    for f in (quadratic_eq_sridhare, quadratic_eq_fagnano, quadratic_eq_fagnano_mod)
        @test f(C) ≈ truth
    end
end
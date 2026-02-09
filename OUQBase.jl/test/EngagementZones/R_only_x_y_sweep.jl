using Printf
using Symbolics, ModelingToolkit
using OUQBase
using Optimization

# Case1: R is independent
rand_vars = @random_variables begin
    Independent(R, bounds = (0.9, 1.3))
end

μ = 0.7
r = 0.15
ϕ = pi / 4.0
x_b = 1
y_b = 1

constraints = [
    𝔼(R) ~ 1.1
    𝔼(R^2) ~ 1.1^2 + 0.03
]

admissible_set = AdmissibleSet(rand_vars, constraints)
pars = @parameters begin
end

candidate_vectors = [
    [0.5, 0.5, 0.5],
    [0.3, 0.3, 0.3],
    [0.1, 0.1, 0.1],
    [0.01, 0.01, 0.01],
]

function make_ouq_problem(x, y; sense = Optimization.MaxSense)
    objective_f = (x - x_b + μ * R * cos(ϕ))^2 + (y - y_b + μ * R * sin(ϕ))^2 - (R - r)^2
    objective_probability = ℙ(objective_f ≲ 0.0)

    ouq_sys = OUQSystem(;
        objective = objective_probability,
        admissible_set,
        reduction_alg = StengerCanonicalMoments(;
            support_alg = EigvalSupportAlg(),
            weight_alg = EigvecWeightAlg(),
        ),
        parameters = pars,
    )

    # OUQBase currently prints internal kwargs while constructing this problem.
    return redirect_stdout(devnull) do
        OUQProblem(ouq_sys, OptimizationModel(), Oracle(); sense)
    end
end

function evaluate_candidates(prob, candidates)
    [prob.debug_info[:objective_f](u, []) for u in candidates]
end

function sweep_xy(; xs = -2.0:0.25:4.0, ys = -2.0:0.25:4.0, tol = 1e-12)
    hits = NamedTuple[]
    for x in xs, y in ys
        prob = make_ouq_problem(x, y; sense = Optimization.MaxSense)
        vals = evaluate_candidates(prob, candidate_vectors)
        spread = maximum(vals) - minimum(vals)
        if spread > tol
            push!(hits, (; x, y, spread, vals))
        end
    end
    sort!(hits, by = h -> h.spread, rev = true)
    return hits
end

hits = sweep_xy()

println("Varying points found: ", length(hits))
println("Candidate vectors: ", candidate_vectors)

for (i, h) in enumerate(hits[1:min(end, 20)])
    @printf(
        "%2d) x=%6.2f y=%6.2f spread=%0.12f vals=%s\n",
        i,
        h.x,
        h.y,
        h.spread,
        string(h.vals),
    )
end

if !isempty(hits)
    example = first(hits)
    pmax = make_ouq_problem(example.x, example.y; sense = Optimization.MaxSense)
    pmin = make_ouq_problem(example.x, example.y; sense = Optimization.MinSense)
    vmax = evaluate_candidates(pmax, candidate_vectors)
    vmin = evaluate_candidates(pmin, candidate_vectors)

    println("\nExample MaxSense/MinSense check:")
    @printf("x=%0.2f y=%0.2f\n", example.x, example.y)
    println("max values = ", vmax)
    println("min values = ", vmin)
end

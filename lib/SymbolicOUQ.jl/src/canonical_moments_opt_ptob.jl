using CanonicalMoments
using OrderedCollections
using ModelingToolkit

using SymbolicOUQ
exportall(SymbolicOUQ)

constraints_map = create_constraints_map(admissible_set)
raw_moments_map = create_raw_moments_map(admissible_set)
_p_free_map = OrderedDict{Symbol, Vector{Num}}()

transformed_discrete_measure_map = OrderedDict{Symbol, DiscreteMeasure}()
k = :_Q
v = constraints_map[k]

n_supports = length(v) + 1
@debug "Creating a free decision variable vector for $k of length $n_supports"
p_free = create_free_variable_vec(k, n_supports)
_p_free_map[k] = p_free
transform_functor = DiscreteMeasureTransform1(raw_moments_map[k])
support_alg, weight_alg = StengerCanonicalMoments().support_alg, StengerCanonicalMoments().weight_alg
transformed_discrete_measure_map[k] = transform_functor(p_free; support_alg = reduction_alg.support_alg, weight_alg = reduction_alg.weight_alg)

using Optimization

#include("../test/expectations/canonical_moments/stenger_flood_full_independent.jl")
include("../test/expectations/canonical_moments/stenger_flood_univariate_Q.jl")

objective = ouq_sys.objective
kwargs = (; )
function construct_optimization_problem(ouq_sys::OUQSystem, objective::ExpectationObjective, ::OptimizationModel{Symbolic}; kwargs...)
end

function construct_optimization_problem(ouq_sys::OUQSystem, objective::ExpectationObjective, ::OptimizationModel{Oracle}; kwargs...)
    @error "Oracle form not implemented yet"
end



p_frees_vec = reduce(vcat, values(p_free_map(ouq_sys)))
#start_vals = (ModelingToolkit.getbounds(p_frees_vec).lb .+ ModelingToolkit.getbounds(p_frees_vec).ub)./2

@debug "Objective: $objective._obj"
group_names = get_group_names(objective._obj, ouq_sys; ensure_singleton = false)
random_variable_group = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
group_name = Symbol(group_names...)
@debug "Group names: $group_names"
@debug "Random variable group: $random_variable_group"

if length(group_names) == 1 # Single random variable
    discrete_measure = discrete_measure_map(ouq_sys)[group_name]
else # Multiple random variables
    discrete_measure = ProductDiscreteMeasure([discrete_measure_map(ouq_sys)[_group_name] for _group_name in group_names])
    @warn "Multiple random variables not well tested yet"
end  

# Manually scalarizing: 
#= x_scal = collect(discrete_measure.x)
w_scal = collect(discrete_measure.w)
dm_scal = DiscreteMeasure(x_scal, w_scal)
 =#
#expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(random_variable_group .=> single_support)), dm_scal)


expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(random_variable_group .=> single_support)), discrete_measure)
reduced_objective = simplify(objective._obj, expectation_rule)
@debug "Symbolics reduced objective: $reduced_objective"

 
@named opt_sys = OptimizationSystem(reduced_objective, p_frees_vec, []; kwargs...)
sys = structural_simplify(opt_sys)
u0_map = map(v -> 0.5*(ModelingToolkit.getbounds(v)[1] .+ ModelingToolkit.getbounds(v)[2]), unknowns(sys))

opt_prob = OptimizationProblem(sys, u0_map, []; kwargs...)

using OptimizationBBO
sol = solve(opt_prob, BBO_adaptive_de_rand_1_bin_radiuslimited())

(; A, vals) = Main._deb_1

# Oracle: 
opt_f = OptimizationFunction(reduced_objective, SciMLBase.NoAD())

# Fully scalarize the p_frees: 
p_frees = reduce(vcat, Symbolics.scalarize.(p_frees))
start_vals = (ModelingToolkit.getbounds(p_frees).lb .+ ModelingToolkit.getbounds(p_frees).ub)./2



# Test a single random variable group.
p_frees_1 = p_frees[1]
t1 = transform_functors[1]
rms, cms = t1.rm_seq, t1.cm_seq
SR1 = StieltjesTransform(cms, p_frees_1)
Pstar = denominator(SR1)

# Registrations: 
# Ideally: 
support_alg = ouq_sys.reduction_data.support_alg

(alg::PolyRootsSupportAlg)(p_free::AbstractMatrix) = alg.solver(p_free, alg.args...; alg.kwargs...)
(alg::EigvalSupportAlg)(p_free::AbstractMatrix) = alg.solver(p_free, alg.args...; alg.kwargs...)

@register_array_symbolic (alg::EigvalSupportAlg)(p_free::AbstractMatrix) begin
    size = (size(p_free)[1], )
    eltype = eltype(p_free)
end

@register_array_symbolic (alg::PolyRootsSupportAlg)(p_free::AbstractMatrix)

methods(alg)

alg = ouq_sys.reduction_data.support_alg

@register_symbolic support_alg.solver(x)


struct MyStruct1{C, D}
    a::Float64
    b::Float64
    c::C
    d::D
    MyStruct1(a, b, args...; kwargs...) = new{typeof(args), typeof(kwargs)}(a,b,args,kwargs)
end

s = MyStruct1(1.0, 2.0, 3.0; p = 4.0)

(s::MyStruct1)(x) = x*s.a + x*s.b + x*s.c[1] + x*s.d[1]
s(2.0)

Symbolics.@register_symbolic (s::MyStruct1)(x)


using Symbolics
function v_1(x::AbstractVector)
    return eltype(x)
end

@register_symbolic v_1(x::AbstractVector)

@register_array_symbolic v_2(x::AbstractVector) begin
    y = eltype(x)
end


@register_array_symbolic support_alg.solver(x)

@register_array_symbolic vandermonde(x::AbstractVector) begin
    size=(length(x), length(x))
    eltype=eltype(x) # optional, will default to the promoted eltypes of x
end

function v_2(x::AbstractVector)
    return eltype(x)
end

methods(v_2)

@register_array_symbolic v_3(x::AbstractVector) begin
    y = eltype(x)
    return y
end

function v_11(x::AbstractVector)
    y = eltype(x)
    return y 
end

@register_symbolic v_3(x::AbstractVector)
@register_array_symbolic v_6(x::AbstractVector) begin
    y = eltype(x)
end


@register_array_symbolic v_10(x::AbstractVector) begin
    size=(length(x), length(x))
    eltype=eltype(x) # optional, will default to the promoted eltypes of x
end

expr = Meta.parse("function v_3(x::AbstractVector)
    y = eltype(x)
    return y 
end")

expr = Meta.parse("v_3(x::AbstractVector) begin y = eltype(x) return y end")

exportall(Symbolics)

f, ftype, argnames, Ts, ret_type = destructure_registration_expr(expr, :([]))

Symbolics.destructure_registration_expr(expr, :([]))
partial_defs = :()
def_assignments = MacroTools.rmlines(partial_defs).args
defs = map(def_assignments) do ex
    @assert ex.head == :(=)
    ex.args[1] => ex.args[2]
end |> Dict

@register_symbolic support_alg.solver(x, args...; kwargs...)
methods(support_alg.solver)

# Can we register a function with splatted arguments? 
expr = :(support_alg.solver(x, args...; kwargs...))
f = expr.args[1]
args = expr.args[2:end]

argnames = map(a -> a isa Symbol ? a : a.args[1], args)

function f_test(x::AbstractMatrix) 
    return x
end

Symbolics.@register_array_symbolic f_test(x::AbstractMatrix)

# Single random variable case: 
 lb, ub = 160, 3580
#raw_moment_sequence = RawMomentSequence([1320.42, 2.1632e6, 4.18e9], lb, ub)
raw_moment_sequence = RawMomentSequence([1320.42], lb, ub)


n = 1
p_frees = @variables p_free[1:n+1]
p_frees = reduce(vcat, Symbolics.scalarize.(p_frees))

transform_functor = DiscreteMeasureTransform1(raw_moment_sequence)
@register_symbolic (transform_functor::DiscreteMeasureTransform1)(p_free::AbstractVector)

support_alg = PolyRootsSupportAlg()
weight_alg = PolyWeightAlg()

#@register_symbolic measure(SR::StieltjesTransform, c, support_alg::PolyRootsSupportAlg, weight_alg::PolyWeightAlg)

#@register_symbolic CanonicalMoments.measure(SR::StieltjesTransform, c, support_alg::PolyRootsSupportAlg, weight_alg::PolyWeightAlg)
independent_μ = transform_functor(p_frees);#; support_alg, weight_alg)
ProductDiscreteMeasure([independent_μ, independent_μ])

# Multivariable case; 
lb = [160, 12.55, 49., 54.]    # lower bounds on random variables
ub = [3580., 47.45, 51., 55.]  # upper bounds on random variables

raws = [
    [1320.42, 2.1632e6, 4.18e9], # Q, 1,2, 3 raw moments
    [30., 949.137, 31422.3], #Ks
    [50., 7501/3., 125050.], #Zv
    [54.5, 8911/3., 647569/4.] #Zm
]

raw_seqences = RawMomentSequence.(raws, lb, ub)
transforms = DiscreteMeasureTransform1.(raw_seqences)

p_frees = fill.([.1, .2, .3, .4], length.(raws).+1)
p_frees_num = Num[]
for i in 1:size(raws, 1)
    for j in 1:size(raws[1], 1)
        _name = Symbol(:p_free, i, :_, j)
        @show _name
        push!(p_frees_num, only(Symbolics.@variables $_name))
    end
end

#p_frees_num = reduce(vcat, Symbolics.scalarize.(p_frees_num))

#support_alg = PolyRootsSupportAlg()
#weight_alg = PolyWeightAlg()

independent_μs = map(transforms, p_frees_num) do t, p
    t(p; support_alg = ouq_sys.reduction_data.support_alg, weight_alg = ouq_sys.reduction_data.weight_alg)
    #t(p; support_alg, weight_alg)
end


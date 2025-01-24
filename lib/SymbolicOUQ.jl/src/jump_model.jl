struct JuMPModel end 

function expand_ouq(s::OUQSystem, alg::JuMPModel)
end

exportall(SymbolicOUQ)


enable_canonical_moments=false
s = prob

cstrs = s.admissible.cstrs
dep_N = countdeps(cstrs, s.admissible.measure)

cstrs, wm, vars = winklerize_measure(cstrs, s.admissible.measure, dep_N; enable_canonical_moments)
symbolic_measure = product_measure(wm)


winklerized_cstrs = Symbolics.scalarize.(reduce(vcat, map(c->expand_exp(c, s.admissible.measure, symbolic_measure), cstrs); init=[]))
objective = expand_exp(s.objective, s.admissible.measure, symbolic_measure)
vars = sort(unique(vcat(reduce(vcat, get_variables.(winklerized_cstrs); init=[]), vars)); by=Symbol)

function simplify_operators(constraints, objective)
end
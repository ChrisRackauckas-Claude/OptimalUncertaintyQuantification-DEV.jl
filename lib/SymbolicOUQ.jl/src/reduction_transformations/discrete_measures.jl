using DiscreteMeasures

using SymbolicOUQ
exportall(SymbolicOUQ)

function DiscreteMeasures.ProductDiscreteMeasure(admissible_set::AbstractAdmissibleSet)
end

dependency = dependency_structure(admissible_set.symbolic_measure)
length(dependency)
#dep_tuple_name = Symbol(String(join("__", nameof.()))

Symbol("__" * join(String.(nameof.(random_variables))))



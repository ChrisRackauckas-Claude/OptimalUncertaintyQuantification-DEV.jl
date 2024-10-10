
struct SymbolicMeasure 
    vars
    dep
end
struct AdmissableSet
    measure
    cstrs
end
struct OUQSystem 
    objective
    admissible
end

function measure(vars; dependency=nothing) # default dependency = ((vars...,))
    # todo: sanity checks on the  tuple structure
    if isnothing(dependency)
        dependency = ((vars...,), )
    end
    depmat = zeros(Bool, length(vars), length(vars))
    for (i, var1) in enumerate(vars)
        for (j, var2) in enumerate(vars)
            for deptuple in dependency
                if any(isequal(var1), deptuple) && any(isequal(var2), deptuple)
                    depmat[i,j] = true
                end
            end
        end
    end
    return SymbolicMeasure(vars, depmat)
end
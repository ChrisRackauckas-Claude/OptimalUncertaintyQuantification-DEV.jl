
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

"""
The `measure` function builds a SymbolicMeasure based on the given `var`s and the `dependency` structure.
`vars` is pretty simple - just a list of symbolic variables - but `dependency` is a little bit more complicated.
Variables are marked as depending on one another if they are in the same tuple in `dependency`. Suppose we have 
variables `x`, `y`, and `z`, and we know that `x`/`z` and `y` are mutually independent but that `x` and `z` depend 
on one another. We would build a measure with this information by calling `measure([x,y,z], dependency=((x,y),(z,))`.
If no `dependency` is given then we assume that all variables are dependent (e.g. `dependency=((x,y,z))` in the example).
Formally, two variables `a` and `b` depend on one another iff `(…,a,…,b,…) ∈ dependency` or `(…,b,…,a,…) ∈ dependency`.
"""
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
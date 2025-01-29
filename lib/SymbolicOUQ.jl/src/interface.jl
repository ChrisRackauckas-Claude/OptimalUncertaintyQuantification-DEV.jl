using OrderedCollections
using Symbolics

macro random_variables(block)
    lines = block isa Expr && block.head === :block ? block.args : [block]
    Base.remove_linenums!(block)

    expansions = Expr(:block)

    push!(expansions.args, :(local ind_vars_dict = SymbolicOUQ.OrderedCollections.OrderedDict{Symbol,Union{Num,Vector{Num}}}()))
    for line in lines
        @assert line isa Expr && line.head === :call && line.args[1] === :Independent "Each line must be of the form `Independent(var_name)`"
        pair = _build_independent_expr(line)
        push!(expansions.args, :(push!(ind_vars_dict, $pair)))
    end
    push!(expansions.args, :(return ind_vars_dict))
    @show expansions
    return expansions
end

function _build_independent_expr(line::Expr)
    #@show line
    var_name = line.args[2]
    if var_name isa Symbol
        #@show var_name, "varname before", typeof(var_name) 
        var_binding = first(@variables $(var_name))
        #@show var_name, "varname after", typeof(var_name) 
        #@show var_binding, typeof(var_binding)
        return quote
            Symbol(:_, nameof($var_binding)) => ($var_binding)
        end
    end
end

using OrderedCollections
macro random_variables2(block)
    # minimal version
    quote
        local d = OrderedCollections.OrderedDict(:_a => 1)
        d
    end
end

rand_vars = @random_variables2 begin end
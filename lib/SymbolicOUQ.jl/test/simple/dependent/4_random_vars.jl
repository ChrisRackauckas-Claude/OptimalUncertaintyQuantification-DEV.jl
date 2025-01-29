using SymbolicOUQ
using Symbolics



#= @macroexpand rand_vars = @random_variables begin
    Independent(a, bounds = (0,1))
    Independent([x,y],
        bounds = [
                (0.0,5.0), # bounds for x
                (-2.0,2.0) # bounds for y
            ])
end

block = quote
    Independent(a, bounds = (0, 1))
    Independent([x,y],
        bounds = [
                (0.0,5.0), # bounds for x
                (-2.0,2.0) # bounds for y
            ])
end =#

#= macro two_step(arg)
    println("I execute at parse time. The argument is: ", arg)
    val2 = "World"
    return :(println("I execute at runtime. The argument is: ", $arg, $val2))
end

@two_step("Hello")
@macroexpand @two_step("Hello")

Base.time_ns() = "Suprise"

macro time2(ex)
    return quote
        local t0 = time_ns()
        local val = $ex
        local t1 = time_ns()
        println("elapsed time: ", (t1-t0)/1e9, " seconds")
        val
    end
end

@macroexpand @time2 x = 1+1

@time2 x = 1+1 =#
rand_vars = 2 


rand_vars = @macroexpand1 @random_variables begin
    Independent(a)
    #Independent(b)
    #Independent([x,y])
end

rand_vars = @random_variables begin
    Independent(a)
    Independent(b)
    #Independent([x,y])
end

rand_vars

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@macroexpand1 @mtkmodel FOL begin
    @variables begin
        x(t) = 0.0 # dependent variables
    end
    @equations begin
        D(x) ~ (1 - x) / 3.0
    end
end

@macroexpand1 vars = @variables begin
    x(t) = 0.0 # dependent variables
end

block = quote
    Independent(a) 
    Independent(b)
    #Independent([x,y])
end

Base.remove_linenums!(block)

lines = block isa Expr && block.head === :block ? block.args : [block]

line1 = lines[1]
line2 = lines[2]

expansions = Expr(:block)
push!(expansions.args, :(local ind_vars = OrderedDict{Symbol,Union{Num,Vector{Num}}}))

for line in lines
    @assert line isa Expr && line.head === :call && line.args[1] === :Independent "Each line must be of the form `Independent(var_name)`"
    pair = _build_independent_expr(line)
    push!(expansions.args, :(push!(ind_vars, $pair)))
end

line = line1

function _build_independent_expr(line::Expr)
    var_name = line.args[2]
    if var_name isa Symbol
        @show var_name
        return quote
            @variables $(var_name)
            Symbol(:_, $var_name) => ($var_name)
        end
    end
end

r1 = _build_independent_expr(line1)
r2 = eval(r1)

macro define_var(varname)
    return :(@variables $(esc(varname)))
end

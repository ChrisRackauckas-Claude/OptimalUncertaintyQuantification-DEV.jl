using Symbolics, ModelingToolkit
using SymbolicOUQ

rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
end

head: Symbol call
args: Array{Any}((3,))
  1: Symbol Independent
  2: Symbol Q
  3: Expr
    head: Symbol kw
    args: Array{Any}((2,))
      1: Symbol bounds
      2: Expr
        head: Symbol tuple
        args: Array{Any}((2,))
          1: Float64 160.0
          2: Float64 3580.0

@variables begin
    Q, [bounds = (160.0, 3580.0)]
end


e2 = dump(:(Independent([x,y],
        bounds = [
                (0.0,5.0), # bounds for x
                (-2.0,2.0) # bounds for y
            ])))
Expr
head: Symbol call
args: Array{Any}((3,))
    1: Symbol Independent
    2: Expr
    head: Symbol vect
    args: Array{Any}((2,))
        1: Symbol x
        2: Symbol y
    3: Expr
    head: Symbol kw
    args: Array{Any}((2,))
        1: Symbol bounds
        2: Expr
        head: Symbol vect
        args: Array{Any}((2,))
            1: Expr
            head: Symbol tuple
            args: Array{Any}((2,))
                1: Float64 0.0
                2: Float64 5.0
            2: Expr
            head: Symbol tuple
            args: Array{Any}((2,))
                1: Float64 -2.0
                2: Float64 2.0
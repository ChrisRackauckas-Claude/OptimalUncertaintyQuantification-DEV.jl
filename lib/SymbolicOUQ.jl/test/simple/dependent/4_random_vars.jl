using SymbolicOUQ

@macroexpand rand_vars = @RandomVariables begin
    Independent(a, bounds = (0,1))
    Independent([x,y],
        bounds = [
            (0,5), # bounds for x
            (-2,2) # bounds for y
            ])
end

block = quote
    Independent(a, bounds = (0, 1))
    Independent([x, y], bounds = [(0, 5), (-2, 2)])
end
using SymbolicOUQ
using Symbolics

# 1. Define the random variables 
rand_vars = @random_variables begin
    Independent(a)
    Independent(b)
end





rand_vars = @macroexpand1 @random_variables begin
    Independent(a)
    Independent(b)
    #Independent([x,y])
end

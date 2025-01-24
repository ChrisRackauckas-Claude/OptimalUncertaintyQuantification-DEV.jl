

@variables x y
m = _build_submeasure([x,y],(x,y), 2)
@test m isa DiracMeasure
@test size(m.support) == (2,2)
@test length(m.weight) == 2

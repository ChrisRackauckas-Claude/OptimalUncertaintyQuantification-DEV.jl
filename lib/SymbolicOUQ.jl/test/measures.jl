@test measure([x,y,z]) == SymbolicMeasure(Num[x, y, z], Bool[1 1 1; 1 1 1; 1 1 1])
@test measure([x,y,z]; dependency=((x,y),z)) == SymbolicMeasure(Num[x, y, z], Bool[1 1 0; 1 1 0; 0 0 1])


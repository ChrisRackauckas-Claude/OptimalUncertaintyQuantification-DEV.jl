```@meta
CurrentModule = OUQDiffEq
```

# OUQDiffEq API

`OUQDiffEq` extends the static OUQ interface of [OUQBase](@ref "OUQBase API") to
initial-value problems: the objective is a functional of the ODE solution at one
or more observation times, and the uncertainty lives in the (partly uncertain)
initial condition. See the [Dynamic OUQ: Slotine](@ref) tutorial for a worked
example and [Dynamic OUQ Internals](@ref) for the architecture.

```@index
Pages = ["ouqdiffeq.md"]
```

```@autodocs
Modules = [OUQDiffEq]
Private = true
Order   = [:macro, :type, :function]
```

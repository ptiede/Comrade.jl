# Sampler interface

`Comrade.Samplers` declares the stepping interface shared by Comrade's samplers: the
functions and their contract only. Samplers add methods to them, for example
[`MoveSampler`](@ref) and, once KineticSamplers is loaded, `KineticSamplers.KineticSampler`.
Nothing is exported; call the functions qualified, since `step` would clash with
`Base.step`.

```julia
using Comrade: Samplers

state = Samplers.initialize(rng, model, sampler, Θ0)             # Θ0 is d × K
while !Samplers.warmup_done(sampler, state)
    _, state = Samplers.step_warmup(rng, model, sampler, state)
end
for i in 1:n
    transition, state = Samplers.step(rng, model, sampler, state)
    Θ = copy(Samplers.getparams(state))                           # d × K
end
```

| Function | Required | Default |
|---|---|---|
| `initialize(rng, model, sampler, Θ)` | yes | |
| `step(rng, model, sampler, state)` | yes | |
| `getparams(state)` | yes | |
| `setparams!!(model, state, Θ)` | yes | |
| `step_warmup(rng, model, sampler, state)` | no | `step` |
| `warmup_done(sampler, state)` | no | `true` |
| `getstats(state)` | no | `NamedTuple()` |

A step and `setparams!!` may reuse the state passed in; use only the returned state. A
transition or a `getparams` result may share memory with the state until the next call
that takes it. To continue with another sampler, start it at `copy(getparams(state))`.
Positions are `d × K` arrays (one column per chain) on any backend; each sampler documents
how its steps run on a device (compiled by the caller or compiling themselves).

To check a sampler against the contract, in its tests:

```julia
using Comrade, Test
Comrade.Samplers.test_interface(rng, model, sampler, Θ0)
```

## Reference

```@docs
Comrade.Samplers
Comrade.Samplers.initialize
Comrade.Samplers.step
Comrade.Samplers.step_warmup
Comrade.Samplers.warmup_done
Comrade.Samplers.getparams
Comrade.Samplers.setparams!!
Comrade.Samplers.getstats
Comrade.Samplers.test_interface
```

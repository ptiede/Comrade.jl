# Sampler interface

`Comrade.Samplers` declares the stepping interface shared by Comrade's samplers: the
functions and their contract only. Samplers add methods to them, for example
[`MoveSampler`](@ref), `KineticSamplers.KineticSampler` once KineticSamplers is loaded,
and any AbstractMCMC sampler once AbstractMCMC is loaded (see below).
Nothing is exported; call the functions qualified, since `step` would clash with
`Base.step`.

```julia
using Comrade: Samplers

state = Samplers.initialize(rng, model, sampler, Θ0)             # Θ0 is d × K
while !Samplers.warmup_done(sampler, state)
    _, state = Samplers.step_warmup(rng, model, sampler, state)
    state = Samplers.adapt!!(rng, model, sampler, state)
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
| `adapt!!(rng, model, sampler, state)` | no | returns `state` |
| `warmup_done(sampler, state)` | no | `true` |
| `getstats(state)` | no | `NamedTuple()` |

A step and `setparams!!` may reuse the state passed in; use only the returned state. A
transition or a `getparams` result may share memory with the state until the next call
that takes it. To continue with another sampler, start it at `copy(getparams(state))`.
Positions are `d × K` arrays (one column per chain) on any backend.

Every sampler runs uncompiled, as plain Julia on the arrays it is given. A sampler that
also runs on Reactant says so in its documentation, and then its `step`, `step_warmup`,
`setparams!!` and `getparams` never compile programs themselves; the caller does. They
must trace under `Reactant.@compile`, so a custom loop can compile each of them once, or
one whole iteration including the handoffs between samplers as a single program.
Everything such a step changes must live in arrays, since plain Julia values in the state
are constants of the program, and compiled steps need device generators such as
`Reactant.ReactantRNG`.

`initialize`, `adapt!!` and `getstats` are host functions: the caller does not compile
them, and they may run compiled programs of their own. `adapt!!` holds the part of warmup
that does not trace into one step (for example step-size updates read from the last block,
chain restarts, phase changes) and runs after every `step_warmup`; it alone advances
`warmup_done`. The caller may move the chains with `setparams!!` between a `step_warmup`
and its `adapt!!`, so a sampler keeps in its state what `adapt!!` needs from the step. A
driver that runs a whole sampling loop may compile and cache its own programs.

To check a sampler against the contract, in its tests:

```julia
using Comrade, Test
Comrade.Samplers.test_interface(rng, model, sampler, Θ0)
```

## AbstractMCMC samplers

Once AbstractMCMC is loaded (AdvancedHMC loads it), every `AbstractMCMC.AbstractSampler`
implements the interface by running K independent chains, one per column of `Θ`, on the
host. The model is any LogDensityProblems object, such as a transformed posterior, and is
wrapped in `AbstractMCMC.LogDensityModel`; `rng` is a vector of K generators. The sampler
must implement `AbstractMCMC.getparams`, `setparams!!` and `getstats`. `initialize`
returns the chains at `Θ`, a transition is the vector of the chains' AbstractMCMC
transitions, and `getstats` gives each statistic as a vector over chains. Keywords of
`step` and `step_warmup` go to every chain's AbstractMCMC step. AdvancedHMC adapts only
when it is told the warmup length:

```julia
using AdvancedHMC: NUTS

rngs = Xoshiro.(1:K)
state = Samplers.initialize(rngs, tpost, NUTS(0.8), Θ0)
for i in 1:nadapts
    _, state = Samplers.step_warmup(rngs, tpost, NUTS(0.8), state; n_adapts = nadapts)
end
```

## Reference

```@docs
Comrade.Samplers
Comrade.Samplers.initialize
Comrade.Samplers.step
Comrade.Samplers.step_warmup
Comrade.Samplers.adapt!!
Comrade.Samplers.warmup_done
Comrade.Samplers.getparams
Comrade.Samplers.setparams!!
Comrade.Samplers.getstats
Comrade.Samplers.test_interface
```

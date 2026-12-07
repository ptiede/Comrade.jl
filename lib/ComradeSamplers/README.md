# ComradeSamplers

The stepping interface shared by Comrade's samplers. It declares functions and their
contract only; samplers (for example Comrade's `MoveSampler`) add methods to them.

```julia
import ComradeSamplers as CS

state = CS.initialize(rng, model, sampler, Θ0)                 # Θ0 is d × K
while !CS.warmup_done(sampler, state)
    _, state = CS.step_warmup(rng, model, sampler, state)
end
for i in 1:n
    transition, state = CS.step(rng, model, sampler, state)
    Θ = copy(CS.getparams(state))                               # d × K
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
that takes it. To continue with another sampler, start it at
`copy(getparams(state))`. Positions are `d × K` arrays (one column per chain) on any
backend; each sampler documents how its steps run on a device (compiled by the caller
or compiling themselves). See the module docstring (`?ComradeSamplers`) for the full contract.

To check a sampler against the contract, in its tests:

```julia
using ComradeSamplers, Test
ComradeSamplers.test_interface(rng, model, sampler, Θ0)
```

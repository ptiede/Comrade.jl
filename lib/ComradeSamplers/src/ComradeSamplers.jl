"""
    ComradeSamplers

The stepping interface shared by Comrade's samplers. This package declares the functions
and their contract; samplers live in other packages and add methods to them. Nothing is
exported: call the functions qualified (`ComradeSamplers.step`), since `step` would clash
with `Base.step`.

A sampler implements

  - `initialize(rng, model, sampler, Θ)` and `step(rng, model, sampler, state)`,
  - `getparams(state)` and `setparams!!(model, state, Θ)`,

and may implement `step_warmup`, `warmup_done` and `getstats`, which have defaults.

# Contract

  - **Positions** are `d × K` arrays, one column per chain, on whatever backend the sampler
    runs (a host `Array`, a device array, ...). A single chain is `d × 1`.
  - **Running on a device** is the sampler's to document. A sampler may expect the caller
    to compile its steps (e.g. with `Reactant.@compile`) or may compile its own programs,
    in which case the caller calls its steps directly.
  - **`rng`** is whatever the sampler documents, e.g. one generator for all chains or one
    per chain.
  - **Memory may be reused.** A step may reuse the state it is given: after
    `step(rng, model, sampler, state)` or `setparams!!(model, state, Θ)` returns, use only
    the returned state. A transition, and the array `getparams` returns, may share memory
    with the state; they are valid until the next call that takes that state. Copy them to
    keep them.
  - **Handing chains to another sampler** needs no extra function: start the other
    sampler from the current positions,
    `initialize(rng, model, other, copy(getparams(state)))`.

`test_interface` (available after `using Test`) checks a sampler against this contract.
"""
module ComradeSamplers

"""
    initialize(rng, model, sampler, Θ) -> state

The state of `sampler` with its chains at the positions `Θ` (`d × K`). `getparams` and
`getstats` work on it.
"""
function initialize end

"""
    step(rng, model, sampler, state) -> (transition, state)

Take one step of `sampler` on `model` from `state` and return what the step produced
(`transition`, whose content the sampler documents) and the new state. `state` may be
reused and must not be used afterward.
"""
function step end

"""
    step_warmup(rng, model, sampler, state; kwargs...) -> (transition, state)

Like `step`, but also adapts the sampler's tuning parameters. Defaults to `step`.
"""
step_warmup(rng, model, sampler, state; kwargs...) = step(rng, model, sampler, state; kwargs...)

"""
    warmup_done(sampler, state) -> Bool

Whether the sampler's own warmup schedule is finished, so the caller can stop calling
`step_warmup`. Defaults to `true`, for samplers whose warmup length the caller chooses.
"""
warmup_done(sampler, state) = true

"""
    getparams(state) -> Θ

The chains' current positions as a `d × K` array. `Θ` may share memory with `state`.
"""
function getparams end

"""
    setparams!!(model, state, Θ) -> state

Move the chains to the positions `Θ` (`d × K`) and return the new state. `state` may be
reused and must not be used afterward. Throws a `DimensionMismatch` if `size(Θ)` differs
from `size(getparams(state))`.
"""
function setparams!! end

"""
    getstats(state) -> NamedTuple

Statistics of the last step (acceptance rates, step sizes, ...). Defaults to an empty
`NamedTuple`.
"""
getstats(state) = NamedTuple()

"""
    test_interface(rng, model, sampler, Θ0; nwarmup = 2, nsteps = 2)

Run `sampler` on `model` from the `d × K` positions `Θ0` and test, in a `@testset`, that
it follows the ComradeSamplers contract: every step returns a `(transition, state)` pair,
positions stay `d × K` from `initialize` on, `warmup_done` returns a `Bool`, `getstats` a `NamedTuple`,
`setparams!!` to `Θ0` reads back as `Θ0` and stepping continues afterward, and
`setparams!!` with a wrong size throws a `DimensionMismatch`. The old state is never
reused after a step. Requires `using Test`.
"""
function test_interface end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if exc.f === test_interface && isnothing(Base.get_extension(@__MODULE__, :ComradeSamplersTestExt))
            print(io, "\n`test_interface` is defined once the Test standard library is loaded: run `using Test`.")
        end
    end
    return nothing
end

end

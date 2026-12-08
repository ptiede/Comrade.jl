"""
    Samplers

The stepping interface shared by Comrade's samplers. This module declares the functions
and their contract; samplers add methods to them. Nothing is exported: call the functions
qualified (`Samplers.step`), since `step` would clash with `Base.step`.

A sampler implements

  - `initialize(rng, model, sampler, Θ)` and `step(rng, model, sampler, state)`,
  - `getparams(state)` and `setparams!!(model, state, Θ)`,

and may implement `step_warmup`, `adapt!!`, `warmup_done` and `getstats`, which have
defaults.

# Contract

  - **Positions** are `d × K` arrays, one column per chain, on whatever backend the sampler
    runs (a host `Array`, a device array, ...). A single chain is `d × 1`.
  - **Compiled steps.** Every sampler runs uncompiled, as plain Julia on the arrays it is
    given. A sampler that also runs on Reactant says so in its documentation, and then its
    `step`, `step_warmup`, `setparams!!` and `getparams` never compile programs
    themselves: they must trace under the caller's `Reactant.@compile`, so a custom loop
    can compile one iteration, handoffs between samplers included, as one program. Such
    steps keep everything they change in arrays (a plain Julia value in the state, such as
    a counter or a `Symbol` phase, is a constant of a compiled program; that bookkeeping
    belongs in `adapt!!`) and need device generators (e.g. `Reactant.ReactantRNG`; a host
    generator is read once, when the program is traced).
  - **Host functions.** `initialize`, `adapt!!` and `getstats` are never compiled by the
    caller and may run compiled programs of their own.
  - **Warmup** alternates `step_warmup` and `adapt!!`: call `adapt!!` after
    every `step_warmup`, before the next one. The caller may move the chains with
    `setparams!!` in between, so whatever `adapt!!` needs from the warmup step (e.g. the
    positions it ended at) is kept in the state.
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
module Samplers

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

Like `step`, but also adapts the sampler's tuning parameters. Defaults to `step`. Call
`adapt!!` on the returned state before the next `step_warmup`.
"""
step_warmup(rng, model, sampler, state; kwargs...) = step(rng, model, sampler, state; kwargs...)

"""
    adapt!!(rng, model, sampler, state) -> state

The host part of a warmup step, called after every `step_warmup`: the adaptation that does
not trace into one compiled step (e.g. step-size updates from the step's statistics, chain
restarts, a change of warmup phase). The caller does not compile it; it may run compiled
programs of its own. `state` may be reused and must not be used afterward. Defaults to
returning `state`, for samplers that adapt inside `step_warmup`.
"""
adapt!!(rng, model, sampler, state) = state

"""
    warmup_done(sampler, state) -> Bool

Whether the sampler's own warmup schedule is finished, so the caller can stop calling
`step_warmup`. Only `adapt!!` advances it. Defaults to `true`, for samplers whose warmup
length the caller chooses.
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
it follows the `Samplers` contract, calling `adapt!!` after each `step_warmup`: every step
returns a `(transition, state)` pair, positions stay `d × K` from `initialize` on,
`warmup_done` returns a `Bool`, `getstats` a `NamedTuple`, `setparams!!` to `Θ0` reads back
as `Θ0` and stepping continues afterward, and `setparams!!` with a wrong size throws a
`DimensionMismatch`. The old state is never reused after a step. Whether the functions
trace under `Reactant.@compile` is not checked. Requires `using Test`.
"""
function test_interface end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if exc.f === test_interface &&
                isnothing(Base.get_extension(parentmodule(@__MODULE__), :ComradeTestExt))
            print(io, "\n`test_interface` is defined once the Test standard library is loaded: run `using Test`.")
        end
    end
    return nothing
end

end

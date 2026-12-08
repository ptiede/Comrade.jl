module ComradeAbstractMCMCExt

using AbstractMCMC
using AbstractMCMC: AbstractSampler, LogDensityModel
using Comrade: Samplers
using Random: AbstractRNG
using StructArrays: StructArray, components

# K independent AbstractMCMC chains: one sampler state per chain, and their positions as
# the columns of `Θ`.
struct ChainStates{S <: AbstractVector, T <: AbstractMatrix}
    states::S
    Θ::T
end

function check_chains(rngs, K)
    length(rngs) == K || throw(
        DimensionMismatch("got $(length(rngs)) generators for $K chains; pass one per chain")
    )
    return nothing
end

function Samplers.initialize(
        rngs::AbstractVector{<:AbstractRNG}, model, sampler::AbstractSampler, Θ::AbstractMatrix
    )
    check_chains(rngs, size(Θ, 2))
    m = LogDensityModel(model)
    states = map(rngs, eachcol(Θ)) do rng, θ
        _, state = AbstractMCMC.step(rng, m, sampler; initial_params = copy(θ))
        return AbstractMCMC.setparams!!(m, state, copy(θ))
    end
    return ChainStates(states, copy(Θ))
end

function step_chains(f, rngs, model, sampler, state::ChainStates; kwargs...)
    check_chains(rngs, length(state.states))
    m = LogDensityModel(model)
    steps = map((rng, s) -> f(rng, m, sampler, s; kwargs...), rngs, state.states)
    states = last.(steps)
    foreach((θ, s) -> copyto!(θ, AbstractMCMC.getparams(m, s)), eachcol(state.Θ), states)
    return first.(steps), ChainStates(states, state.Θ)
end

Samplers.step(rngs, model, sampler::AbstractSampler, state::ChainStates; kwargs...) =
    step_chains(AbstractMCMC.step, rngs, model, sampler, state; kwargs...)

Samplers.step_warmup(rngs, model, sampler::AbstractSampler, state::ChainStates; kwargs...) =
    step_chains(AbstractMCMC.step_warmup, rngs, model, sampler, state; kwargs...)

Samplers.getparams(state::ChainStates) = state.Θ

function Samplers.setparams!!(model, state::ChainStates, Θ)
    size(Θ) == size(state.Θ) || throw(
        DimensionMismatch("the chains have size $(size(Θ)); the state holds $(size(state.Θ))")
    )
    m = LogDensityModel(model)
    states = map((s, θ) -> AbstractMCMC.setparams!!(m, s, copy(θ)), state.states, eachcol(Θ))
    copyto!(state.Θ, Θ)
    return ChainStates(states, state.Θ)
end

Samplers.getstats(state::ChainStates) = components(StructArray(map(AbstractMCMC.getstats, state.states)))

end

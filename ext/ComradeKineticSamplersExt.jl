module ComradeKineticSamplersExt

using Comrade.Samplers: Samplers
using KineticSamplers: KineticSamplers, KineticSampler, KineticState

Samplers.initialize(rngs, target, sampler::KineticSampler, Θ) =
    KineticSamplers.initialize(rngs, target, sampler, Θ)
Samplers.step(rngs, target, sampler::KineticSampler, state::KineticState) =
    KineticSamplers.step(rngs, target, sampler, state)
Samplers.step_warmup(rngs, target, sampler::KineticSampler, state::KineticState) =
    KineticSamplers.step_warmup(rngs, target, sampler, state)
Samplers.warmup_done(sampler::KineticSampler, state::KineticState) =
    KineticSamplers.warmup_done(sampler, state)
Samplers.getparams(state::KineticState) = KineticSamplers.getparams(state)
Samplers.setparams!!(target, state::KineticState, Θ) =
    KineticSamplers.setparams!!(target, state, Θ)
Samplers.getstats(state::KineticState) = KineticSamplers.getstats(state)

end

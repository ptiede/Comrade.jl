module ComradeSamplersKineticSamplersExt

using ComradeSamplers: ComradeSamplers
using KineticSamplers: KineticSamplers, KineticSampler, KineticState

ComradeSamplers.initialize(rngs, target, sampler::KineticSampler, Θ) =
    KineticSamplers.initialize(rngs, target, sampler, Θ)
ComradeSamplers.step(rngs, target, sampler::KineticSampler, state::KineticState) =
    KineticSamplers.step(rngs, target, sampler, state)
ComradeSamplers.step_warmup(rngs, target, sampler::KineticSampler, state::KineticState) =
    KineticSamplers.step_warmup(rngs, target, sampler, state)
ComradeSamplers.warmup_done(sampler::KineticSampler, state::KineticState) =
    KineticSamplers.warmup_done(sampler, state)
ComradeSamplers.getparams(state::KineticState) = KineticSamplers.getparams(state)
ComradeSamplers.setparams!!(target, state::KineticState, Θ) =
    KineticSamplers.setparams!!(target, state, Θ)
ComradeSamplers.getstats(state::KineticState) = KineticSamplers.getstats(state)

end

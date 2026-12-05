module ComradeAdvancedHMCExt

using Comrade
using AdvancedHMC
using AdvancedHMC: AbstractHMCSampler

using AbstractMCMC
using AbstractMCMC: Sample
using Accessors
using DocStringExtensions
using LogDensityProblems
using Printf
using Random
using StatsBase
using Serialization


function initialize_params(rng, tpost, initial_params)
    isnothing(initial_params) && return prior_sample(rng, tpost)
    return Comrade.inverse(tpost, initial_params)
end

# internal method that makes the HMCSampler
function make_sampler(rng, ∇ℓ, sampler::AdvancedHMC.AbstractHMCSampler, θ0)
    metric = AdvancedHMC.make_metric(sampler, ∇ℓ)
    hamil = AdvancedHMC.Hamiltonian(metric, ∇ℓ)
    ϵ = AdvancedHMC.make_step_size(rng, sampler, hamil, θ0)
    integr = AdvancedHMC.make_integrator(sampler, ϵ)
    κ = AdvancedHMC.make_kernel(sampler, integr)
    adaptor = AdvancedHMC.make_adaptor(sampler, metric, integr)
    return AdvancedHMC.LogDensityModel(∇ℓ), HMCSampler(κ, metric, adaptor)
end


function AbstractMCMC.steps(
        rng::Random.AbstractRNG, tpost::Comrade.TransformedVLBIPosterior,
        sampler::AbstractHMCSampler; initial_params = nothing, kwargs...
    )
    θ0 = initialize_params(rng, tpost, initial_params)
    model, smplr = make_sampler(rng, tpost, sampler, θ0)
    return AbstractMCMC.steps(rng, model, smplr; initial_params = θ0, kwargs...)
end

"""
    sample(rng, post::AbstractVLBIPosterior, sampler::AbstractHMCSampler, nsamples, args...; saveto = MemoryStore(), initial_params = nothing, transport_method = nothing, restart = false, kwargs...)

Sample from the posterior `post` using the sampler `sampler` for `nsamples` samples. Additional
arguments are forwarded to AbstractMCMC.sample. If `saveto` is a DiskStore, the samples will be
saved to disk. If `initial_params` is not `nothing` then the sampler will start from that point.

## Arguments

 - rng: The random number generator to use
 - post: The posterior to sample from, a `VLBIPosterior` or one already in a latent space
   (e.g. `asflat(post)`)
 - nsamples: The total number of samples

## Keyword Arguments

 - `saveto`: If a DiskStore, the samples will be saved to disk, if [`MemoryStore`](@ref) the samples will be stored in memory/ram.
 - `initial_params`: The initial parameters to start the sampler from. If `nothing` then the sampler will start from a random point in the prior.
 - `transport_method`: The latent space to sample in. The default (`nothing`) uses the
    unconstrained flat space, i.e. `asflat`, or keeps the latent space of a posterior that
    has one. Pass e.g. `StdNormal()` (re-exported from ProbabilityTransports) to sample a
    standard-normal–standardized posterior instead. Note
    that HMC needs an unbounded latent space, so the unit hypercube (`StdUniform`) is not a
    good choice here.
 - `restart`: Continue an interrupted run from the checkpoint in `saveto`, which must be a
    `DiskStore`.
 - `n_adapts = min(nsamples ÷ 2, 1000)`: the number of warmup (adaptation) steps. They are
    the first `n_adapts` of the `nsamples` draws returned, so drop them before using the chain
    (unlike [`ReactantNUTS`](@ref), whose `nsamples` draws all follow its warmup).
 - `kwargs`: Additional keyword arguments to pass to the sampler. To see them see the
    AdvancedHMC documentation.

## Disk callback

When `saveto` is a [`DiskStore`](@ref), its `callback` runs after every batch (`stride`
samples) is written to disk, receiving the `info` `NamedTuple` whose common fields are
documented in [`Comrade.default_disk_callback`](@ref). The backend-specific `info.extras`
(not part of the cross-backend contract) on this AdvancedHMC path carries:

 - `extras.stats`: the batch's `samplerstats` (`tree_depth`, `log_density`,
   `numerical_error`, `step_size`, ...), as returned by [`samplerstats`](@ref).

Unless you pass your own `DiskStore(; callback = ...)`, a richer AdvancedHMC-specific
logger (mean/mode tree depth, divergences, average log-posterior) is used in place of the
generic default.
"""
function AbstractMCMC.sample(
        rng::Random.AbstractRNG, post::Comrade.AbstractVLBIPosterior,
        sampler::AbstractHMCSampler, nsamples, args...;
        saveto = MemoryStore(), initial_params = nothing, transport_method = nothing, restart::Bool = false,
        n_adapts = min(nsamples ÷ 2, 1000), kwargs...
    )

    saveto isa DiskStore && return sample_to_disk(rng, post, sampler, nsamples, args...; outdir = saveto.name, output_stride = min(saveto.stride, nsamples), callback = saveto.callback, initial_params, transport_method, restart, n_adapts, kwargs...)
    restart && throw(ArgumentError("restart=true requires saveto::DiskStore"))

    if isnothing(Comrade.admode(post))
        throw(ArgumentError("You must specify an automatic differentiation type in VLBIPosterior with admode kwarg"))
    end

    tpost = Comrade.maybe_transport(post, transport_method)
    θ0 = initialize_params(rng, tpost, initial_params)
    model, smplr = make_sampler(rng, tpost, sampler, θ0)

    res = sample(
        rng, model, smplr, nsamples, args...;
        initial_params = θ0, saveto = saveto, chain_type = Array, n_adapts, kwargs...
    )

    stats = getproperty.(res, :stat)
    samples = getproperty.(getproperty.(res, :z), :θ)
    chain = transform.(Ref(tpost), samples)
    return PosteriorSamples(chain, stats; metadata = Dict(:sampler => :AHMC, :sampler_kwargs => kwargs, :post => tpost))
end

# Disk sampling stuff goes here
function initialize(
        rng::Random.AbstractRNG, tpost::Comrade.TransformedVLBIPosterior,
        sampler::AbstractHMCSampler, nsamples, args...;
        n_adapts = min(nsamples ÷ 2, 1000),
        initial_params = nothing, outdir = "Results",
        output_stride = min(100, nsamples),
        restart = false,
        kwargs...
    )
    if restart
        ckpt = joinpath(outdir, "checkpoint.jls")
        isfile(ckpt) || throw(ArgumentError("cannot restart: no checkpoint at $ckpt"))
        (; pt, state) = deserialize(ckpt)
        return pt, state
    end

    if isnothing(initial_params)
        @warn "No starting location chosen, picking start from prior"
    end
    t = AbstractMCMC.steps(rng, tpost, sampler; initial_params, n_adapts, kwargs...)
    return Iterators.partition(t, output_stride), nothing
end


"""
    ahmc_disk_callback(info)

Default [`DiskStore`](@ref) callback for the AdvancedHMC path. Logs the per-batch summary
the disk sampler has historically printed (timing, mean/mode tree depth, divergences, and
average log-posterior). Used automatically unless the `DiskStore` carries a custom
`callback`. Reads the AHMC-specific `info.extras.stats` (the per-batch `samplerstats`).
"""
function ahmc_disk_callback(info)
    st = info.extras.stats
    ndiv = count(info.numerical_error)
    @info(
        "Batch $(info.round)/$(info.nrounds) statistics:\n" *
            "  Total time:      $(info.time) seconds\n" *
            "  Mean tree depth: $(round(mean(st.tree_depth); digits = 1))\n" *
            "  Mode tree depth: $(StatsBase.mode(st.tree_depth))\n" *
            "  n-divergences:   $(ndiv)/$(info.num_samples)\n" *
            "  Avg log-post:    $(mean(st.log_density))\n"
    )
    return (; info.round, info.num_samples, info.step_size, n_divergences = ndiv)
end

# Append the chunk `next` (at most `remaining` of its draws) to the chain `out` on disk,
# then save the checkpoint before the index, so a crash between them loses draws from the
# index instead of counting a chunk the sampler will draw again.
function _process_samples(pt, tpost, next, time, nscans, out, remaining, outdir, round, callback)
    (chunk, state) = next
    chunk = chunk[1:min(length(chunk), remaining)]
    stats = getproperty.(chunk, :stat)
    samples = transform.(Ref(tpost), getproperty.(getproperty.(chunk, :z), :θ))
    s = PosteriorSamples(samples, stats; metadata = Dict(:sampler => :AHMC))

    out = Comrade.appenddraws(out, Comrade.postsamples(s), Comrade.samplerstats(s))
    serialize(joinpath(outdir, "checkpoint.jls"), (; pt, state, out, iter = round))
    Comrade.writeindex(out)

    # Build the unified callback `info` (see `Comrade.default_disk_callback`). Backend-specific
    # data goes under `extras` (NOT part of the cross-backend contract); here that is the full
    # per-batch `samplerstats` (tree depth, log density, ...) so the AHMC default callback can
    # report the richer per-batch summary.
    ss = samplerstats(s)
    info = (;
        round, nrounds = nscans,
        num_samples = length(samples), time,
        step_size = last(ss.step_size),
        params = last(samples),
        numerical_error = collect(Bool, ss.numerical_error),
        extras = (; stats = ss),
    )
    callback(info)
    return out, state
end

function sample_to_disk(
        rng::Random.AbstractRNG, post::Comrade.AbstractVLBIPosterior,
        sampler::AbstractHMCSampler, nsamples, args...;
        n_adapts = min(nsamples ÷ 2, 1000),
        initial_params = nothing, outdir = "Results",
        restart = false,
        output_stride = min(100, nsamples),
        callback = Comrade.default_disk_callback,
        transport_method = nothing,
        kwargs...
    )

    # The DiskStore's default callback is the generic, cross-backend logger; on the AHMC
    # path swap in the richer AHMC summary unless the user supplied their own callback.
    callback = (callback === Comrade.default_disk_callback) ? ahmc_disk_callback : callback

    if output_stride > nsamples
        @warn "Output stride is greater than the number of samples, setting output stride to number of samples"
        output_stride = nsamples
    end

    tpost = Comrade.resolve_disk_transport(post, outdir, restart, transport_method)
    if restart
        pf = joinpath(outdir, "parameters.jls")
        isfile(pf) || throw(ArgumentError("cannot restart: no index at $pf"))
        prev = deserialize(pf).params
        # The checkpointed sampler draws chunks of the saved chain's stride.
        output_stride = prev.stride
        out = Comrade.DiskOutput(abspath(outdir), prev.nfiles, prev.stride, prev.nsamples)
        if out.nsamples >= nsamples
            @warn "Not sampling: the chain in $outdir already holds $(out.nsamples) draws, and $nsamples were requested"
            return out
        end
        @info "Resuming from draw $(out.nsamples + 1)"
    else
        Comrade.clearchain(outdir)
        out = Comrade.DiskOutput(abspath(outdir), 0, output_stride, 0)
        mkpath(outdir)
        serialize(joinpath(outdir, "metadata.jls"), Dict{Symbol, Any}(:sampler => :AHMC))
    end

    nscans = cld(nsamples, output_stride)
    pt, state = initialize(
        rng, tpost, sampler, nsamples, args...;
        n_adapts,
        initial_params, restart, outdir, output_stride, kwargs...
    )

    round = cld(out.nsamples, output_stride)
    while out.nsamples < nsamples
        next = nothing
        t = @elapsed begin
            next = isnothing(state) ? iterate(pt) : iterate(pt, state)
        end
        round += 1
        out, state = _process_samples(pt, tpost, next, t, nscans, out, nsamples - out.nsamples, outdir, round, callback)
    end

    return out
end


end

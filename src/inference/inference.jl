using AbstractMCMC, PrettyTables
using Serialization

include("optimization.jl")
include("posteriorsamples.jl")
include("moves.jl")
include("move_set.jl")
include("chain_moves.jl")
include("reactant.jl")


export MemoryStore, DiskStore, default_disk_callback, load_samples, ReactantNUTS

"""
    MemoryStore

Stored the HMC samplers in memory or ram.
"""
struct MemoryStore end


"""
    default_disk_callback(info) -> NamedTuple

Default per-batch callback used by [`DiskStore`](@ref). It logs one summary line for the
batch just written to disk and returns a small `NamedTuple` (collected into the sampler's
`sample_history` metadata).

`info` is a `NamedTuple` describing the batch. The fields **guaranteed by every sampler
backend** (AdvancedHMC's `sample` and `ReactantNUTS`) — i.e. the ones this default callback
uses — are:

  - `round::Int`                    : batch index (1-based)
  - `nrounds::Int`                  : total number of batches
  - `num_samples::Int`              : draws in this batch
  - `time::Real`                    : wall-clock seconds spent drawing this batch
  - `numerical_error::Vector{Bool}` : per-draw divergence flags
  - `params`                        : last draw, as the constrained `(; sky[, instrument])` `NamedTuple`
  - `step_size::Real`               : current leapfrog step size
  - `extras::NamedTuple`            : backend-specific data — present on every backend, but
                                      its CONTENTS are NOT guaranteed to match across backends

`info.extras` is where each backend exposes whatever it can cheaply provide (AdvancedHMC's
`samplerstats`, ReactantNUTS's host-side `MCMCState` view, ...). A callback that reaches into
`extras` is therefore backend-specific; the fields are documented on the corresponding
`sample` method (AdvancedHMC's `sample` and `ReactantNUTS`'s `sample`).

A custom callback can do anything with `info`, e.g. plot the current draw:

```julia
DiskStore(; name = "Results", callback = info -> display(imageviz(intensitymap(skymodel(post, info.params.sky), g))))
```
"""
function default_disk_callback(info)
    ndiv = count(info.numerical_error)
    @info "sampling batch $(info.round)/$(info.nrounds)" num_samples = info.num_samples time = info.time step_size = info.step_size n_divergences = "$(ndiv)/$(info.num_samples)"
    return (; info.round, info.num_samples, info.step_size, n_divergences = ndiv)
end


"""
    DiskStore(;name::String = "Results", stride::Int = 100, callback = default_disk_callback)

Type that specifies to save the samples results to disk.

# Fields
$(FIELDS)
"""
Base.@kwdef struct DiskStore{C}
    """
    Path of the directory where the results will be saved. If the path does not exist
    it will be automatically created.
    """
    name::String = "Results"
    """
    The output stride, i.e. every `stride` steps the MCMC output will be dumped to disk.
    """
    stride::Int = 100
    """
    A callback `info -> ...` run after every batch is written to disk. Shared by the
    AdvancedHMC and `ReactantNUTS` disk-sampling paths; see [`default_disk_callback`](@ref)
    for the fields of `info`. The default logs a one-line summary per batch.
    """
    callback::C = default_disk_callback
end
# Positional convenience constructors that preserve the pre-`callback` API. Adding the
# `callback` field made the `@kwdef`-generated positional constructor 3-arg, so restore the
# 1- and 2-arg forms explicitly (they default the callback).
DiskStore(name::String) = DiskStore(name, 100, default_disk_callback)
DiskStore(name::String, stride::Int) = DiskStore(name, stride, default_disk_callback)

# Internal: resolve the latent-space posterior for a disk-backed sampler run while keeping its
# latent space consistent across restarts.
#
# On a fresh run the `transport_method` argument is persisted to `<outdir>/transport.jls`. On a
# `restart` it is reloaded and replayed through `maybe_transport`, so — because `post` is the
# same — the resumed chain reconstructs the exact same latent space rather than silently falling
# back to the default (a non-`nothing` `transport_method` on restart is warned as ignored).
# Persisting the argument itself (not a recovered space) keeps this robust to any space value.
# Runs whose checkpoint predates this file, and non-disk (`outdir === nothing`) runs, fall back
# to `maybe_transport(post, transport_method)`.
function resolve_disk_transport(post, outdir, restart, transport_method)
    isnothing(outdir) && return maybe_transport(post, transport_method)
    spacefile = joinpath(outdir, "transport.jls")
    if restart && isfile(spacefile)
        launched = deserialize(spacefile)
        isnothing(transport_method) || @warn(
            "Ignoring `transport_method` on restart; resuming in the latent space the run was started in.",
            launched,
        )
        return maybe_transport(post, launched)
    end
    mkpath(outdir)
    serialize(spacefile, transport_method)
    return maybe_transport(post, transport_method)
end

# A chain on disk: `nsamples` draws in `nfiles` scan files of `stride` draws each, except the
# last, which may hold fewer.
struct DiskOutput
    filename::String
    nfiles::Int
    stride::Int
    nsamples::Int
end

scanfile(out::DiskOutput, k) = joinpath(abspath(out.filename), "samples", "output_scan_$(lpad(k, 5, '0')).jls")

# Append `chain` and its `stats` to the chain `out`, filling its last scan file to `stride`
# draws before starting another, and return the extended chain. The caller writes the index.
# A file is extended with only the draws `out` counts, so draws written after the index was
# last saved are replaced.
function appenddraws(out::DiskOutput, chain, stats)
    mkpath(dirname(scanfile(out, 1)))
    nfiles, n, k = out.nfiles, out.nsamples, firstindex(chain)
    while k <= lastindex(chain)
        held = n - (nfiles - 1) * out.stride
        if nfiles == 0 || held == out.stride
            nfiles += 1
            held = 0
            old = nothing
        else
            old = deserialize(scanfile(out, nfiles))
        end
        js = k:min(lastindex(chain), k + out.stride - held - 1)
        samples, st = chain[js], stats[js]
        if !isnothing(old)
            samples = vcat(old.samples[1:held], samples)
            st = vcat(old.stats[1:held], st)
        end
        serialize(scanfile(out, nfiles), (; samples, stats = st))
        n += length(js)
        k = last(js) + 1
    end
    return DiskOutput(out.filename, nfiles, out.stride, n)
end

writeindex(out::DiskOutput) = serialize(joinpath(out.filename, "parameters.jls"), (; params = out))

# The scan files in `dir`'s `samples` directory.
function scanfiles(dir::String)
    sampdir = joinpath(dir, "samples")
    isdir(sampdir) || return String[]
    return filter(f -> startswith(f, "output_scan_") && endswith(f, ".jls"), readdir(sampdir))
end

# Remove, with a warning, any chain stored in `dir`, so that a fresh run does not mix its
# draws with an earlier run's.
function clearchain(dir::String)
    scans = scanfiles(dir)
    stale = filter(isfile, joinpath.(dir, ["parameters.jls", "metadata.jls"]))
    isempty(scans) && isempty(stale) && return nothing
    @warn "\"$dir\" already contains a sampled chain ($(length(scans)) scan file(s)); removing it to start fresh. Pass `restart = true` to continue an interrupted run instead."
    foreach(f -> rm(joinpath(dir, "samples", f)), scans)
    foreach(rm, stale)
    return nothing
end

"""
    load_samples(out::DiskOutput, indices=Base.Colon(); table=:both)
    load_samples(out::String, indices=Base.Colon(); table=:both)

The the results from a HMC run saved to disk. To read in the output the user can either
pass the resulting `out` object, or the path to the directory that the results were saved,
i.e. the path specified in [`DiskStore`](@ref).

# Arguments
  - `out::Union{String, DiskOutput}`: If `out` is a string is must point to the direct that the `DiskStore`
     pointed to. Otherwise it is what is directly returned from sample.
  - `indices`: The indices of the samples to load into memory, e.g., a range, a vector of
     indices, or a `Bool` mask over all samples. The default is to load the entire table.
     Only the sample files holding these draws are read, each once.


# Keyword Arguments
  - `table`: The table to read: `:both` (the default) gives the MCMC chain with its sampler
     statistics, `:samples` the chain alone, and `:stats` the sampler statistics alone, e.g., the
     log density of each sample and tree statistics.
"""
function load_samples(out::DiskOutput, indices = Base.Colon(); table = :both)
    table in (:samples, :stats, :both) ||
        throw(ArgumentError("table must be :samples, :stats or :both, got $(repr(table))"))
    files = [scanfile(out, k) for k in 1:out.nfiles]
    pieces = map(_file_draws(files, indices, out)) do (file, js)
        s = deserialize(file)
        return (; samples = s.samples[js], stats = s.stats[js])
    end
    stats = StructArray(reduce(vcat, [p.stats for p in pieces]))
    table === :stats && return stats
    chain = reduce(vcat, [p.samples for p in pieces])
    mf = joinpath(abspath(out.filename), "metadata.jls")
    metadata = isfile(mf) ? deserialize(mf) : Dict{Symbol, Any}()
    return PosteriorSamples(chain, table === :both ? stats : nothing; metadata)
end

# Each sample file to read, in order, with the draws to keep from it.
_file_draws(files, ::Base.Colon, out) = [f => (1:_filedraws(out, k)) for (k, f) in enumerate(files)]
_filedraws(out::DiskOutput, k) = k < out.nfiles ? out.stride : out.nsamples - (out.nfiles - 1) * out.stride
function _file_draws(files, indices, out)
    inds = (1:out.nsamples)[indices]
    inds isa AbstractVector || throw(ArgumentError("indices must select a collection of samples, got $(typeof(indices))"))
    isempty(inds) && throw(ArgumentError("no draws selected"))
    runs = Pair{String, Vector{Int}}[]
    for i in inds
        f, j = fldmod1(i, out.stride)
        f <= length(files) ||
            error("draw $i is in sample file $f, but $(out.filename) has $(length(files)) sample files")
        if isempty(runs) || first(last(runs)) != files[f]
            push!(runs, files[f] => [j])
        else
            push!(last(runs).second, j)
        end
    end
    return runs
end

function load_samples(out::String, indices = Base.Colon(); table = :both)
    @assert isdir(abspath(out)) "$out is not a directory. This isn't where the HMC samples are stored"
    @assert isfile(joinpath(abspath(out), "parameters.jls")) "no parameters.jls in $out; this directory holds no chain yet"
    p = deserialize(joinpath(abspath(out), "parameters.jls")).params
    if p.filename != abspath(out)
        @warn "filename stored in params does not equal what was passed\n" *
            "we will load the path passed\n  $(out)."
        p = DiskOutput(out, p.nfiles, p.stride, p.nsamples)
    end
    return load_samples(p, indices; table)
end


# include(joinpath(@__DIR__, "fishermatrix.jl"))

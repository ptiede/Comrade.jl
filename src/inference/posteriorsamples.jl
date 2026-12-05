export PosteriorSamples, postsamples, samplerstats, samplerinfo, resample_equal


"""
    PosteriorSamples(chain, stats; metadata=Dict(:sampler=>:unknown))

This is the default sampler output from Comrade MCMC extensions. The object contains the
posterior samples, the sampler statistics, and metadata about the sampler used.

`stats` is either `nothing` or the per-sample statistics, given as an array or as a
`NamedTuple` of arrays, with one entry per sample in `chain`.

Indexing this array behaves like indexing the samples organized as a StructArray. By
default all NamedTuples and Tuples are unwrapped.

The samples of several chains are a draws × chains `PosteriorSamples`, made with `hcat` of
the chains' samples (`reduce(hcat, chains)` for a vector of them). Then `s[i, k]` is draw `i`
of chain `k`, `s[:, k]` is chain `k`, each parameter (e.g. `s.sky.σ`) is a draws × chains
array, and linear indexing, iteration and [`Comrade.rmap`](@ref) run over the draws of all
chains. With MCMCDiagnosticTools loaded, `ess`, `rhat` and `mcse` of a `PosteriorSamples`
give the diagnostic of every parameter, nested like the output of `rmap`.

To access the samples use [`postsamples`](@ref) and to access the sampler statistics use [`samplerstats`](@ref),
or the acesss sampler specific information use [`samplerinfo`](@ref).

To recursively map a function over the samples the unexported [`Comrade.rmap`](@ref).
"""
struct PosteriorSamples{T, N, C <: AbstractArray{T, N}, S, M} <: AbstractArray{T, N}
    chain::C
    stats::S
    metadata::M
    function PosteriorSamples{T, N, C, S, M}(chain, stats, metadata) where {T, N, C, S, M}
        stats isa AbstractArray && size(chain) != size(stats) &&
            throw(ArgumentError("chain and stats must have the same size, got $(size(chain)) and $(size(stats))"))
        return new{T, N, C, S, M}(chain, stats, metadata)
    end
end

function PosteriorSamples(chain, stats; metadata = Dict(:sampler => :unknown))
    c = _convert2structarr(chain)
    st = _statsarray(stats)
    return PosteriorSamples{eltype(c), ndims(c), typeof(c), typeof(st), typeof(metadata)}(c, st, metadata)
end

Base.@deprecate PosteriorSamples(chain, stats, metadata) PosteriorSamples(chain, stats; metadata)

# Zero-field types stay a plain column because StructArrays rejects them, e.g. an empty
# parameter group.
_convert2structarr(x::Union{<:NamedTuple, <:AbstractArray}) = StructArray(x, unwrap = (T -> (T <: Union{NamedTuple, Tuple}) && fieldcount(T) > 0))
_convert2structarr(x::StructArray) = x

_statsarray(x::StructArray) = x
_statsarray(x::Union{NamedTuple, AbstractArray}) = StructArray(x)
_statsarray(x) = x


function Base.parent(s::PosteriorSamples)
    return postsamples(s)
end

function Base.size(s::PosteriorSamples)
    return size(parent(s))
end

Base.getindex(s::PosteriorSamples, i::Integer) = getindex(postsamples(s), i)
Base.getindex(s::PosteriorSamples, i::Integer, j::Integer, I::Integer...) = getindex(postsamples(s), i, j, I...)

# Base's fallbacks for selections and concatenation would copy the samples but leave the
# sampler statistics uninitialized.
function Base.getindex(s::PosteriorSamples, I::Union{Colon, AbstractArray, Integer}...)
    return PosteriorSamples(postsamples(s)[I...], _select(samplerstats(s), I...); metadata = samplerinfo(s))
end

_select(::Nothing, I...) = nothing
_select(stats, I...) = stats[I...]

_mapstats(f, ::Nothing) = nothing
_mapstats(f, stats) = f(stats)

Base.copy(s::PosteriorSamples) = PosteriorSamples(copy(postsamples(s)), _mapstats(copy, samplerstats(s)); metadata = samplerinfo(s))
function Base.reverse(s::PosteriorSamples; dims = :)
    st = _mapstats(x -> reverse(x; dims), samplerstats(s))
    return PosteriorSamples(reverse(postsamples(s); dims), st; metadata = samplerinfo(s))
end
function Base.permutedims(s::PosteriorSamples, perm)
    st = _mapstats(x -> permutedims(x, perm), samplerstats(s))
    return PosteriorSamples(permutedims(postsamples(s), perm), st; metadata = samplerinfo(s))
end
Base.permutedims(s::PosteriorSamples{<:Any, 2}) = permutedims(s, (2, 1))

const VecOrMatSamples = Union{PosteriorSamples{<:Any, 1}, PosteriorSamples{<:Any, 2}}
Base.hcat(s::VecOrMatSamples, ss::VecOrMatSamples...) = _cat(hcat, s, ss...)
Base.vcat(s::VecOrMatSamples, ss::VecOrMatSamples...) = _cat(vcat, s, ss...)
Base.reduce(::typeof(hcat), ss::AbstractVector{<:VecOrMatSamples}) = hcat(ss...)
Base.reduce(::typeof(vcat), ss::AbstractVector{<:VecOrMatSamples}) = vcat(ss...)

# The result carries the metadata of the first samples.
function _cat(f, ss::PosteriorSamples...)
    stats = map(samplerstats, ss)
    all(isnothing, stats) || !any(isnothing, stats) ||
        throw(ArgumentError("cannot concatenate samples with and without sampler statistics"))
    st = all(isnothing, stats) ? nothing : f(stats...)
    return PosteriorSamples(f(map(postsamples, ss)...), st; metadata = samplerinfo(first(ss)))
end


# New contents have no sampler statistics, so `map` and the like give a plain array.
Base.similar(s::PosteriorSamples, ::Type{S}, dims::Dims) where {S} = similar(postsamples(s), S, dims)

Base.IndexStyle(::Type{<:PosteriorSamples{T, N, C}}) where {T, N, C} = Base.IndexStyle(C)

rmap(f, x) = f(x)

"""
    rmap(f, x::PosteriorSamples)

Recursively map a function `f` over the elements of `x`. For instance to compute the mean
of all fields you can do `Comrade.rmap(mean, chain)`
"""
rmap(f, x::PosteriorSamples) = rmap(f, postsamples(x))

function rmap(f, t::Tuple)
    return map(x -> rmap(f, x), t)
end

function rmap(f, nt::NamedTuple{N, T}) where {N, T}
    return NamedTuple{N}(map(x -> rmap(f, x), values(nt)))
end

function rmap(f, x::StructArray)
    return NamedTuple{propertynames(x)}(map(x -> rmap(f, x), StructArrays.components(x)))
end

function rmap(f, x::StructArray{<:Tuple})
    return map(x -> rmap(f, x), StructArrays.components(x))
end

# An empty parameter group (empty NamedTuple or Tuple, kept as a plain column by
# `_convert2structarr`) maps to an empty group without calling `f`, which would fail on it
# (e.g. `mean`). The `StructArray` methods resolve ambiguities with the methods above.
rmap(::Any, ::AbstractArray{<:NamedTuple{(), Tuple{}}}) = NamedTuple()
rmap(::Any, ::StructArray{<:NamedTuple{(), Tuple{}}}) = NamedTuple()
rmap(::Any, ::AbstractArray{Tuple{}}) = ()
rmap(::Any, ::StructArray{Tuple{}}) = ()


function Base.show(io::IO, ::MIME"text/plain", s::PosteriorSamples)
    println(io, "PosteriorSamples")
    println(io, "  Samples size: ", ndims(s) == 2 ? "$(size(s, 1)) draws × $(size(s, 2)) chains" : size(s))
    println(io, "  sampler used: ", get(samplerinfo(s), :sampler, "unknown"))
    ct = postsamples(s)
    pretty_table(
        io, [rmap(mean, ct)]; title = "Mean", alignment = :l
    )
    return pretty_table(
        io, [rmap(std, ct)]; title = "Std. Dev.", alignment = :l
    )

end


function Base.propertynames(s::PosteriorSamples)
    return propertynames(postsamples(s))
end

function Base.getproperty(s::PosteriorSamples, p::Symbol)
    return getproperty(postsamples(s), p)
end

"""
    postsamples(s::PosteriorSamples)

Return the samples from the PosteriorSamples object `s`
"""
function postsamples(s::PosteriorSamples)
    return getfield(s, :chain)
end

"""
    samplerstats(s::PosteriorSamples)

Return the sampler statistics from the PosteriorSamples object `s`
"""
function samplerstats(s::PosteriorSamples)
    return getfield(s, :stats)
end


"""
    samplerinfo(s::PosteriorSamples)

Return the metadata from the PosteriorSamples object `s`.
"""
function samplerinfo(s::PosteriorSamples)
    return getfield(s, :metadata)
end


"""
    resample_equal(post::PosteriorSamples, n::Integer)

Resample the posterior samples so you have `n` samples of equal weight. In order for this method to
be applicable a `:weights` field must be present in the sampler statistics and the weight
must correspond to the probability weights of the samples.
"""
function resample_equal(post::PosteriorSamples, n::Integer)
    !(:weights ∈ propertynames(samplerstats(post))) && throw(ArgumentError("Weights not in chain stats, cannot resample"))
    echain = sample(post, AbstractMCMC.StatsBase.Weights(samplerstats(post).weights), n)
    metadata = samplerinfo(post)
    metadata[:sampler] = :NestedSamplers_resampled
    return PosteriorSamples(echain, nothing; metadata)
end

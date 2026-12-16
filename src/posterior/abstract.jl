using LinearAlgebra
using VLBILikelihoods: VLBILikelihoods, AmplitudeLikelihood, ClosurePhaseLikelihood,
    CoherencyLikelihood, ComplexVisLikelihood, RiceAmplitudeLikelihood
# One `loglikelihood` with Distributions and StatsBase, so loading them with Comrade does not clash.
import StatsBase: loglikelihood

export logdensityof, dimension, skymodel, instrumentmodel, dataproducts,
    forward_model, prior_sample, simulate_observation,
    VLBIPosterior, loglikelihood, chi2, residuals, ndata


"""
    $(TYPEDEF)

An abstract VLBI posterior. See [`VLBIPosterior`](@ref) for a concrete implementation.
This implements the  `DensityInterface` and `LogDensityProblem` interfaces.

Default methods include:

 - `logprior(d::AbstractVLBIPosterior, θ)`: Computes the log-prior of the posterior.
 - `loglikelihood(d::AbstractVLBIPosterior, θ)`: Computes the log-likelihood of the posterior.
 - `dimension(d::AbstractVLBIPosterior)`: Returns the dimension of the posterior.
 - `skymodel(d::AbstractVLBIPosterior, θ)`: Returns the sky model of the posterior.
 - `prior_sample(rng::AbstractRandom, d::AbstractVLBIPosterior, dims...)`: Samples from the prior of the posterior.
 - `forward_model(d::AbstractVLBIPosterior, θ)`: Computes the forward model visibilities of the posterior.
 - `dataproducts(d::AbstractVLBIPosterior)`: Returns the data products you are fitting as a tuple.

"""
abstract type AbstractVLBIPosterior end
@inline DensityInterface.DensityKind(::AbstractVLBIPosterior) = DensityInterface.IsDensity()


"""
    logprior(d::AbstractVLBIPosterior, θ)

Computes the log-prior of the posterior `d` with parameters `θ`.
"""
logprior(d::AbstractVLBIPosterior, θ) = logdensityof(d.prior, θ)
# The scalar type of the weights: coherency data have matrix weights.
logprior(d::AbstractVLBIPosterior, ::NamedTuple{()}) = zero(real(eltype(eltype(baseimage(weight(_commonvis(d.data)))))))

LogDensityProblems.logdensity(d::AbstractVLBIPosterior, θ) = logdensityof(d, θ)
LogDensityProblems.dimension(d::AbstractVLBIPosterior) = dimension(d)
LogDensityProblems.capabilities(::Type{<:AbstractVLBIPosterior}) = LogDensityProblems.LogDensityOrder{0}()

"""
    skymodel(d::AbstractVLBIPosterior)

Returns the sky model of the posterior `d`.
"""
skymodel(d::AbstractVLBIPosterior) = getfield(d, :skymodel)

"""
    instrumentmodel(d::AbstractVLBIPosterior)

Returns the instrument model of the posterior `d`.
"""
instrumentmodel(d::AbstractVLBIPosterior) = getfield(d, :instrumentmodel)
dimension(d::AbstractVLBIPosterior) = length(d.prior)
EnzymeRules.inactive(::typeof(instrumentmodel), args...) = nothing


function DensityInterface.logdensityof(post::AbstractVLBIPosterior, x)
    pr = logprior(post, x)
    l = loglikelihood(post, x)
    # isnan(l) && throw(ArgumentError("NaN in loglikelihood at $x"))
    return l + pr
end

prior_sample(post::AbstractVLBIPosterior, args...) = prior_sample(Random.default_rng(), post, args...)

"""
    prior_sample([rng::AbstractRNG], post::AbstractVLBIPosterior, dims...)

Returns a sample from the prior distribution of the posterior. If `dims` are given, returns an
array of size `dims` of independent draws.
"""
function prior_sample(rng, post::AbstractVLBIPosterior)
    return rand(rng, post.prior)
end


function prior_sample(rng, post::AbstractVLBIPosterior, dims...)
    return map(CartesianIndices(dims)) do _
        return prior_sample(rng, post)
    end
end

# The model image and visibilities, the latter over the sky model's visibility domain, which is
# laid out in partitions for a posterior placed on devices.
@inline function forward_model_map(D, d::AbstractVLBIPosterior, θ)
    img, vis = idealmaps(D, skymodel(d), θ)
    return img, apply_instrument(vis, instrumentmodel(d), _instrumentvalues(θ))
end

# The instrument parameters of `θ`; an ideal instrument has none.
_instrumentvalues(θ::NamedTuple) = haskey(θ, :instrument) ? θ.instrument : (;)

"""
    forward_model(d::AbstractVLBIPosterior, θ) -> (img, vis)

The model of the posterior `d` at the parameters `θ`: the model image `img`, which image-domain
data reduce (a scalar zero when `d` has none), and the model visibilities `vis` after the
instrument, complex visibilities or coherency matrices rather than the observed data products.
`vis` is an `IntensityMap` over the records and channels of the data, in their order. A
multi-field posterior gives both keyed by field name.

For a posterior placed on devices, call it inside `@jit`. `vis` then keeps its values where they
are on the devices, and [`tohost`](@ref)`(vis, d)` copies them to the host.
"""
@inline function forward_model(d::AbstractVLBIPosterior, θ)
    img, vis = forward_model_map(datatype(typeof(d)), d, θ)
    return img, tablemap(vis, ComradeBase.visdomain(skymodel(d)), datatables(d.data))
end

# The values `vis` over the visibility domain `d` of a sky model as a map over the table `t`.
tablemap(vis, d, t::VisTable) = IntensityMap(ComradeBase.hostview(baseimage(vis), DD.dims(d)), domain(t))
tablemap(vis::NamedTuple, d::NamedTuple, t::NamedTuple) = map(tablemap, vis, d, t)

"""
    loglikelihood(d::AbstractVLBIPosterior, θ)

Computes the log-likelihood of the posterior `d` with parameters `θ`.
"""
@inline function loglikelihood(d::AbstractVLBIPosterior, θ)
    img, vis = forward_model_map(datatype(typeof(d)), d, θ)
    return logdensityofvis(d.lklhds, vis) + logdensityofimg(d.lklhdsimg, img)
end

"""
    skymodel(post::AbstractVLBIPosterior, θ)

Returns the sky model or image of a posterior using the parameter values`θ`
"""
function skymodel(post::AbstractVLBIPosterior, θ)
    return skymodel(post.skymodel, θ.sky)
end

"""
    instrumentmodel(post::AbstractVLBIPosterior, θ)

The Jones matrices `J_a U_a` of a posterior's instrument at the parameter values `θ`, for every
station, time stamp and channel of its data, as an array over `(Ant, Ti, Fr)` (see
[`forward_jones`](@ref)). A multi-field posterior gives one array per field, keyed by field name.
A self-calibrated station phase is included, solved for the sky at `θ`; without an instrument
model the Jones matrices are the identity.
"""
function instrumentmodel(post::AbstractVLBIPosterior, θ)
    modelvis() = last(idealmaps(datatype(typeof(post)), skymodel(post), θ))
    return forwardjones(instrumentmodel(post), _instrumentvalues(θ), datatables(post.data), modelvis)
end

# `modelvis()` computes the model visibilities, which only a self-calibrated phase needs.
forwardjones(J, x, t, modelvis) = forward_jones(J, x, t)
forwardjones(J::FieldInstruments, x, t::NamedTuple, modelvis) = map((j, tf) -> forwardjones(j, x, tf, modelvis), J.fields, t)
forwardjones(J::ObservedSelfCalInstrumentModel, x, t, modelvis) = forward_jones(J, x, modelvis(), t)

# The visibility table of the data products of each field.
datatables(data::Tuple) = _commonvis(data)
datatables(data::NamedTuple) = map(datatables, data)


"""
    dataproducts(d::AbstractVLBIPosterior)

The visibility-domain data products of `d` as a tuple, in the order given to
[`VLBIPosterior`](@ref); a multi-field posterior gives one tuple per field, keyed by field name.
"""
function dataproducts(d::AbstractVLBIPosterior)
    return getfield(d, :data)
end


@inline function logdensityofvis(lklhds, vis::AbstractArray)
    fl = Base.Fix2(logdensityof, vis)
    ls = map(fl, lklhds)
    return sum(ls)
end

@inline function logdensityofimg(lklhds::Tuple, img)
    fl = Base.Fix2(logdensityof, img)
    ls = map(fl, lklhds)
    return sum(ls)
end

## There is no image data so just return 0
@inline function logdensityofimg(lklhds::Tuple{}, img::Number)
    return zero(img)
end

# The scalar type of the image: a polarized image holds `StokesParams`.
@inline function logdensityofimg(lklhds::Tuple{}, img::AbstractArray{T}) where {T}
    return zero(real(eltype(T)))
end


include("likelihood.jl")
include("vlbiposterior.jl")
include("fields.jl")
include("transformed.jl")

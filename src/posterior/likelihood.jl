"""
    makelikelihood(d)

The likelihood of the data product `d`: an object `ℓ` whose `logdensityof(ℓ, μ)` is the
log-likelihood of the model values `μ`, the visibilities or the image according to
[`datadomain`](@ref).
"""
function makelikelihood end

struct ConditionedLikelihood{F, O}
    kernel::F
    obs::O
end
@inline DensityInterface.logdensityof(d::ConditionedLikelihood, μ) = logdensityof(@inline(d.kernel(μ)), d.obs)


"""
    likelihood(d::ConditionedLikelihood, μ)

Returns the likelihood of the model, with parameters μ. That is, we return the
distribution of the data given the model parameters μ. Samples from this distribution
are simulated data.
"""
likelihood(d::ConditionedLikelihood, μ) = d.kernel(μ)


struct _Visibility{W, L}
    w::W
    L::L
end

(v::_Visibility)(μ) = ComplexVisLikelihood(baseimage(μ), v.w, v.L)

function _vislikelihood(vis, w)
    lnorm = VLBILikelihoods.lognorm(ComplexVisLikelihood(vis, w))
    return ConditionedLikelihood(_Visibility(w, lnorm), vis)
end

struct _Coherency{W, L}
    w::W
    L::L
end

(c::_Coherency)(μ) = CoherencyLikelihood(_storage(baseimage(μ)), c.w, c.L)


function _coherencylikelihood(vis, w)
    lnorm = VLBILikelihoods.lognorm(CoherencyLikelihood(vis, w))
    return ConditionedLikelihood(_Coherency(w, lnorm), vis)
end

struct _VisAmp{W, L}
    w::W
    L::L
end

(v::_VisAmp)(μ) = RiceAmplitudeLikelihood(abs.(baseimage(μ)), v.w, v.L)

function _amplikelihood(amp, w)
    lnorm = VLBILikelihoods.lognorm(RiceAmplitudeLikelihood(amp, w))
    return ConditionedLikelihood(_VisAmp(w, lnorm), amp)
end

struct _LCamp{F, S, L}
    f::F
    S::S
    L::L
end

function (c::_LCamp)(μ)
    return AmplitudeLikelihood(c.f(baseimage(μ)), c.S, c.L)
end

struct _CPhase{F, S, L}
    f::F
    S::S
    L::L
end

function (c::_CPhase)(μ)
    return ClosurePhaseLikelihood(c.f(baseimage(μ)), c.S, c.L)
end

datadomain(::Type{<:VisTable}) = VisDomain()
datadomain(::Type{<:ClosureTable}) = VisDomain()

makelikelihood(t::ScalarVisTable) = _vislikelihood(_dense(measurement(t)), _dense(weight(t)))
# Coherencies go to the likelihood as dense `(…, 2, 2)` arrays.
makelikelihood(t::VisTable{Visibilities, Correlations}) = _coherencylikelihood(_dense(measurement(t)), _dense(weight(t)))
makelikelihood(t::VisTable{<:VisAmplitudes}) = _amplikelihood(_dense(measurement(t)), _dense(weight(t)))

# The closures of model visibilities `vis` over a table's records: their measured values, by
# record then channel, through the design matrix.
struct _ClosureOf{K, D, P}
    keep::K
    design::D
    product::P
end
(c::_ClosureOf)(vis) = c.design * _closurevalue.(Ref(c.product), vis[c.keep])
EnzymeRules.inactive_type(::Type{<:_ClosureOf}) = true

function makelikelihood(ct::ClosureTable)
    Σ = VLBILikelihoods.CholeskyFactor(getfield(ct, :covariance))
    f = _ClosureOf(_measuredvalues(getfield(ct, :vis)), getfield(ct, :design), ct.product)
    x = Vector(baseimage(measurement(ct)))
    if ct.product isa ClosurePhases
        lnorm = VLBILikelihoods.lognorm(ClosurePhaseLikelihood(x, Σ))
        return ConditionedLikelihood(_CPhase(f, Σ, lnorm), x)
    else
        lnorm = VLBILikelihoods.lognorm(AmplitudeLikelihood(x, Σ))
        return ConditionedLikelihood(_LCamp(f, Σ, lnorm), x)
    end
end

export ImgNormalData

"""
    ImgNormalData(reduction, measurement, noise)

Image-domain data with a normal likelihood: `reduction(img)` of the model image `img` is
compared with `measurement`, with standard deviation `noise`. For example,
`ImgNormalData(fluxdensity, 0.6, 0.1)` constrains the total flux density of the image. For a
[`MultiSkyModel`](@ref), `img` is a `NamedTuple` of the component images.
"""
struct ImgNormalData{F, M, N}
    reduction::F
    measurement::M
    noise::N
end

datadomain(::Type{<:ImgNormalData}) = ImageDomain()


struct _Reduced{F, T}
    f::F
    σ::T
end

struct NormalFast{T, S}
    μ::T
    σ::S
end

function DensityInterface.logdensityof(d::NormalFast, x)
    dev = (x .- d.μ) .* inv.(d.σ)
    exponent = -sum(abs2, dev) / 2
    return exponent
end

function (c::_Reduced)(μ)
    return NormalFast(c.f(μ), c.σ)
end

function makelikelihood(data::ImgNormalData)
    σ = data.noise
    meas = data.measurement
    f = data.reduction
    ℓ = ConditionedLikelihood(_Reduced(f, σ), meas)
    return ℓ
end

struct ArrayPrior{D, A, R, C}
    default_dist::D
    override_dist::A
    refant::R
    phase::Bool
    centroid_station::C
    gauge::Symbol
end


"""
    ArrayPrior(default_dist; refant=NoReference(), phase=false, gauge=:none, kwargs...)

Construct a prior for an entire array of sites.

 - The `default_dist` is the default distribution for all sites. This may be an
[`IIDSitePrior`](@ref) or a time-correlated [`GaussMarkovSitePrior`](@ref).
 - Different priors for specified sites can be set using kwargs.
 - The `refant`  set the reference antennae to be used and is typically only done for priors that
correspond to gain phases.
 - The `phase` argument is a boolean that specifies if
the prior is for a `phase` or not. *The phase argument is experimental and we
recommend setting it to false currently.*
 - The `gauge` argument is `:none` (the default) or `:phase`. `gauge = :phase` marks the
parameter as one term of the station phase. Baseline phases depend only on differences of
station phases, so the sum of the `gauge = :phase` terms at a site is determined only up to
one constant per (time, frequency). When several such terms are added (for example a
track-level offset plus a per-integration residual), references placed on each term can
leave the sum undetermined. The [`InstrumentModel`](@ref) then finds the remaining flat
directions with [`Comrade.gauge_pins`](@ref) and, depending on its `gaugefix` setting,
throws or pins them.

# Example

```julia
p = ArrayPrior(IIDSitePrior(ScanSeg(), VLBIGaussian(0, 0.1)); LM = IIDSitePrior(ScanSeg(), VLBIGaussian(0.0, 1.0)) refant=SEFDReference())
```

means that every site has a normal prior with mean 0 and 0.1 std. dev. except LM which is mean
zero and unit std. dev. Finally the refant is using the [`SEFDReference`](@ref) scheme.
"""
function ArrayPrior(dist; refant = NoReference(), phase = false, gauge = :none, kwargs...)
    # if centroid_station isa Tuple{<:Symbol, <:Symbol}
    #     centroid_station = NamedTuple{centroid_station}((0.0, 0.0))
    # end
    g = Symbol(gauge)
    g in (:none, :phase) ||
        throw(ArgumentError("ArrayPrior gauge must be :none or :phase, got :$g"))
    return ArrayPrior(dist, kwargs, refant, phase, nothing, g)
end


# function site_priors(d::ArrayPrior, array)
#     return site_tuple(array, d.default_dist; d.override_dist...)
# end


struct ObservedArrayPrior{D, S} <: Distributions.ContinuousMultivariateDistribution
    dists::D
    sitemap::S
    phase::Bool
end
Base.eltype(d::ObservedArrayPrior) = eltype(d.dists)
Base.length(d::ObservedArrayPrior) = length(d.dists)
Dists.logpdf(d::ObservedArrayPrior, x::AbstractVector{<:Number}) = Dists.logpdf(d.dists, parent(x))
Dists._rand!(rng::Random.AbstractRNG, d::ObservedArrayPrior, x::AbstractArray{<:Real}) = SiteArray(Dists._rand!(rng, d.dists, x), d.sitemap)
# Flat (`TVFlat`) path: a TransformVariables instrument transform wrapping the raw
# TV node of the inner distribution, so it slots into the single flat TV tree.
function PT.transport_node(d::ObservedArrayPrior, space::PT.TVFlat)
    inner = PT.transport_node(d.dists, space)
    d.phase && return MarkovInstrumentTransform(inner, d.sitemap)
    return InstrumentTransform(inner, d.sitemap)
end

# Std-space (`StdUniform`/`StdNormal`) path: a ProbabilityTransports node wrapping the
# PT node of the inner distribution.
function PT.transport_node(d::ObservedArrayPrior, space::PT.AbstractStdDist)
    inner = PT.transport_node(d.dists, space)
    d.phase && return StdMarkovInstrumentTransform(inner, d.sitemap)
    return StdInstrumentTransform(inner, d.sitemap)
end

function build_sitemap(d::ArrayPrior, array)
    # construct the site by site prior
    sites_prior = site_tuple(array, d.default_dist; d.override_dist...)

    # Now we need all possible times to make sure we have all combinations
    T = array[:Ti]
    F = array[:Fr]


    # Ok to so this we are going to construct the schema first over sites.
    # At the end we may re-order depending on the schema ordering we want
    # to use.
    lists = map(keys(sites_prior)) do s
        seg = segmentation(sites_prior[s])
        # get all the indices where this site is present
        inds_s = findall(x -> ((x[1] == s)||x[2] == s), array[:sites])
        # Get all the times and frequencies for that site
        ts = T[inds_s]
        fs = F[inds_s]
        tfs = zip(ts, fs)
        # Now makes the acceptable time stamps given the segmentation
        tstamp = timestamps(seg, array)
        fchan = freqchannels(SpectralWindow(), array)
        # Now we find commonalities
        tf = Tuple{eltype(tstamp), eltype(fchan)}[]
        for f in fchan, t in tstamp
            if any(x -> (x[1] ∈ t && x[2] ∈ f), tfs) && ((!((t, f) ∈ tf)))
                push!(tf, (t, f))
            end
        end
        missed = unique(filter(x -> !any(p -> x[1] ∈ p[1] && x[2] ∈ p[2], tf), collect(tfs)))
        isempty(missed) || throw(
            ArgumentError(
                "site $s has data at $(length(missed)) (time, frequency) points that no " *
                    "segment of its $(seg) segmentation covers, first at time " *
                    "$(first(missed[1])) h and frequency $(last(missed[1])) Hz"
            )
        )
        return first.(tf), last.(tf)
    end
    tlists = first.(lists)
    flists = last.(lists)
    # construct the schema
    slist = mapreduce((t, s) -> fill(s, length(t)), vcat, tlists, keys(sites_prior))
    tlist = reduce(vcat, tlists)
    flist = reduce(vcat, flists)


    tlistre = similar(tlist)
    slistre = similar(slist)
    flistre = similar(flist)
    # Now rearrange so we have frquency, time, site ordering (sites are the fastest changing)
    tuni = sort(unique((tlist)))
    funi = sort(unique((flist)))
    ind0 = 1
    for f in funi, t in tuni
        ind = (f .== flist) .& (t .== tlist)
        vtlist = @view tlist[ind]
        vslist = @view slist[ind]
        vflist = @view flist[ind]
        tlistre[ind0:(ind0 + length(vtlist) - 1)] .= vtlist
        slistre[ind0:(ind0 + length(vtlist) - 1)] .= vslist
        flistre[ind0:(ind0 + length(vtlist) - 1)] .= vflist
        ind0 += length(vtlist)
    end
    return SiteLookup(tlistre, flistre, slistre)
end

function ObservedArrayPrior(d::ArrayPrior, array::EHTArrayConfiguration)
    smap = build_sitemap(d, array)
    site_dists = site_tuple(array, d.default_dist; d.override_dist...)
    # Time-correlated site priors are built in gauss_markov.jl.
    any(needs_chain_machinery, values(site_dists)) &&
        return build_markov_observed(d, site_dists, smap, array)
    dists = build_dist(site_dists, smap, array, d.refant, d.centroid_station)
    return ObservedArrayPrior(dists, smap, d.phase)
end


# Flat (`TVFlat`) form: a TransformVariables transform that fixes some indices.
struct PartiallyFixedTransform{T, I, F} <: TV.AbstractTransform
    transform::T
    variate_index::I
    fixed_index::I
    fixed_values::F
end

TV.dimension(t::PartiallyFixedTransform) = TV.dimension(t.transform)

# Scatter `vals` into `y` at the host-side indices `inds`. Under Reactant the broadcast
# lowers to one `stablehlo.scatter` rather than a per-element loop. ComradeReactantExt
# overloads this for traced arrays, because the bounds check uses scalar indexing and a
# single-element scatter fails (EnzymeAD/Reactant.jl#2960).
function scatter_values!(y, inds, vals)
    y[inds] .= vals
    return y
end

# Scatter the variate `y` and the fixed (reference) `fixed_values` back into the full
# parameter vector. Both scatters go through `scatter_values!` so that the Reactant
# overload applies.
function fill_partially_fixed!(yfv, variate_index, fixed_index, y, fixed_values)
    scatter_values!(yfv, variate_index, y)
    scatter_values!(yfv, fixed_index, fixed_values)
    return yfv
end

# Shared by the flat and Std transforms: allocate the full parameter vector and scatter
# the variate and fixed values into it.
function expand_partially_fixed(t, y)
    yfv = similar(y, length(t.variate_index) + length(t.fixed_index))
    return fill_partially_fixed!(yfv, t.variate_index, t.fixed_index, y, t.fixed_values)
end

function TV.transform_with(flag::TV.LogJacFlag, t::PartiallyFixedTransform, x, index)
    y, ℓ, index = TV.transform_with(flag, t.transform, x, index)
    return expand_partially_fixed(t, y), ℓ, index
end


function TV.inverse_at!(x::AbstractArray, index, t::PartiallyFixedTransform, y)
    return TV.inverse_at!(x, index, t.transform, y[t.variate_index])
end

TV.inverse_eltype(t::PartiallyFixedTransform, y::Type) = TV.inverse_eltype(t.transform, y)


# Std-space (`StdUniform`/`StdNormal`) form: a ProbabilityTransports node that fixes
# some indices. Mirrors the flat form but carries no Jacobian.
struct StdPartiallyFixedTransform{T, I, F} <: PT.AbstractTransport
    transform::T
    variate_index::I
    fixed_index::I
    fixed_values::F
end

PT.dimension(t::StdPartiallyFixedTransform) = PT.dimension(t.transform)

function PT.pfwd_step(t::StdPartiallyFixedTransform, x, index)
    y, index = PT.pfwd_step(t.transform, x, index)
    return expand_partially_fixed(t, y), index
end

function PT.pback_step!(y::AbstractVector, index, t::StdPartiallyFixedTransform, x)
    return PT.pback_step!(y, index, t.transform, @view(x[t.variate_index]))
end

PT.pback_eltype(t::StdPartiallyFixedTransform) =
    PT.pback_eltype(t.transform)


struct PartiallyConditionedDist{D <: Distributions.ContinuousMultivariateDistribution, I, F} <: Distributions.ContinuousMultivariateDistribution
    dist::D
    variate_index::I
    fixed_index::I
    fixed_values::F
end

Base.length(d::PartiallyConditionedDist) = length(d.variate_index) + length(d.fixed_index)
Base.eltype(d::PartiallyConditionedDist) = eltype(d.dist)


Distributions.sampler(d::PartiallyConditionedDist) = d

function Distributions.logpdf(d::PartiallyConditionedDist, x::AbstractVector)
    xv = @view parent(x)[d.variate_index]
    return Dists.logpdf(d.dist, xv)
end

function Distributions._rand!(rng::AbstractRNG, d::PartiallyConditionedDist, x::AbstractArray{<:Real})
    rand!(rng, d.dist, @view(x[d.variate_index]))
    # Now adjust the other indices
    x[d.fixed_index] .= d.fixed_values
    return x
end

function PT.transport_node(t::PartiallyConditionedDist, space::PT.TVFlat)
    return PartiallyFixedTransform(
        PT.transport_node(t.dist, space), t.variate_index, t.fixed_index, t.fixed_values
    )
end
function PT.transport_node(t::PartiallyConditionedDist, space::PT.AbstractStdDist)
    return StdPartiallyFixedTransform(
        PT.transport_node(t.dist, space), t.variate_index, t.fixed_index, t.fixed_values
    )
end

function build_dist(dists::NamedTuple, smap::SiteLookup, array, refants, centroid_station)
    ts = smap.times
    ss = smap.sites
    # fs = smap.frequencies
    fixedinds, vals = reference_indices(array, smap, refants)
    if any(!isnothing ∘ initprior, values(dists))
        fixedinds = convert(Vector{Int}, fixedinds)
        vals = vals === nothing ? Float64[] : convert(Vector{Float64}, vals)
        # `init = FixedInit(v)` fixes each site's first stamp per frequency channel to `v`.
        # A stamp the referencing scheme also fixes must get the same value.
        for s in keys(dists)
            ini = initprior(getproperty(dists, s))
            ini === nothing && continue
            for f in unique(smap.frequencies)
                sinds = findall(
                    i -> ss[i] == s && smap.frequencies[i] == f, eachindex(ss)
                )
                isempty(sinds) && continue
                i1 = sinds[argmin(view(ts, sinds))]
                j = findfirst(==(i1), fixedinds)
                if j === nothing
                    push!(fixedinds, i1)
                    push!(vals, ini.value)
                elseif vals[j] != ini.value
                    throw(
                        ArgumentError(
                            "init = FixedInit($(ini.value)) for site $s conflicts " *
                                "with the reference value $(vals[j]) already fixing " *
                                "its first stamp"
                        )
                    )
                end
            end
        end
    end

    if !(centroid_station isa Nothing)
        centstat = keys(centroid_station)
        vals = values(centroid_station)
        centroid1 = findfirst(==(centstat[1]), ss)
        centroid2 = findfirst(==(centstat[2]), ss)
        (centroid1 === nothing || centroid2 === nothing) && throw(ArgumentError("Centroid station not found in site list"))
        append!(fixedinds, [centroid1, centroid2])
        vals = append!(collect(vals), [vals[1], vals[2]])
    end

    variateinds = setdiff(eachindex(ts), fixedinds)
    dist = map(variateinds) do i
        getproperty(dists, ss[i]).dist
    end
    dist = Dists.product_distribution(dist)
    length(fixedinds) == 0 && return dist
    return PartiallyConditionedDist(dist, variateinds, fixedinds, vals)
end

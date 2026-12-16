"""
    todevice(post::VLBIPosterior, layout::ShardLayout)
    todevice(post::VLBIPosterior, sharding::Reactant.Sharding.AbstractSharding)

Return a copy of the host posterior `post` with its arrays placed on Reactant devices.

With a `layout`, each field's dual domain is placed by `layout` (see `todevice` for dual
domains): a `Ti` or `Fr` key cuts the visibilities into one partition per device along the
key's mesh axes, at the image's plane boundaries when the layout splits the image's planes,
and into balanced runs otherwise. The placed visibilities keep the host order apart from
these cuts and the padding that gives the partitions a common length. The data, weights and
the instrument's per-visibility station-cell indices follow the visibility points, with
padding at weight 0. Everything else is replicated: the sky function and its metadata, the
instrument terms and their per-cell values, and the image-domain likelihoods. Dim lookups
stay on the host. Every key of `layout` other than `Ti` and `Fr` must be a dimension of each
field's image. The components of a `MultiSkyModel` share the visibility points of the
component whose image has the most dims that `layout` splits; a static image is evaluated on
those points, and the planes of another cube must fall on the same cuts.

Closure products are laid out in the partitions of the visibilities they read, by time stamp
and channel, so each device forms the closures of its own visibilities. The self-calibrated
station phase is replicated: every device reads all model visibilities at the measured
values, so XLA gathers them from the devices that hold them.

With a `sharding`, every array is placed with it: `todevice(post, Reactant.Sharding.NoSharding())`
places the posterior on one device. The visibilities are laid out as with a layout that
splits nothing, in one partition.

The prior stays on the host, as constants of the compiled program.

Functions of a posterior, such as [`forward_model`](@ref), [`residuals`](@ref), [`chi2`](@ref),
[`instrumentmodel`](@ref) and [`selfcal_phase`](@ref), take a placed posterior inside `@jit` and
give the same results as for `post`, in the order of its tables. [`tohost`](@ref)`(x, post)`
copies a result to the host.

`post` must be on the host: an array already on a device throws, since placing it again
would first hold it whole on one device.
"""
ComradeBase.todevice(post::VLBIPosterior, layout::ShardLayout) = _shardposterior(post, layout)
ComradeBase.todevice(post::VLBIPosterior, sharding::Reactant.Sharding.AbstractSharding) = _shardposterior(post, sharding)

function _shardposterior(post::VLBIPosterior, p)
    _ondevice(post) && throw(
        ArgumentError("the posterior holds arrays already on a device; place the posterior built on the host")
    )
    sky = _placesky(post.skymodel, p)
    pts = _points(post.skymodel, sky)
    return Accessors.setproperties(
        post, (;
            skymodel = sky,
            instrumentmodel = _placeinstrument(post.instrumentmodel, pts),
            lklhds = _placelikelihoods(post.lklhds, post.data, pts, p),
            lklhdsimg = _replicate(post.lklhdsimg, p),
            placement = p,
        )
    )
end

"""
    todevice(x::AbstractArray, tpost::Comrade.TransformedVLBIPosterior)
    todevice(θ::NamedTuple, post::AbstractVLBIPosterior)

Return parameters placed for a posterior placed by `todevice(post, layout)` or
`todevice(post, sharding)`, or for its transform such as `asflat` or `ascube`: `x`, a point
of the transformed space, or `θ`, the model parameters, both in host layout, as returned by
`prior_sample`, `inverse` or `transform` on the host. For a posterior on the host, which
Reactant compiles with its arrays as constants, they go to the default device.

The placed parameters have the device layout of the posterior, which may differ from the
host layout: [`tohost`](@ref) returns them, or a gradient of `tpost`'s log density, to the
host layout. Inside compiled code, read model parameters with `transform(tpost, x)` rather
than by index.
"""
function ComradeBase.todevice(x::AbstractArray, tpost::Comrade.TransformedVLBIPosterior)
    length(x) == dimension(tpost) || throw(
        DimensionMismatch("the posterior has $(dimension(tpost)) dimensions, got an array of length $(length(x))")
    )
    return _placeparams(x, tpost.lpost.placement)
end
ComradeBase.todevice(θ::NamedTuple, tpost::Comrade.TransformedVLBIPosterior) = todevice(θ, tpost.lpost)
ComradeBase.todevice(θ::NamedTuple, post::VLBIPosterior) = _placeparams(θ, post.placement)
ComradeBase.todevice(::AbstractArray, ::VLBIPosterior) = throw(
    ArgumentError("an array of parameters belongs to a transformed posterior, such as `asflat(post)`; place model parameters as a NamedTuple")
)

"""
    tohost(x, post::AbstractVLBIPosterior)

Return `x` as host arrays in host layout: parameters placed by `todevice(x, post)`, a gradient
of `post`'s log density, or a result of a function of `post`, such as the visibilities of
[`forward_model`](@ref) or the tables of [`residuals`](@ref).
"""
ComradeBase.tohost(x, ::Comrade.AbstractVLBIPosterior) = Adapt.adapt(_Host(), x)

_placeparams(x, ::Nothing) = Reactant.to_rarray(x)
_placeparams(x, p) = _replicate(x, p)

struct _Host end
Adapt.adapt_storage(::_Host, x::Reactant.AbstractConcreteArray) = Array(x)
Adapt.adapt_storage(::_Host, x::Reactant.AbstractConcreteNumber) = Reactant.to_number(x)
Adapt.adapt_structure(to::_Host, t::ObsTable) = Accessors.setproperties(t, (; measurement = Adapt.adapt(to, measurement(t))))

# Whether `x` holds an array or number on a device.
_ondevice(x) = _ondevice(x, IdDict{Any, Nothing}())
function _ondevice(x, seen)
    x isa Union{Reactant.AbstractConcreteArray, Reactant.AbstractConcreteNumber} && return true
    T = typeof(x)
    (isbitstype(T) || x isa Union{Module, Type, Symbol, AbstractString}) && return false
    haskey(seen, x) && return false
    seen[x] = nothing
    if x isa AbstractArray
        isbitstype(eltype(x)) && return false
        return any(i -> isassigned(x, i) && _ondevice(x[i], seen), eachindex(x))
    end
    return any(i -> isdefined(x, i) && _ondevice(getfield(x, i), seen), 1:fieldcount(T))
end

_replicate(x, p) = todevice(x, ComradeBase.replicated(p))

# Where the per-value arrays of one table go: `host` is the table's domain of records and
# channels, `to` the placed visibility domain of its sky.
struct _Points{H, T}
    host::H
    to::T
end

# The per-value map `m` over `p.host`, on the devices; padding records hold `pad`.
_pervalue(m::IntensityMap, p::_Points, pad) = todevice(m, p.to; pad)

## Sky

_placesky(m::Comrade.ObservedSkyModel, p) = _placesky(m, p, _placedual(m.grid, p))
_placesky(m::Comrade.ObservedSkyModel, p, grid) =
    Comrade.ObservedSkyModel(_replicate(m.f, p), grid, _replicate(m.metadata, p))

# The precomputed image and visibilities of a fixed model follow its image and visibility points.
function _placesky(m::Comrade.ObservedSkyModel{<:Comrade.FixedSkyModel}, p, grid)
    pts = _points(m, Comrade.ObservedSkyModel(m.f, grid, m.metadata))
    vis = _pervalue(m.metadata.vis, pts, zero(eltype(m.metadata.vis)))
    img = todevice(m.metadata.img, ComradeBase.imgdomain(grid))
    return Comrade.ObservedSkyModel(_replicate(m.f, p), grid, (; model = _replicate(m.metadata.model, p), img, vis))
end

_placesky(m::Comrade.FieldSkies, p) = Comrade.FieldSkies(map(Base.Fix2(_placesky, p), m.fields))
_placesky(m::Comrade.TableSkies, p) = Comrade.TableSkies(map(Base.Fix2(_placesky, p), m.tables))

# The components add their visibilities, so they share points: those of the component whose
# image has the most dims `p` splits (the first of a tie), which the others' images must agree
# with.
function _placesky(m::Comrade.MultiSkyModel, p)
    names = keys(m.skymodels)
    nsplit(sm) = count(k -> !isempty(ComradeBase.meshaxes(p, k)), keys(ComradeBase.imgdomain(sm.grid)))
    lead = names[last(findmax(nsplit, values(m.skymodels)))]
    placed = _placesky(m.skymodels[lead], p)
    vis = ComradeBase.visdomain(placed.grid)
    skies = map(names, values(m.skymodels)) do k, sm
        k === lead && return placed
        return _placesky(sm, p, _placedual(sm.grid, p, vis))
    end
    return Comrade.MultiSkyModel(NamedTuple{names}(skies))
end

_devicealg(alg::VLBISkyModels.ReactantNUFFTAlg, T) = alg
_devicealg(alg::Comrade.AnalyticAlg, T) = alg
_devicealg(alg, T) = VLBISkyModels.ReactantNUFFTAlg(T)

function _placedual(g::VLBISkyModels.FourierDualDomain, p)
    img = ComradeBase.imgdomain(g)
    alg = _devicealg(VLBISkyModels.algorithm(g), eltype(img))
    return todevice(VLBISkyModels.FourierDualDomain(img, ComradeBase.visdomain(g), alg), p)
end

# The dual domain of `g` on the placed visibility points `vis` of another component.
function _placedual(g::VLBISkyModels.FourierDualDomain, p, vis::StructuredDomain)
    img = ComradeBase.imgdomain(g)
    host = DD.rebuild(vis; coords = map(_tohost, ComradeBase.coords(vis)))
    alg = _devicealg(VLBISkyModels.algorithm(g), eltype(img))
    return todevice(VLBISkyModels.FourierDualDomain(img, host, alg), p)
end

_tohost(c::Reactant.AbstractConcreteArray) = Array(c)
_tohost(c) = c

# The points of each field, from its host and placed sky models.
_points(host::Comrade.ObservedSkyModel, placed::Comrade.ObservedSkyModel) =
    _Points(ComradeBase.visdomain(host.grid), ComradeBase.visdomain(placed.grid))
_points(host::Comrade.FieldSkies, placed::Comrade.FieldSkies) = map(_points, host.fields, placed.fields)
_points(host::Comrade.TableSkies, placed::Comrade.TableSkies) = map(_points, host.tables, placed.tables)
_points(host::Comrade.MultiSkyModel, placed::Comrade.MultiSkyModel) = _points(first(host.skymodels), first(placed.skymodels))

## Instrument

_placeinstrument(J, pts) = todevice(J, _targets(pts))
_targets(pts::_Points) = pts.to
_targets(pts::NamedTuple) = map(_targets, pts)

## Likelihoods

_placelikelihoods(ls::NamedTuple, data::NamedTuple, pts::NamedTuple, p) = map((l, d, q) -> _placelikelihoods(l, d, q, p), ls, data, pts)
_placelikelihoods(ls::Tuple, data::Tuple, pts, p) = map((l, d) -> _placelikelihood(l, d, pts, p), ls, data)

function _placelikelihood(l::Comrade.ConditionedLikelihood, t::VisTable, pts, p)
    meas, w = measurement(t), weight(t)
    kernel = Accessors.setproperties(l.kernel, (; w = Comrade._dense(_pervalue(w, pts, zero(eltype(w))))))
    return Comrade.ConditionedLikelihood(kernel, Comrade._dense(_pervalue(meas, pts, zero(eltype(meas)))))
end

# Closures by blocks of their covariance, the closures of one time stamp and channel, laid out
# in the partitions `(PT, PF)` of the model visibilities they read. In each partition, the
# `i`-th closure of block `k` sums `vals[l, i, k]` times the closure value of the visibility at
# record `rec[l, i, k]` and channel `chan[k]`, and `W[:, :, k]` whitens the block, `W Σ Wᵀ = I`.
# Padding has zero coefficients and zero rows and columns of `W`, and reads a visibility of a
# closure of its partition so that its log amplitude stays finite; in a partition without
# closures it reads the first value.
struct _BlockClosures{K, I, C, V, M, L}
    product::K
    rec::I
    chan::C
    vals::V
    W::M
    L::L
end

struct _ClosureMean{B, C}
    blocks::B
    μ::C
end

function (b::_BlockClosures)(vis)
    product = b.product
    μ = ComradeBase.perpartition(baseimage(vis), b.rec, b.chan, b.vals) do v, rec, chan, vals
        x = Comrade._closurevalue.(Ref(product), vec(v)[rec .+ size(v, 1) .* (reshape(chan, 1, 1, :) .- 1)])
        return dropdims(sum(vals .* x; dims = 1); dims = 1)
    end
    return _ClosureMean(b, μ)
end

function DensityInterface.logdensityof(d::_ClosureMean, y)
    r = _closureresidual(d.blocks.product, y, d.μ)
    z = sum(d.blocks.W .* reshape(r, 1, size(r)...); dims = 2)
    return d.blocks.L - sum(abs2, z) / 2
end

_closureresidual(::Comrade.ClosurePhases, y, μ) = cis.(y) .- cis.(μ)
_closureresidual(::Comrade.LogClosureAmplitudes, y, μ) = y .- μ

function _placelikelihood(l::Comrade.ConditionedLikelihood, ct::Comrade.ClosureTable, pts, p)
    keep = Comrade._measuredvalues(getfield(ct, :vis))
    placed = ComradeBase.placedindex(DD.dims(pts.host), pts.to)[keep]
    vp = ComradeBase.placement(ComradeBase.executor(pts.to))
    rec, chan, vals, W, y = map(_closureblocks(ct, placed, size(pts.to)[3:4])) do x
        todevice(x, ComradeBase.arraysharding((ntuple(Returns(:block), ndims(x) - 2)..., :PT, :PF), vp))
    end
    return Comrade.ConditionedLikelihood(_BlockClosures(ct.product, rec, chan, vals, W, l.kernel.L), y)
end

# The padded arrays of `_BlockClosures` and the measured closures by block, for the closure
# table `ct` whose `j`-th visibility is at index `placed[j]`, `(Rec, Fr, PT, PF)`, of the
# model visibilities in `nparts` partitions.
function _closureblocks(ct::Comrade.ClosureTable, placed, nparts)
    D, Σ = getfield(ct, :design), getfield(ct, :covariance)
    d = Comrade.domain(ct)
    stamp = collect(zip(d.Ti, d.Fr))
    blocks = [findall(==(s), stamp) for s in unique(stamp)]
    sum(r -> nnz(Σ[r, r]), blocks) == nnz(Σ) ||
        error("the closure covariance is not block diagonal over time stamps and channels")
    Dt = sparse(D')
    T = float(eltype(D))
    # The channel and partition of a block, from its first visibility.
    home = map(blocks) do rows
        I = placed[rowvals(Dt)[first(nzrange(Dt, first(rows)))]]
        (I[2], I[3], I[4])
    end
    count = zeros(Int, nparts)
    slot = map(((_, t, f),) -> count[t, f] += 1, home)
    nl = maximum(r -> length(nzrange(Dt, r)), axes(Dt, 2))
    nc = maximum(length, blocks)
    nb = maximum(count)
    rec = ones(Int, nl, nc, nb, nparts...)
    chan = ones(Int, nb, nparts...)
    vals = zeros(T, nl, nc, nb, nparts...)
    W = zeros(T, nc, nc, nb, nparts...)
    y = zeros(T, nc, nb, nparts...)
    x = Vector(baseimage(measurement(ct)))
    for (rows, (c, t, f), k) in zip(blocks, home, slot)
        chan[k, t, f] = c
        rec[:, :, k, t, f] .= placed[rowvals(Dt)[first(nzrange(Dt, first(rows)))]][1]
        for (i, r) in pairs(rows), (l, q) in pairs(nzrange(Dt, r))
            I = placed[rowvals(Dt)[q]]
            (I[2], I[3], I[4]) == (c, t, f) ||
                error("the closures of one time stamp and channel read visibilities of several partitions or channels")
            rec[l, i, k, t, f] = I[1]
            vals[l, i, k, t, f] = nonzeros(Dt)[q]
        end
        n = length(rows)
        W[1:n, 1:n, k, t, f] = inv(cholesky(Symmetric(Matrix(Σ[rows, rows]))).L)
        y[1:n, k, t, f] = x[rows]
    end
    for I in CartesianIndices(count), k in (count[I] + 1):nb
        count[I] == 0 && continue
        rec[:, :, k, I] .= rec[1, 1, 1, I]
        chan[k, I] = chan[1, I]
    end
    return rec, chan, vals, W, y
end

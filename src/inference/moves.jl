# Metropolis–Hastings moves in the base latent coordinates of a posterior (flat or
# StdNormal), the parameter view they read and write through, and checks of their
# correctness.

export CoordinateView, AbstractMove, NormalStep, SignStep, ComponentwiseNormalStep, SymmetricDiscreteStep,
    CompensatedMove, check_move, @optic

"""
    CoordinateView(post::VLBIPosterior, space = nothing)

The parameters of `post` in a latent space: the flat space of [`asflat`](@ref)
(`space = nothing`) or `ProbabilityTransports.StdNormal()`. A parameter is named by an optic
of field names, such as `@optic _.sky.σa` or `@optic _.instrument.lg`, and is read and written
with [`coords`](@ref), [`value`](@ref) and [`latent`](@ref). `view.tbase` is the transformed
posterior.

    CoordinateView(tpost::TransformedVLBIPosterior)

The view over the transformed posterior `tpost`, in the space it samples.
"""
struct CoordinateView{T, N}
    tbase::T
    root::N
end

CoordinateView(tpost::TransformedVLBIPosterior) = CoordinateView(tpost, PT.transport_node(tpost.transform))

function CoordinateView(post::VLBIPosterior, space = nothing)
    space isa Union{Nothing, PT.StdNormal} || throw(
        ArgumentError("moves act in the flat or StdNormal latent space, not $(typeof(space))")
    )
    tbase = isnothing(space) ? asflat(post) : transport_to(post, space)
    return CoordinateView(tbase, PT.transport_node(tbase.transform))
end

space(view::CoordinateView) = _node_space(view.root)
_node_space(root) = root isa PT.AbstractTransport ? PT.space(root) : nothing
_space_name(::Nothing) = "flat"
_space_name(s) = string(nameof(typeof(s)))

Base.show(io::IO, v::CoordinateView) =
    print(io, "CoordinateView($(_space_name(space(v))), dimension $(dimension(v.tbase)))")

_children(t::TV.TransformTuple) = getfield(t, :inner)
_children(t::PT.TupleTransport) = getfield(t, :transports)
_children(t) = nothing
_node_dimension(t::PT.AbstractTransport) = PT.dimension(t)
_node_dimension(t) = TV.dimension(t)

# The field names the optic `o` reads, outermost first: `(:instrument, :lg)` for
# `@optic _.instrument.lg`.
fieldpath(::PropertyLens{K}) where {K} = (K,)
fieldpath(o::ComposedFunction) = (fieldpath(o.inner)..., fieldpath(o.outer)...)
fieldpath(o) = throw(
    ArgumentError("a parameter is named by an optic of field names, such as `@optic _.instrument.lg`; got $(repr(o))")
)

_opticstring(path) = join(("_", path...), ".")

# The transform node of the parameter `o` and the latent coordinates it consumes.
function locate(view::CoordinateView, o)
    path = fieldpath(o)
    return _locate_node(view.root, path, 0, path)
end

function _locate_node(t, path::Tuple, offset::Int, full::Tuple)
    isempty(path) && return t, (offset + 1):(offset + _node_dimension(t))
    at = _opticstring(full[1:(length(full) - length(path))])
    children = _children(t)
    isnothing(children) && throw(
        ArgumentError("no parameter $(_opticstring(full)): $at is a $(nameof(typeof(t))) leaf")
    )
    for k in keys(children)
        k == first(path) && return _locate_node(children[k], Base.tail(path), offset, full)
        offset += _node_dimension(children[k])
    end
    throw(ArgumentError("no parameter $(first(path)) in $at; found $(collect(keys(children)))"))
end

"""
    node(view::CoordinateView, o) -> transform node

The transform node of the parameter named by the optic `o`.
"""
node(view::CoordinateView, o) = first(locate(view, o))

"""
    coords(view::CoordinateView, o) -> UnitRange

The latent coordinates of the parameter named by the optic `o`.
"""
coords(view::CoordinateView, o) = last(locate(view, o))

_block_value(t::PT.AbstractTransport, y) = PT.latent_pfwd(t, y)
_block_value(t::TV.ScalarTransform, y) = TV.transform(t, _rget(y, firstindex(y)))
_block_value(t, y) = TV.transform(t, y)
_block_latent(t::PT.AbstractTransport, v) = PT.latent_pback(t, v)
_block_latent(t, v) = TV.inverse(t, v)

"""
    value(view::CoordinateView, x, o)

The value at the latent point `x` of the parameter named by the optic `o`.
"""
function value(view::CoordinateView, x, o)
    t, r = locate(view, o)
    return _block_value(t, x[r])
end

"""
    latent(view::CoordinateView, o, v) -> Vector

The latent coordinates that give the parameter named by the optic `o` the value `v`.
"""
latent(view::CoordinateView, o, v) = _latent_vector(_block_latent(node(view, o), v))

_latent_vector(y::Number) = [y]
_latent_vector(y) = vec(y)

# `latent` of the block node `t`, allocated like `x` so a traced `x` gives a traced block.
_block_latent_like(t::PT.AbstractTransport, v, x) = PT.latent_pback!(similar(x, PT.dimension(t)), t, v)
_block_latent_like(t, v, x) = TV.inverse!(similar(x, TV.dimension(t)), t, v)
_block_latent_like(t::TV.ScalarTransform, v, x) = _block_latent(t, v)
_block_latent_like(::TV.ArrayTransformation{TV.Identity}, v, x) = vec(v)

# --- the move protocol ------------------------------------------------------------------

"""
    AbstractMove

Supertype of Metropolis–Hastings moves on the latent point of a posterior. A move names the
parameters it changes and reads ([`updates`](@ref), [`reads`](@ref)) and implements
[`propose`](@ref) on their [`Block`](@ref)s, [`step_distribution`](@ref) and
[`move_name`](@ref); it may implement [`likelihood_invariant`](@ref), [`step_label`](@ref),
[`component_label`](@ref) and [`traceable`](@ref).

Proposing with the reverse step from the proposal must return to the start with the opposite
log-determinant. [`check_move`](@ref) tests a move.
"""
abstract type AbstractMove end

"""
    NormalStep()

A scalar step `u ~ N(0, τ²)`, where `τ` is the move's step scale. The reverse step is `−u`.
"""
struct NormalStep end

"""
    SignStep()

A step `s = ±1`, each sign with probability 1/2, for moves between discrete states. It has
no step scale, so [`adapt_scales!`](@ref) leaves the scales of such a move unchanged. The
reverse step is `−s`.
"""
struct SignStep end

"""
    ComponentwiseNormalStep(n)

A vector step of `n` components, `uᵢ ~ N(0, τᵢ²)`, each with its own step scale. The reverse
step is `−u`. Each component is accepted or rejected on its own, so the move must implement
[`component_coords`](@ref), the components must change disjoint coordinates, and component
`i` of the proposal must depend only on `uᵢ` and the coordinates of component `i`.
[`propose`](@ref) returns one log-determinant per component.
"""
struct ComponentwiseNormalStep
    n::Int
    function ComponentwiseNormalStep(n)
        n > 0 || throw(ArgumentError("a componentwise move needs at least one component, got $n"))
        return new(n)
    end
end

"""
    SymmetricDiscreteStep(draw, reverse)

A step drawn by `draw(rng)`. `reverse(step)` is the reverse step, which `draw` must return
with the same probability as `step`.
"""
struct SymmetricDiscreteStep{D, R}
    draw::D
    reverse::R
end

"""
    propose(move, blocks, read, step) -> (new, logdet)

The proposal of `move` with the step `step`. `blocks` and `read` are tuples of the
[`Block`](@ref)s of [`updates`](@ref)`(move)` and [`reads`](@ref)`(move)`, in their order, at
the current point. Returns `new`, a tuple of the new latent coordinates of each updated block
(see [`latent`](@ref)), and `logdet = log|det ∂x′/∂x|` (one per component for a
[`ComponentwiseNormalStep`](@ref)). A move stores any other data it needs in its fields.
"""
function propose end

"""
    step_distribution(move)

The step distribution of `move`: a [`NormalStep`](@ref), [`SignStep`](@ref),
[`ComponentwiseNormalStep`](@ref) or [`SymmetricDiscreteStep`](@ref).
"""
function step_distribution end

"""
    move_name(move) -> String

The name of `move` in logs and statistics (default: the name of its type).
"""
move_name(m::AbstractMove) = string(nameof(typeof(m)))

"""
    likelihood_invariant(move) -> Bool

Whether `move` leaves the likelihood unchanged (default `false`). [`MoveSet`](@ref) accepts
such a move from the change in the prior alone, without evaluating the likelihood, then
checks that the likelihood did not change.
"""
likelihood_invariant(::AbstractMove) = false

"""
    updates(move) -> Tuple of optics

The parameters whose latent coordinates `move` changes, as optics such as `@optic _.sky.σa`.
[`propose`](@ref) receives their [`Block`](@ref)s in this order and returns their new latent
coordinates. The default is the fields of `move` that are optics. The parameters must not
share latent coordinates.
"""
updates(m) = _optics(Tuple(ConstructionBase.getfields(m)))

"""
    reads(move) -> Tuple of optics

The parameters [`propose`](@ref) reads without changing them (default `()`).
"""
reads(m) = ()

_isoptic(::PropertyLens) = true
_isoptic(o::ComposedFunction) = _isoptic(o.inner) && _isoptic(o.outer)
_isoptic(_) = false

_optics(::Tuple{}) = ()
_optics(t::Tuple) = _isoptic(first(t)) ? (first(t), _optics(Base.tail(t))...) : _optics(Base.tail(t))

"""
    Block(latent, node)

The latent coordinates `latent` of one parameter and the transform node that maps them to
its value, as [`propose`](@ref) receives them. [`value`](@ref)`(b)` is the parameter's value,
`value(b, y)` its value at the latent coordinates `y`, `latent(b)` the coordinates, and
`latent(b, v)` the coordinates that give it the value `v`.
"""
struct Block{Y, N}
    latent::Y
    node::N
end

value(b::Block) = _block_value(b.node, b.latent)
value(b::Block, y) = _block_value(b.node, y)
latent(b::Block) = b.latent
latent(b::Block, v) = _latent_vector(_block_latent_like(b.node, v, b.latent))

# The field path of the prior term holding the parameter at `path`: the path through the
# prior's named product components, stopping at the first component that is not one.
_term_path(d::PT.NamedDist, path::Tuple) =
    isempty(path) ? () : (first(path), _term_path(getproperty(d, first(path)), Base.tail(path))...)
_term_path(d, path::Tuple) = ()

_prior(view::CoordinateView) = getfield(view.tbase.transform, :start)

_dist_at(d, path::Tuple) = isempty(path) ? d : _dist_at(getproperty(d, first(path)), Base.tail(path))

"""
    MoveBlocks(view::CoordinateView, move)

Where the parameters of `move` lie in the latent points of the posterior `view` covers: the
transform node and latent coordinates of each of [`updates`](@ref)`(move)` and
[`reads`](@ref)`(move)`, and the prior terms holding the updated parameters, over which
[`mh_step`](@ref) sums the change in the prior. For a [`StackedMove`](@ref), those of its
members.

Throws if `move` updates no parameter or if two updated parameters share latent coordinates.
"""
struct MoveBlocks{U <: Tuple, R <: Tuple, T <: Tuple}
    updates::U
    reads::R
    terms::T
end

function MoveBlocks(view::CoordinateView, move)
    os = updates(move)
    isempty(os) && throw(
        ArgumentError(
            "move $(move_name(move)) updates no parameter; give it optic fields or define " *
                "Comrade.updates for it"
        )
    )
    up = map(o -> locate(view, o), os)
    for i in eachindex(up), j in (i + 1):length(up)
        isempty(intersect(last(up[i]), last(up[j]))) || throw(
            ArgumentError(
                "move $(move_name(move)) updates $(repr(os[i])) and $(repr(os[j])), which " *
                    "share latent coordinates"
            )
        )
    end
    return MoveBlocks(up, map(o -> locate(view, o), reads(move)), prior_terms(space(view), view, os, up))
end

# The prior terms of the updated parameters `os` at `up`, as `(coordinates, density)`: in
# the StdNormal space each block is its own term under `log N(x; 0, I)`.
prior_terms(sp::PT.StdNormal, view, os, up) = map(b -> (last(b), sp), up)
function prior_terms(::Nothing, view, os, up)
    prior = _prior(view)
    paths = Tuple(unique(map(o -> _term_path(prior, fieldpath(o)), os)))
    return map(paths) do path
        t, r = _locate_node(view.root, path, 0, path)
        return r, PT.TransportedDistribution(t, _dist_at(prior, path), nothing)
    end
end

term_change(d::PT.TransportedDistribution, y, y′) = PT.logpdf_pfwd(d, y′) - PT.logpdf_pfwd(d, y)
term_change(::PT.StdNormal, y, y′) = -sum((y′ .- y) .* (y′ .+ y)) / 2

"""
    prior_change(blocks::MoveBlocks, x, x′)

The change in the prior log density of the latent point from `x` to `x′`, which differ only
in the updated parameters of `blocks`.
"""
prior_change(b::MoveBlocks, x, x′) = sum(((r, d),) -> term_change(d, x[r], x′[r]), b.terms)

"""
    propose_point(move, blocks::MoveBlocks, x, u) -> (x′, logdet)

The proposal of `move` from the latent point `x` with the step `u`: [`propose`](@ref) on the
blocks of `x` that `blocks` locates, with its new blocks written into a copy of `x`.
"""
function propose_point(move, b::MoveBlocks, x, u)
    block((t, r)) = Block(x[r], t)
    new, logdet = propose(move, map(block, b.updates), map(block, b.reads), u)
    length(new) == length(b.updates) || throw(
        ArgumentError(
            "move $(move_name(move)) returned $(length(new)) blocks for its " *
                "$(length(b.updates)) updated parameters"
        )
    )
    x′ = copy(x)
    foreach(((_, r), y) -> x′[r] = y, b.updates, new)
    return x′, logdet
end

"""
    traceable(move) -> Bool

Whether [`propose`](@ref) for `move` compiles with Reactant (default `false`). On a device
position, [`MoveSet`](@ref) runs such a proposal on the device, with a view over the device
posterior. A traceable move has a [`NormalStep`](@ref).
"""
traceable(::AbstractMove) = false

"""
    component_coords(move) -> Vector{Vector{Int}}

The latent coordinates each component of a [`ComponentwiseNormalStep`](@ref) move changes.
"""
function component_coords end

"""
    component_label(move, i)

The name of component `i` of a [`ComponentwiseNormalStep`](@ref) move in its statistics
(default `i`).
"""
component_label(::AbstractMove, i) = i

"""
    step_label(move, step)

A key under which [`move_summary`](@ref) counts the proposals and acceptances of `step`, or
`nothing` (default) to count only the move's totals.
"""
step_label(::AbstractMove, step) = nothing

function _step_distribution(m::AbstractMove)
    d = step_distribution(m)
    d isa Union{NormalStep, SignStep, ComponentwiseNormalStep, SymmetricDiscreteStep} || throw(
        ArgumentError(
            "the step distribution of move $(move_name(m)) is a $(typeof(d)), not a " *
                "NormalStep, SignStep, ComponentwiseNormalStep or SymmetricDiscreteStep"
        )
    )
    return d
end

_draw_step(::NormalStep, rng, τ) = τ * randn(rng)
_draw_step(d::ComponentwiseNormalStep, rng, τ) = τ .* randn(rng, d.n)
_draw_step(d::SymmetricDiscreteStep, rng, τ) = d.draw(rng)
_draw_step(::SignStep, rng, τ) = rand(rng, (-1.0, 1.0))

_reverse_step(::Union{NormalStep, SignStep, ComponentwiseNormalStep}, u) = -u
_reverse_step(d::SymmetricDiscreteStep, step) = d.reverse(step)

_rget(x, i) = ComradeBase.rgetindex(x, i)

# A copy of `x` with coordinate `i` replaced by `v`.
function _with_coordinate(x, i, v)
    x′ = copy(x)
    ComradeBase.rsetindex!(x′, v, i)
    return x′
end

"""
    CompensatedMove(name, view, shift, block, compensate; index = 1,
                    logdet = (vb, old, new, read) -> 0.0, likelihood_invariant = false,
                    traceable = false, reads = ())

A [`NormalStep`](@ref) move that adds the step to the `index`-th latent coordinate of the
parameter `shift`, and sets the parameter `block` to `compensate(vb, old, new, read)`. Here
`vb` is the value of `block` before the move, `old` and `new` are the [`Block`](@ref)s of
`shift` before and after the step, and `read` holds the blocks of the parameters `reads`.
`compensate` keeps fixed something the likelihood depends on, such as a product of
parameters. `shift`, `block` and the entries of `reads` are optics, such as `@optic _.sky.f1`.

  - `logdet(vb, old, new, read)`: `log|det ∂x′/∂x|` of the whole move.
  - `likelihood_invariant`: see [`likelihood_invariant`](@ref).
  - `traceable`: see [`traceable`](@ref).

Throws if `shift` or `block` is not in `view`, if `index` is outside `shift`, or if `shift`
and `block` share latent coordinates.
"""
struct CompensatedMove{S, I, B, C, L, R <: Tuple} <: AbstractMove
    name::String
    shift::S
    index::I
    block::B
    compensate::C
    logdet::L
    likelihood_invariant::Bool
    traceable::Bool
    reads::R
end

function CompensatedMove(
        name::AbstractString, view::CoordinateView, shift, block, compensate;
        index::Integer = 1, logdet = (vb, old, new, read) -> 0.0, likelihood_invariant::Bool = false,
        traceable::Bool = false, reads::Tuple = ()
    )
    n = length(coords(view, shift))
    1 <= index <= n || throw(
        ArgumentError("index $index is outside the $n latent coordinates of $(repr(shift))")
    )
    m = CompensatedMove(String(name), shift, Int(index), block, compensate, logdet, likelihood_invariant, traceable, reads)
    MoveBlocks(view, m)
    return m
end

step_distribution(::CompensatedMove) = NormalStep()
move_name(m::CompensatedMove) = m.name
likelihood_invariant(m::CompensatedMove) = m.likelihood_invariant
traceable(m::CompensatedMove) = m.traceable
updates(m::CompensatedMove) = (m.shift, m.block)
reads(m::CompensatedMove) = m.reads

function propose(m::CompensatedMove, (old, b), read, u)
    y = latent(old)
    new = Block(_with_coordinate(y, m.index, _rget(y, m.index) + u), old.node)
    vb = value(b)
    return (latent(new), latent(b, m.compensate(vb, old, new, read))), m.logdet(vb, old, new, read)
end

# --- checks -----------------------------------------------------------------------------

# Two-sample Kolmogorov–Smirnov statistic.
function _ks_statistic(a::AbstractVector, b::AbstractVector)
    sa, sb = sort(a), sort(b)
    d = 0.0
    for v in vcat(sa, sb)
        fa = searchsortedlast(sa, v) / length(sa)
        fb = searchsortedlast(sb, v) / length(sb)
        d = max(d, abs(fa - fb))
    end
    return d
end

# Throws unless the components of a componentwise move are independent at `x`: disjoint
# coordinates, nothing changed outside them, and component `i` of `step` alone changing only
# component `i`'s coordinates, as in the full step and with the same log-determinant.
function _check_components(move::AbstractMove, blocks::MoveBlocks, x, step; rtol::Real = 1.0e-8)
    name = move_name(move)
    cs = component_coords(move)
    length(cs) == length(step) ||
        error("move $name has $(length(cs)) components but a step of length $(length(step))")
    every = reduce(vcat, cs; init = Int[])
    allunique(every) || error("the components of move $name share latent coordinates")
    x′, ld = propose_point(move, blocks, x, step)
    tol = rtol * (maximum(abs, x; init = 0.0) + 1)
    outside = setdiff(eachindex(x), every)
    maximum(abs, x′[outside] .- x[outside]; init = 0.0) <= tol ||
        error("move $name changes latent coordinates outside its components")
    for i in eachindex(cs)
        u = zero(step)
        u[i] = step[i]
        xi, ldi = propose_point(move, blocks, x, u)
        rest = setdiff(every, cs[i])
        (
            maximum(abs, xi[cs[i]] .- x′[cs[i]]; init = 0.0) <= tol &&
                maximum(abs, xi[rest] .- x[rest]; init = 0.0) <= tol &&
                isapprox(ldi[i], ld[i]; atol = rtol * (abs(ld[i]) + 1))
        ) || error(
            "component $(component_label(move, i)) of move $name depends on the other " *
                "components' steps or changes their coordinates"
        )
    end
    return nothing
end

# Up to `n` entries of `c`, evenly spaced.
_spread(c, n) = c[unique(round.(Int, range(1, length(c), length = min(n, length(c)))))]

# The critical value of `m` two-sample KS statistics of samples of size `n` at total level
# `alpha` (Bonferroni).
_ks_critical(alpha, m, n) = sqrt(-log(alpha / m / 2) / 2) * sqrt(2 / n)

_logprior_latent(tbase, post, x) =
    logdensityof(tbase, x) - loglikelihood(post, transform(tbase, x))

# The coordinates changed by the first of up to 100 steps of `move` (from the points of `xs`
# in turn) that changes its point, and the unit direction of the change.
function _first_change(move, blocks::MoveBlocks, d, xs, rng, τ)
    for i in 1:100
        x = xs[mod1(i, length(xs))]
        step = _draw_step(d, rng, τ)
        x′, _ = propose_point(move, blocks, x, step)
        changed = findall(x′ .!= x)
        isempty(changed) || return changed, normalize(x′ .- x)
    end
    error("100 steps of move $(move_name(move)) left the point unchanged")
end

"""
    check_move(move, post, θs; space = nothing, rng = Random.default_rng(), τ = 0.1,
               rtol = 1e-8, h = 1e-6, logdet_atol = 1e-5, nprior = 0, nsteps = 5,
               ncoords = 5, ks_alpha = 1e-3, ngeweke = 0, geweke_steps = 10) -> NamedTuple

Test `move` on `post` in the latent space `space`, at each parameter point in `θs`, with steps
at scale `τ`. Throws an error naming the first failed check:

  - reversal: the reverse step from the proposal returns to the start, with the opposite
    log-determinant;
  - log-determinant: `logdet` matches a finite-difference Jacobian (step `h`);
  - invariance: if [`likelihood_invariant`](@ref)`(move)`, the log-likelihood is unchanged;
  - components: for a [`ComponentwiseNormalStep`](@ref) move, the components are independent:
    disjoint coordinates, and component `i` of the step changes only component `i`.

Two optional tests compare samples with two-sample Kolmogorov–Smirnov tests at level
`ks_alpha`, on up to `ncoords` of the coordinates the move changes:

  - `nprior > 0`: `nprior` prior draws each take `nsteps` steps of the move targeting the
    prior, and are compared with fresh prior draws.
  - `ngeweke > 0`: Geweke's (2004) joint-distribution test of the kernel [`MoveSet`](@ref)
    runs. Each of `ngeweke` replicates draws parameters from the prior and data from the model
    ([`simulate_observation`](@ref)), then alternates `geweke_steps` move steps with new data.
    The results are compared with fresh draws of parameters and data, also along the move's
    direction and on the log-likelihood. Data stored in the move is not rebuilt for the new
    data.

Returns the largest reversal error, log-determinant error and log-likelihood change; the KS
statistics `ks` and `geweke` with their critical values; and `geweke_accept`, the acceptance
rate in the Geweke test. A move that rarely moves passes the Geweke test untested, so check
that `geweke_accept` is not near zero.
"""
function check_move(
        move::AbstractMove, post::VLBIPosterior, θs; space = nothing,
        rng::AbstractRNG = Random.default_rng(), τ::Real = 0.1, rtol::Real = 1.0e-8,
        h::Real = 1.0e-6, logdet_atol::Real = 1.0e-5, nprior::Integer = 0, nsteps::Integer = 5,
        ncoords::Integer = 5, ks_alpha::Real = 1.0e-3, ngeweke::Integer = 0,
        geweke_steps::Integer = 10
    )
    d = _step_distribution(move)
    view = CoordinateView(post, space)
    blocks = MoveBlocks(view, move)
    name = move_name(move)
    tbase = view.tbase
    rev, lderr, dll = 0.0, 0.0, 0.0
    xs = [inverse(tbase, θ) for θ in θs]
    for x in xs
        step = _draw_step(d, rng, τ)
        x′, ld = propose_point(move, blocks, x, step)
        x″, ld′ = propose_point(move, blocks, x′, _reverse_step(d, step))
        e = maximum(abs, x″ .- x) / (maximum(abs, x) + 1)
        rev = max(rev, e)
        d isa ComponentwiseNormalStep && _check_components(move, blocks, x, step; rtol)
        ld, ld′ = sum(ld), sum(ld′)
        (e <= rtol && isapprox(ld′, -ld; atol = logdet_atol)) || error(
            "move $name is not reversed by its reverse step at step $step: |Δx| = $e, " *
                "logdet $ld then $ld′ (should sum to 0)"
        )
        T = findall(x′ .!= x)
        isempty(T) && error("move $name left the point unchanged at step $step")
        J = similar(x, length(T), length(T))
        for (c, j) in enumerate(T)
            xp, xm = copy(x), copy(x)
            xp[j] += h
            xm[j] -= h
            J[:, c] = (propose_point(move, blocks, xp, step)[1][T] .- propose_point(move, blocks, xm, step)[1][T]) ./ (2h)
        end
        ldfd = logabsdet(J)[1]
        lderr = max(lderr, abs(ldfd - ld))
        abs(ldfd - ld) <= logdet_atol * max(1, abs(ld)) || error(
            "move $name reports logdet = $ld, but the finite-difference Jacobian over its " *
                "$(length(T)) changed coordinates gives $ldfd"
        )
        likelihood_invariant(move) &&
            (dll = max(dll, _check_invariance(move, blocks, view, x; step, rtol)))
    end
    if nprior > 0 || ngeweke > 0
        changed, direction = _first_change(move, blocks, d, xs, rng, τ)
    end
    ks, crit = Float64[], NaN
    if nprior > 0
        idx = _spread(changed, ncoords)
        crit = _ks_critical(ks_alpha, length(idx), nprior)
        draw() = inverse(tbase, prior_sample(rng, post))
        moved = map(1:nprior) do _
            x = draw()
            ℓ = _logprior_latent(tbase, post, x)
            for _ in 1:nsteps
                x′, ld = propose_point(move, blocks, x, _draw_step(d, rng, τ))
                ℓ′ = _logprior_latent(tbase, post, x′)
                if log(rand(rng)) < ℓ′ - ℓ + sum(ld)
                    x, ℓ = x′, ℓ′
                end
            end
            x[idx]
        end
        fresh = [draw()[idx] for _ in 1:nprior]
        ks = [_ks_statistic(getindex.(moved, k), getindex.(fresh, k)) for k in eachindex(idx)]
        all(<=(crit), ks) || error(
            "move $name does not leave the prior invariant: KS statistics $(round.(ks; digits = 3)) " *
                "on coordinates $idx against a critical value $(round(crit; digits = 3))"
        )
    end
    gks, gcrit, gacc = Float64[], NaN, NaN
    if ngeweke > 0
        ms = MoveSet(post, (move,); space, initial_scale = τ)
        gks, gcrit, gacc = _check_geweke(
            ms, _spread(changed, ncoords), [direction], ngeweke, geweke_steps, ks_alpha, rng
        )
        gacc = only(gacc)
    end
    return (;
        reversal = rev, logdet = lderr, loglikelihood = dll, ks, ks_critical = crit,
        geweke = gks, geweke_critical = gcrit, geweke_accept = gacc,
    )
end

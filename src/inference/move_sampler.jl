# Moves as a ComradeSamplers sampler: `MoveSampler` and `MoveState`.

export MoveSampler, MoveState, move_table

"""
    MoveSampler(post::VLBIPosterior, moves; space = nothing, sweeps = 1, initial_scale = 0.1,
                target_accept = 0.45, keep_steps = false)

A sampler that runs Metropolis–Hastings sweeps of a list of
[`AbstractMove`](@ref)s and [`StackedMove`](@ref)s in the latent space `space` of `post`, on
any number of chains at once. Each entry of `moves` is a stack (a single move is a stack of one
member); a sweep steps each member once with [`mh_step`](@ref), in member order, and a step of
the sampler runs the sweeps of each entry in turn. A proposal with a NaN acceptance ratio is
rejected.

  - `sweeps`: the sweeps of each entry per step.
  - `initial_scale`: the starting step scale of every member of an entry with a
    [`NormalStep`](@ref); ignored for a [`SignStep`](@ref), whose entries may be `nothing`.
  - `target_accept`: the acceptance rate the step scales adapt toward in `step_warmup`.
  - `keep_steps`: also keep the `logα` and `accepted` of every step in the statistics.

`sweeps`, `initial_scale` and `target_accept` take one value for all entries or a vector with
one value per entry.

It implements the ComradeSamplers stepping interface. The sampler holds only this
configuration; a [`MoveState`](@ref) holds the chains and everything a step changes. With
`tpost` the transformed posterior the moves act on (its space must be `space`) and
`import ComradeSamplers`:

    θ, state = ComradeSamplers.step(rng, tpost, s; initial_params = Θ)
    θ, state = ComradeSamplers.step(rng, tpost, s, state)          # move
    θ, state = ComradeSamplers.step_warmup(rng, tpost, s, state)   # move, then adapt

The first call moves nothing. `Θ` and the returned `θ` are `d × K` matrices with one latent
point per column, one column per chain. `step_warmup` adapts each member's step scale toward
`target_accept` from its acceptance probability `min(1, exp(logα))` averaged over chains:
after sweep `j` of an entry with `n` sweeps, `log τ` moves by
`(α − target_accept) / (n·w + j)^0.6`, where `w` counts earlier `step_warmup` calls; the
scale is then kept within `[1e-8, 10]`. `ComradeSamplers.warmup_done` is always `true`: the
caller chooses how many `step_warmup` calls to make.

To use the moves between the steps of another sampler, hand its chains over with
`ComradeSamplers.setparams!!` and read them back with `ComradeSamplers.getparams`.
"""
struct MoveSampler{E <: Tuple, S}
    entries::E
    space::S
    keep_steps::Bool
end

_per_move(v, n, name) = fill(v, n)
function _per_move(v::AbstractVector, n, name)
    length(v) == n || throw(ArgumentError("$name has $(length(v)) entries for $n moves"))
    return collect(v)
end

_stacked(m::AbstractMove) = StackedMove((m,); name = move_name(m))
_stacked(s::StackedMove) = s
_stacked(m) = throw(ArgumentError("every move must be an AbstractMove or a StackedMove, got a $(typeof(m))"))

function MoveSampler(
        post::VLBIPosterior, moves; space = nothing, sweeps = 1, initial_scale = 0.1,
        target_accept = 0.45, keep_steps::Bool = false
    )
    stacks = map(_stacked, Tuple(moves))
    isempty(stacks) && throw(ArgumentError("MoveSampler needs at least one move"))
    names = map(move_name, stacks)
    allunique(names) || throw(ArgumentError("move names must be distinct, got $(collect(names))"))
    for s in stacks
        d = step_distribution(s)
        d isa Union{NormalStep, SignStep} || throw(
            ArgumentError(
                "the step distribution of move $(move_name(s)) is a $(typeof(d)), not a " *
                    "NormalStep or SignStep"
            )
        )
    end
    n = length(stacks)
    nsweeps = _per_move(sweeps, n, "sweeps")
    all(>=(0), nsweeps) && any(>(0), nsweeps) ||
        throw(ArgumentError("sweeps must be non-negative with at least one positive, got $nsweeps"))
    ta = _per_move(target_accept, n, "target_accept")
    all(a -> 0 < a < 1, ta) ||
        throw(ArgumentError("target_accept must lie in (0, 1), got $ta"))
    τ0 = _per_move(initial_scale, n, "initial_scale")
    view = CoordinateView(post, space)
    entries = map(stacks, Tuple(nsweeps), Tuple(τ0), Tuple(ta)) do s, nj, τj, aj
        if adapts_scale(step_distribution(s))
            (τj isa Real && τj > 0) || throw(
                ArgumentError("the initial_scale of move $(move_name(s)) must be positive, got $τj")
            )
        end
        scale = adapts_scale(step_distribution(s)) ? Float64(τj) : NaN
        return (;
            moves = s, blocks = MoveBlocks(view, s), sweeps = Int(nj), initial_scale = scale,
            target_accept = Float64(aj),
        )
    end
    (any(likelihood_invariant, stacks) && space isa PT.StdNormal) && _check_std_density(view)
    return MoveSampler(entries, Comrade.space(view), keep_steps)
end

"""
    MoveState

The state of a [`MoveSampler`](@ref): everything its steps change.

  - `θ`: the chains, a `d × K` matrix with one latent point per column.
  - `τ`: the step scales of the members of each entry, a tuple of vectors (`NaN` for a
    [`SignStep`](@ref)).
  - `adapted`: the number of `step_warmup` calls so far.
  - `stats`: the statistics of the last step, as `ComradeSamplers.getstats` returns them.

`ComradeSamplers.getparams(state)` returns `θ`, and `ComradeSamplers.setparams!!(tpost, state, Θ)`
returns the state with the chains `Θ`, which must have the size of `θ`.

`ComradeSamplers.getstats(state)` returns a `NamedTuple` with one entry per entry of the sampler,
keyed by its move name, each a `NamedTuple` of vectors over its members, summed over the
last step's sweeps and chains: `proposed`, `accepted` and `sum_accept_prob`, the sum of the
acceptance probabilities `min(1, exp(logα))`. With `keep_steps`, `per_step` also holds the
`logα` and `accepted` of every step, as arrays indexed by member, sweep and chain. The
statistics of the first `step` are zero. [`move_table`](@ref) formats them.

A step writes into the arrays of the state it is given and returns a state holding the same
arrays, so the old state must not be used afterward; on a device this lets the compiled step
reuse the input buffers. `getparams` and the transition a step returns are the state's `θ`.
The state holds plain arrays, so serializing it checkpoints the moves.
"""
struct MoveState{T, S, N, St}
    θ::T
    τ::S
    adapted::N
    stats::St
end

ComradeSamplers.getparams(state::MoveState) = state.θ
ComradeSamplers.getstats(state::MoveState) = state.stats

function ComradeSamplers.setparams!!(tpost, state::MoveState, Θ)
    size(Θ) == size(state.θ) || throw(
        DimensionMismatch("the chains have size $(size(Θ)); the move state holds $(size(state.θ))")
    )
    copyto!(state.θ, Θ)
    return state
end

# Throws unless the StdNormal log density of `view` is the log-likelihood plus
# `log N(x; 0, I)`, up to a constant.
function _check_std_density(view::CoordinateView; rtol::Real = 1.0e-8)
    tb = view.tbase
    rng = Random.Xoshiro(2)
    # The difference and the size of the log densities it is computed from.
    function d(x)
        lp, ll = logdensityof(tb, x), loglikelihood(tb.lpost, transform(tb, x))
        return lp - ll + sum(abs2, x) / 2, abs(lp) + abs(ll)
    end
    (d1, s1), (d2, s2) = d(randn(rng, dimension(tb)) ./ 2), d(randn(rng, dimension(tb)) ./ 2)
    abs(d1 - d2) <= rtol * (max(s1, s2) + 1) || error(
        "the StdNormal log density is not the log-likelihood plus log N(x; 0, I): their " *
            "difference changes by $(abs(d1 - d2)) between two points, so invariant moves " *
            "cannot be accepted without the likelihood"
    )
    return nothing
end

# The change in the log-likelihood when `move`, located by `blocks`, proposes from `x` with `step` (by default drawn
# from `rng` at scale 0.1); throws if it exceeds `rtol` relative to the log-likelihood.
function _check_invariance(
        move::AbstractMove, blocks::MoveBlocks, view::CoordinateView, x;
        rng::AbstractRNG = Random.default_rng(), step = _draw_step(_step_distribution(move), rng, 0.1),
        rtol::Real = 1.0e-8
    )
    tb = view.tbase
    x′, _ = propose_point(move, blocks, x, step)
    l0 = loglikelihood(tb.lpost, transform(tb, x))
    l1 = loglikelihood(tb.lpost, transform(tb, x′))
    abs(l1 - l0) <= rtol * (abs(l0) + 1) || error(
        "move $(move_name(move)) changed the log-likelihood from $l0 to $l1; the model is " *
            "not invariant under it"
    )
    return abs(l1 - l0)
end

function ComradeSamplers.step(rng::AbstractRNG, tpost, s::MoveSampler; initial_params = nothing)
    check_moves_space(s, tpost)
    Θ = initial_params
    Θ isa AbstractMatrix || throw(
        ArgumentError(
            "initial_params must be a d × K matrix of latent points, one column per chain, got $(typeof(Θ))"
        )
    )
    τ = map(e -> fill(e.initial_scale, length(e.moves)), s.entries)
    unstepped = map(s.entries) do e
        dims = (length(e.moves), e.sweeps, size(Θ, 2))
        return (; logα = fill(NaN, dims), accepted = fill(false, dims))
    end
    stats = map(st -> merge(st, (; proposed = zero(st.proposed))), step_stats(s, unstepped))
    θ = copy(Θ)
    return θ, MoveState(θ, τ, 0, stats)
end

ComradeSamplers.step(rng::AbstractRNG, tpost, s::MoveSampler, state::MoveState) =
    move_step(rng, tpost, s, state; adapt = false)

ComradeSamplers.step_warmup(rng::AbstractRNG, tpost, s::MoveSampler, state::MoveState) =
    move_step(rng, tpost, s, state; adapt = true)

function move_step(rng, tpost, s::MoveSampler, state::MoveState; adapt::Bool)
    check_moves_space(s, tpost)
    K = size(state.θ, 2)
    draws = map(s.entries, state.τ) do e, τ
        steps, logu = step_draws(e.moves, rng, τ, e.sweeps, K)
        return (; steps, logu)
    end
    Θ′, results = map_chains((x, d) -> move_chain(tpost, s.entries, x, d), state.θ, draws)
    τ′ = adapt ? map((e, τ, r) -> adapt_scale(e, τ, r, state.adapted), s.entries, state.τ, results) : state.τ
    copyto!(state.θ, Θ′)
    foreach(copyto!, state.τ, τ′)
    copy_leaves!(state.stats, step_stats(s, results))
    adapted = adapt ? state.adapted + 1 : state.adapted
    return state.θ, MoveState(state.θ, state.τ, adapted, state.stats)
end

copy_leaves!(dst::AbstractArray, src) = copyto!(dst, src)
copy_leaves!(dst::NamedTuple, src) = foreach(copy_leaves!, dst, src)

# The sweeps of every entry of `entries` in turn from the latent point `x` of one chain, with
# the steps and log uniforms of that chain in `draws`.
function move_chain(tpost, entries, x, draws)
    results = ()
    for (e, d) in zip(entries, draws)
        x, r = run_sweeps(tpost, e.moves, e.blocks, x, d.steps, d.logu, e.sweeps)
        results = (results..., r)
    end
    return x, results
end

"""
    map_chains(f, Θ::AbstractMatrix, args...)

`f(θ, a...)` for each chain: `θ` is a column of `Θ` and each `a` the matching slice of an
argument of `args`, an array whose last dimension indexes chains or a tuple or `NamedTuple` of
such arrays. `f` returns a tuple, `NamedTuple` or array, nested in the same way; the results
are stacked into the same structure with a trailing chain dimension.
"""
function map_chains(f, Θ::AbstractMatrix, args...)
    outs = map(axes(Θ, 2)) do k
        f(view(Θ, :, k), map(a -> chain_slice(a, k), args)...)
    end
    return stack_chains(outs)
end

chain_slice(a::AbstractArray, k) = selectdim(a, ndims(a), k)
chain_slice(a::Union{Tuple, NamedTuple}, k) = map(b -> chain_slice(b, k), a)

stack_chains(outs::AbstractVector{<:Tuple}) =
    ntuple(i -> stack_chains([o[i] for o in outs]), length(first(outs)))
stack_chains(outs::AbstractVector{<:NamedTuple{N}}) where {N} =
    NamedTuple{N}(stack_chains(map(Tuple, outs)))
stack_chains(outs::AbstractVector) = stack(outs)

# The step scales of the members of entry `e` after one `step_warmup` from `τ`, given the
# `logα` of its sweeps on every chain in `r` and the earlier `step_warmup` calls `adapted`.
function adapt_scale(e, τ, r, adapted)
    adapts_scale(step_distribution(e.moves)) || return τ
    nchains = size(r.logα, 3)
    ᾱ = sum(accept_prob.(r.logα); dims = 3)[:, :, 1] ./ nchains
    w = inv.((adapted * e.sweeps .+ (1:e.sweeps)) .^ 0.6)
    return clamp.(τ .* exp.((ᾱ .- e.target_accept) * w), 1.0e-8, 10.0)
end

function step_stats(s::MoveSampler, results)
    stats = map(results) do r
        m, n, K = size(r.logα)
        sums = (;
            proposed = fill!(similar(r.accepted, Int, m), n * K),
            accepted = sum(r.accepted; dims = (2, 3))[:, 1, 1],
            sum_accept_prob = sum(accept_prob.(r.logα); dims = (2, 3))[:, 1, 1],
        )
        return s.keep_steps ? merge(sums, (; per_step = r)) : sums
    end
    return NamedTuple{map(e -> Symbol(move_name(e.moves)), s.entries)}(stats)
end

"""
    move_table(s::MoveSampler, state::MoveState; stats = ComradeSamplers.getstats(state)) -> String

A table of `stats` with one row per entry of `s`: its name, the proposals accepted and made
over all members, the acceptance rate, and the geometric mean of the members' step scales in
`state` (blank for a [`SignStep`](@ref)). Statistics of several steps can be added up first.
"""
function move_table(s::MoveSampler, state::MoveState; stats = ComradeSamplers.getstats(state))
    rows = map(s.entries, state.τ, Tuple(stats)) do e, τ, st
        nacc, nprop = sum(st.accepted), sum(st.proposed)
        scale = adapts_scale(step_distribution(e.moves)) ? @sprintf("%.3g", exp(sum(log, τ) / length(τ))) : ""
        return [move_name(e.moves), string(nacc), string(nprop), @sprintf("%.0f%%", 100 * nacc / nprop), scale]
    end
    return pretty_table(
        String, permutedims(reduce(hcat, collect(rows)));
        column_labels = ["move", "accepted", "proposed", "rate", "step scale"],
        alignment = [:l, :r, :r, :r, :r]
    )
end

# Throws unless `tpost` samples the latent space the moves of `s` act in.
function check_moves_space(s::MoveSampler, tpost)
    want = s.space
    have = _node_space(PT.transport_node(tpost.transform))
    typeof(have) == typeof(want) || throw(
        ArgumentError(
            "the moves act in the $(_space_name(want)) space but the sampler samples the " *
                "$(_space_name(have)) space"
        )
    )
    return nothing
end

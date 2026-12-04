# Running moves on a sampler's position: `MoveSet`, its statistics and its joint-distribution
# test.

export MoveSet, MoveCounts, move_summary, move_seconds, check_moveset, update_moves!,
    move_state, restore_moves!

const _Counts = @NamedTuple{proposed::Vector{Int}, accepted::Vector{Int}}

_proposed_accepted(m) = (; proposed = zeros(Int, m), accepted = zeros(Int, m))
_member_counts(m) = (; warmup = _proposed_accepted(m), sampling = _proposed_accepted(m))
const _MemberCounts = typeof(_member_counts(0))

# Warmup calls since the last logged table: accepted proposals per entry, the calls, their
# wall time, and the sampler step of the first of them.
mutable struct _MoveTally
    accepted::Vector{Int}
    calls::Int
    seconds::Float64
    first::Union{Nothing, Int}
end
_MoveTally(n) = _MoveTally(zeros(Int, n), 0, 0.0, nothing)

"""
    MoveSet(post::VLBIPosterior, moves; space = nothing, θ0 = nothing, rounds = 1,
            initial_scale = 0.1, target_accept = 0.45, recorder = MoveCounts(),
            rng = Random.default_rng())

A list of [`AbstractMove`](@ref)s and [`StackedMove`](@ref)s in the latent space `space` of
`post`, with their step scales. Each entry runs as an [`MHMoves`](@ref); a single move is a
stack of one member.

  - `rounds`: the sweeps of each entry per call; a sweep steps every member once.
  - `initial_scale`: the starting step scale of every member of an entry with a
    [`NormalStep`](@ref); ignored for a [`SignStep`](@ref), whose entries may be `nothing`.
  - `target_accept`: the acceptance rate the step scales adapt toward during warmup.
  - `θ0`: a parameter point. If given, construction checks there that every member of every
    [`likelihood_invariant`](@ref) entry leaves the likelihood unchanged, with steps drawn
    from `rng`.
  - `recorder`: what records the statistics of each call (see [`MoveCounts`](@ref)).

`rounds`, `initial_scale` and `target_accept` take one value for all entries or a vector with
one value per entry.

    ms(x, tpost, rng; adapt::Bool, step = nothing, total = nothing, report = true) -> x′

Run the entries in order on the latent point `x` of `tpost`, which must use the same space,
each with [`mh_steps`](@ref). Call it between the steps of any MCMC sampler, with `adapt`
during its warmup. A proposal with a NaN acceptance ratio is rejected. With `adapt`, the step
scales adapt with [`adapt_scales!`](@ref). The recorder then records the call, with `adapt`,
`step`, `total` and `report`.

On a device position (Reactant), the call is one program, compiled at the first call, that
draws from a device generator seeded from `rng`.

    ms(state, tpost, info::NamedTuple, rng) -> state

The `between_chunks` hook of [`ReactantNUTS`](@ref): moves `state.position`, adapting in the
`:warmup` phase of `info` and reading `step`, `total` and `report` from it.
"""
struct MoveSet{E <: Tuple, V <: CoordinateView, R}
    entries::E
    view::V
    target_accept::Vector{Float64}
    adapted::Vector{Int}
    recorder::R
    compiled::Base.RefValue{Any}
end

_per_move(v, n, name) = fill(v, n)
function _per_move(v::AbstractVector, n, name)
    length(v) == n || throw(ArgumentError("$name has $(length(v)) entries for $n moves"))
    return collect(v)
end

_stacked(m::AbstractMove) = StackedMove((m,); name = move_name(m))
_stacked(s::StackedMove) = s
_stacked(m) = throw(ArgumentError("every move must be an AbstractMove or a StackedMove, got a $(typeof(m))"))

function MoveSet(
        post::VLBIPosterior, moves; space = nothing, θ0 = nothing, rounds = 1,
        initial_scale = 0.1, target_accept = 0.45, recorder = MoveCounts(),
        rng::AbstractRNG = Random.default_rng()
    )
    stacks = map(_stacked, Tuple(moves))
    isempty(stacks) && throw(ArgumentError("MoveSet needs at least one move"))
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
    r = _per_move(rounds, n, "rounds")
    all(>=(0), r) && any(>(0), r) ||
        throw(ArgumentError("rounds must be non-negative with at least one positive, got $r"))
    ta = _per_move(target_accept, n, "target_accept")
    all(a -> 0 < a < 1, ta) ||
        throw(ArgumentError("target_accept must lie in (0, 1), got $ta"))
    τ0 = _per_move(initial_scale, n, "initial_scale")
    entries = map(stacks, Tuple(r), Tuple(τ0)) do s, rj, τj
        adapts_scale(step_distribution(s)) || return MHMoves(s; τ = NaN, n = rj)
        (τj isa Real && τj > 0) || throw(
            ArgumentError("the initial_scale of move $(move_name(s)) must be positive, got $τj")
        )
        return MHMoves(s; τ = Float64(τj), n = rj)
    end
    view = CoordinateView(post, space)
    invariant = filter(likelihood_invariant, stacks)
    (!isempty(invariant) && space isa PT.StdNormal) && _check_std_density(view)
    if !isnothing(θ0)
        x0 = inverse(view.tbase, θ0)
        for s in invariant, m in s
            _check_invariance(m, view, x0; step = _draw_step(step_distribution(m), rng, 0.1))
        end
    end
    return MoveSet(
        entries, view, Float64.(ta), zeros(Int, n), start_recording(recorder, entries), Ref{Any}(nothing)
    )
end

# The change of the latent prior log density of `tb` (in the latent space `space`) from `x`
# to `x′`: `log N(x; 0, I)` in the StdNormal space, which `_check_std_density` verifies.
_prior_delta(::PT.StdNormal, tb, x, x′) = -sum((x′ .- x) .* (x′ .+ x)) / 2
_prior_delta(space, tb, x, x′) = _latent_logprior(tb, x′) - _latent_logprior(tb, x)
_latent_logprior(tb, x) = last(latent_pfwd_and_logdensity(tb.transform, x))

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

# The change in the log-likelihood when `move` proposes from `x` with `step` (by default drawn
# from `rng` at scale 0.1); throws if it exceeds `rtol` relative to the log-likelihood.
function _check_invariance(
        move::AbstractMove, view::CoordinateView, x;
        rng::AbstractRNG = Random.default_rng(), step = _draw_step(_step_distribution(move), rng, 0.1),
        rtol::Real = 1.0e-8
    )
    tb = view.tbase
    x′, _ = propose(move, view, x, step)
    l0 = loglikelihood(tb.lpost, transform(tb, x))
    l1 = loglikelihood(tb.lpost, transform(tb, x′))
    abs(l1 - l0) <= rtol * (abs(l0) + 1) || error(
        "move $(move_name(move)) changed the log-likelihood from $l0 to $l1; the model is " *
            "not invariant under it"
    )
    return abs(l1 - l0)
end

"""
    sweep_moves(rng, tpost, entries, position) -> (position′, stats)

The position after [`mh_steps`](@ref) of each `MHMoves` of `entries` in turn from `position`,
a latent point of `tpost`, with the random numbers of `rng`, and the statistics of each entry.
"""
function sweep_moves(rng, tpost, entries, position)
    # The moves act on a vector; a sampler may keep its position as a matrix (ReactantNUTS).
    x, stats = foldl(entries; init = (vec(position), ())) do (x, stats), e
        x′, s = mh_steps(rng, tpost, e, x)
        return x′, (stats..., s)
    end
    return reshape(x, size(position)), stats
end

# `sweep_moves` of the entries of `ms`; the Reactant extension compiles it for a device position.
move_position(ms::MoveSet, tpost, position, rng) = sweep_moves(rng, tpost, ms.entries, position)

function (ms::MoveSet)(
        position, tpost, rng::AbstractRNG;
        adapt::Bool, step = nothing, total = nothing, report::Bool = true
    )
    want = space(ms.view)
    have = _node_space(PT.transport_node(tpost.transform))
    typeof(have) == typeof(want) || throw(
        ArgumentError(
            "the moves act in the $(_space_name(want)) space but the sampler samples the " *
                "$(_space_name(have)) space"
        )
    )
    t0 = Base.time()
    moved, stats = move_position(ms, tpost, position, rng)
    update_moves!(ms, stats; adapt, step, total, report, seconds = Base.time() - t0)
    return moved
end

"""
    update_moves!(ms::MoveSet, stats; adapt::Bool, step = nothing, total = nothing,
                  report::Bool = true, seconds = 0.0) -> ms

Take in the statistics `stats` of one call's moves of one position, one entry per entry of
`ms` (see [`sweep_moves`](@ref)): with `adapt`, [`adapt_scales!`](@ref) of each entry and the
count of its adapted sweeps; then the recorder's `record!`, with `step`, `total`, `report`
and `seconds` in its `info`. A call of `ms` ends with it; a sampler that moves several
chains with the entries of `ms` calls it once per chain.
"""
function update_moves!(
        ms::MoveSet, stats; adapt::Bool, step = nothing, total = nothing, report::Bool = true,
        seconds = 0.0
    )
    host = map(s -> map(Array, s), stats)
    if adapt
        for (j, e) in enumerate(ms.entries)
            adapt_scales!(e, host[j], ms.adapted[j]; target_accept = ms.target_accept[j])
            ms.adapted[j] += e.n
        end
    end
    record!(ms.recorder, ms, host, (; adapt, step, total, report, seconds))
    return ms
end

function (ms::MoveSet)(state, tpost, info::NamedTuple, rng::AbstractRNG)
    state.position = ms(
        state.position, tpost, rng; adapt = info.phase === :warmup,
        step = get(info, :step, nothing), total = get(info, :total, nothing),
        report = get(info, :report, true)
    )
    return state
end

"""
    MoveCounts(; output = nothing)

The default recorder of a [`MoveSet`](@ref): it counts the proposals and acceptances of each
member of every entry, under `warmup` for adapting calls and `sampling` for the others, for
[`move_summary`](@ref), and the wall time of the calls, for [`move_seconds`](@ref). An adapting
call with `report` logs the acceptance rates and step scales of the adapting calls since the
last log. With a file path `output`, it serializes
`move_summary` there after every call.

A recorder `r` of another type implements `record!(r, ms, stats, info)`, called after every
call of `ms` with the statistics of each entry (see [`mh_steps`](@ref)) and `info`, which holds
`adapt`, `step`, `total`, `report` and `seconds`; and optionally
`start_recording(r, entries)`, which returns the recorder a `MoveSet` of `entries` keeps.
"""
struct MoveCounts
    counts::Vector{_MemberCounts}
    seconds::Base.RefValue{Float64}
    tally::_MoveTally
    output::Union{Nothing, String}
end

MoveCounts(; output = nothing) =
    MoveCounts(_MemberCounts[], Ref(0.0), _MoveTally(0), isnothing(output) ? nothing : String(output))

start_recording(r, entries) = r
start_recording(r::MoveCounts, entries) = MoveCounts(
    [_member_counts(length(e.moves)) for e in entries], Ref(0.0), _MoveTally(length(entries)), r.output
)

function record!(r::MoveCounts, ms::MoveSet, stats, info)
    for (c, e, s) in zip(r.counts, ms.entries, stats)
        p = info.adapt ? c.warmup : c.sampling
        p.proposed .+= e.n
        p.accepted .+= vec(sum(s.accepted; dims = 2))
    end
    r.seconds[] += info.seconds
    isnothing(r.output) || serialize(r.output, move_summary(ms))
    info.adapt && _log_warmup_moves!(r.tally, ms, map(s -> count(s.accepted), stats), info)
    return r
end

function _log_warmup_moves!(t::_MoveTally, ms::MoveSet, nacc, info)
    (; step, total) = info
    t.calls == 0 && (t.first = step)
    t.accepted .+= nacc
    t.calls += 1
    t.seconds += info.seconds
    info.report || return
    at = isnothing(step) ? "warmup" : "warmup step $step" * (isnothing(total) ? "" : "/$total")
    calls = t.calls == 1 ? "1 call" :
        isnothing(t.first) ? "$(t.calls) calls" : "$(t.calls) calls from step $(t.first)"
    @info "moves after $at ($calls, $(@sprintf("%.2f", t.seconds)) s)\n" *
        _moves_table(ms, t.accepted, t.calls)
    fill!(t.accepted, 0)
    t.calls = 0
    t.seconds = 0.0
    return
end

# One row per entry: proposals accepted over `calls` calls, proposals made, the acceptance
# rate, and the step scale (the geometric mean over members; blank for a SignStep).
function _moves_table(ms::MoveSet, nacc, calls)
    rows = map(enumerate(ms.entries)) do (j, e)
        nprop = calls * e.n * length(e.moves)
        τ = adapts_scale(step_distribution(e.moves)) ? exp(sum(log, e.τ) / length(e.τ)) : nothing
        return [
            move_name(e.moves), string(nacc[j]), string(nprop),
            @sprintf("%.0f%%", 100 * nacc[j] / nprop),
            isnothing(τ) ? "" : @sprintf("%.3g", τ),
        ]
    end
    return pretty_table(
        String, permutedims(reduce(hcat, rows));
        column_labels = ["move", "accepted", "proposed", "rate", "step scale"],
        alignment = [:l, :r, :r, :r, :r]
    )
end

"""
    move_seconds(ms::MoveSet) -> Float64

The total wall time of the calls of `ms` so far, in seconds, from its [`MoveCounts`](@ref).
"""
move_seconds(ms::MoveSet{<:Tuple, <:CoordinateView, MoveCounts}) = ms.recorder.seconds[]

"""
    move_summary(ms::MoveSet) -> Vector{NamedTuple}

Statistics for each entry of `ms`, from its [`MoveCounts`](@ref): `name`; `τ`, the current
step scale of each member (`nothing` for a [`SignStep`](@ref)); `rounds`; the total
`proposed` and `accepted` counts in `warmup` and `sampling`; and `members`, the same counts
per member as vectors, under `warmup` and `sampling`.
"""
function move_summary(ms::MoveSet{<:Tuple, <:CoordinateView, MoveCounts})
    total(p) = (proposed = sum(p.proposed), accepted = sum(p.accepted))
    return [
        (;
                name = move_name(e.moves),
                τ = adapts_scale(step_distribution(e.moves)) ? copy(e.τ) : nothing,
                rounds = e.n,
                warmup = total(c.warmup),
                sampling = total(c.sampling),
                members = map(p -> map(copy, p), c),
            )
            for (e, c) in zip(ms.entries, ms.recorder.counts)
    ]
end

"""
    move_state(ms::MoveSet) -> NamedTuple

What the calls of `ms` change, for [`restore_moves!`](@ref): the name and number of members
of each entry, the step scales, the adapted sweeps and the counts of its
[`MoveCounts`](@ref).
"""
move_state(ms::MoveSet{<:Tuple, <:CoordinateView, MoveCounts}) = (;
    moves = _move_layout(ms), τ = [copy(e.τ) for e in ms.entries], adapted = copy(ms.adapted),
    counts = deepcopy(ms.recorder.counts),
)

_move_layout(ms) = [move_name(e.moves) => length(e.moves) for e in ms.entries]

"""
    restore_moves!(ms::MoveSet, state) -> ms

Set `ms` back to the [`move_state`](@ref) `state`. Throws, before changing `ms`, unless
`state` holds entries of the same names and numbers of members.
"""
function restore_moves!(ms::MoveSet{<:Tuple, <:CoordinateView, MoveCounts}, state)
    have = _move_layout(ms)
    saved = hasproperty(state, :moves) ? state.moves : "of an unknown layout"
    isequal(saved, have) ||
        throw(ArgumentError("the move state holds the moves $saved; this MoveSet has $have"))
    foreach((e, τ) -> copyto!(e.τ, τ), ms.entries, state.τ)
    copyto!(ms.adapted, state.adapted)
    foreach(ms.recorder.counts, state.counts) do c, saved
        for phase in (:warmup, :sampling), k in (:proposed, :accepted)
            copyto!(c[phase][k], saved[phase][k])
        end
    end
    return ms
end

# The KS statistics and their critical value of Geweke's joint-distribution test of the
# kernel of one call of `ms` (see `check_move`) on the latent coordinates `idx`, the
# projections onto the vectors `dirs` and the log-likelihood, and the acceptance rate of
# each move; an error if a statistic exceeds the critical value.
function _check_geweke(ms::MoveSet, idx, dirs, n, steps, ks_alpha, rng)
    tbase = ms.view.tbase
    post = tbase.lpost
    isnothing(post.dataimg) || throw(
        ArgumentError("the joint-distribution test cannot simulate the image data of the posterior")
    )
    function with_data(θ)
        data = simulate_observation(rng, post, θ)
        return setproperties(post, (; data, lklhds = map(makelikelihood, data)))
    end
    moved = map(1:n) do _
        θ = prior_sample(rng, post)
        x = inverse(tbase, θ)
        py = with_data(θ)
        for t in 1:steps
            t > 1 && (py = with_data(transform(tbase, x)))
            x = ms(x, TransformedVLBIPosterior(py, tbase.transform), rng; adapt = false)
        end
        return vcat(x[idx], dot.(dirs, Ref(x)), loglikelihood(py, transform(tbase, x)))
    end
    fresh = map(1:n) do _
        θ = prior_sample(rng, post)
        x = inverse(tbase, θ)
        return vcat(x[idx], dot.(dirs, Ref(x)), loglikelihood(with_data(θ), θ))
    end
    ks = [_ks_statistic(getindex.(moved, k), getindex.(fresh, k)) for k in eachindex(first(fresh))]
    crit = _ks_critical(ks_alpha, length(ks), n)
    all(<=(crit), ks) || error(
        "the kernel of $(join(map(e -> move_name(e.moves), ms.entries), ", ")) does not leave the posterior " *
            "invariant: KS statistics $(round.(ks; digits = 3)) on coordinates $idx, " *
            "$(length(dirs)) move directions and the log-likelihood against a critical " *
            "value $(round(crit; digits = 3))"
    )
    return ks, crit, [sum(c.sampling.accepted) / sum(c.sampling.proposed) for c in ms.recorder.counts]
end

"""
    check_moveset(ms::MoveSet; ngeweke, geweke_steps = 10, rng = Random.default_rng(),
                  ncoords = 5, ks_alpha = 1e-3) -> NamedTuple

Geweke's joint-distribution test (see [`check_move`](@ref)) of one call of `ms` at its current
step scales, with `ngeweke` replicates of `geweke_steps` steps. For up to `ncoords` members of
each entry, it compares up to `ncoords` of the coordinates the member changes and the position
along the member's direction. Returns `geweke`, `geweke_critical` and `geweke_accept` (one
rate per entry). Throws if a KS statistic exceeds its critical value.
"""
function check_moveset(
        ms::MoveSet; ngeweke::Integer, geweke_steps::Integer = 10,
        rng::AbstractRNG = Random.default_rng(), ncoords::Integer = 5, ks_alpha::Real = 1.0e-3
    )
    ngeweke > 0 || throw(ArgumentError("ngeweke must be positive, got $ngeweke"))
    view = ms.view
    post = view.tbase.lpost
    run = MoveSet(
        post, map(e -> e.moves, ms.entries); space = space(view), rounds = [e.n for e in ms.entries],
        target_accept = ms.target_accept
    )
    foreach((a, b) -> copyto!(a.τ, b.τ), run.entries, ms.entries)
    xs = prior_sample(rng, view.tbase, 10)
    moved = [
        let (changed, direction) = _first_change(e.moves[k], view, step_distribution(e.moves), xs, rng, e.τ[k])
                _spread(changed, ncoords), direction
            end
            for e in ms.entries for k in _spread(1:length(e.moves), ncoords)
    ]
    idx = sort!(unique(reduce(vcat, first.(moved))))
    geweke, geweke_critical, geweke_accept =
        _check_geweke(run, idx, collect(last.(moved)), ngeweke, geweke_steps, ks_alpha, rng)
    return (; geweke, geweke_critical, geweke_accept)
end

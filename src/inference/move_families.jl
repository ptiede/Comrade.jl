# Move families: one object for all members of one kind of move, whose members differ only
# in data, with the Metropolis–Hastings steps, step-scale adaptation and checks that run them.

export AbstractMoveFamily, mh_step, mh_steps, move_params, adapt_scales!, check_family

"""
    AbstractMoveFamily <: AbstractMove

Supertype of move families: moves of one kind whose members, numbered `1:nmembers(fam)`,
differ only in data, such as the coordinates they change. Every member takes a scalar step
`u ~ N(0, τₖ²)` with its own step scale `τₖ`, reversed by `−u`.

A family implements [`nmembers`](@ref), [`member_name`](@ref), [`move_name`](@ref) and the
member proposal [`propose`](@ref)`(fam, k, x, u)`, and may implement
[`likelihood_invariant`](@ref), which then holds for every member. The proposal reads the
data of member `k` by indexing arrays with `k`, without branching on the value of `k`, and
accepts or rejects nothing itself.

With Reactant, `mh_steps` compiles with a family whose arrays are device arrays, so the
family's array fields need type parameters rather than concrete array types. On the device,
`k` and the start of a block are traced numbers; the lengths of blocks must be plain integers.

[`mh_steps`](@ref) runs a family, [`adapt_scales!`](@ref) adapts its step scales,
[`check_move`](@ref) tests each member, and a family can be one of the moves of a
[`MoveSet`](@ref).
"""
abstract type AbstractMoveFamily <: AbstractMove end

"""
    nmembers(fam::AbstractMoveFamily) -> Int

The number of members of `fam`.
"""
function nmembers end

"""
    member_name(fam::AbstractMoveFamily, k) -> String

The name of member `k` of `fam` in errors and statistics.
"""
function member_name end

"""
    propose(fam::AbstractMoveFamily, k, x, u)

The proposal of member `k` of `fam` from the latent point `x` with the step `u`:
`(x′, logdet)` with `logdet = log|det ∂x′/∂x|`. Proposing with `−u` from `x′` must return to
`x` with log-determinant `−logdet`, and `x` must not be modified.
"""
propose(::AbstractMoveFamily, k, x, u)

function _checked_nmembers(fam::AbstractMoveFamily)
    m = nmembers(fam)
    (m isa Integer && m > 0) || throw(
        ArgumentError("move family $(move_name(fam)) has $m members; a family needs at least one")
    )
    return Int(m)
end

_proposed_accepted(m) = (; proposed = zeros(Int, m), accepted = zeros(Int, m))
_member_counts(m) = (; warmup = _proposed_accepted(m), sampling = _proposed_accepted(m))

"""
    move_params(fam::AbstractMoveFamily; τ = 0.1, n = nmembers(fam), target_accept = 0.45)
        -> NamedTuple

The state that [`mh_steps`](@ref) and [`adapt_scales!`](@ref) run `fam` with:
`(; family = fam, τ, n, target_accept, counts)`.

  - `τ`: the step scale of each member, from a number for all members or a vector with one
    entry per member.
  - `n`: the steps of one call of `mh_steps`.
  - `target_accept`: the acceptance rate the step scales adapt toward during warmup.
  - `counts.warmup` and `counts.sampling`: the `proposed` and `accepted` counts of each
    member, starting at zero.
"""
function move_params(
        fam::AbstractMoveFamily; τ = 0.1, n::Integer = nmembers(fam), target_accept::Real = 0.45
    )
    m = _checked_nmembers(fam)
    τs = if τ isa Real
        fill(Float64(τ), m)
    else
        Base.require_one_based_indexing(τ)
        collect(Float64, τ)
    end
    length(τs) == m || throw(
        ArgumentError("τ has $(length(τs)) entries for the $m members of $(move_name(fam))")
    )
    all(>(0), τs) || throw(ArgumentError("the step scales must be positive, got $τs"))
    n >= 0 || throw(ArgumentError("the number of steps must be non-negative, got $n"))
    0 < target_accept < 1 || throw(ArgumentError("target_accept must lie in (0, 1), got $target_accept"))
    return (;
        family = fam, τ = τs, n = Int(n), target_accept = Float64(target_accept),
        counts = _member_counts(m),
    )
end

# One Metropolis–Hastings step: `propose_at(k, x, u)` from `x`, whose log density is `ℓ`,
# accepted when `logu < log α` (so a NaN rejects). With `invariant`, the log density changes by
# `prior_delta(x, x′)`. Returns the point and log density after the step, `log α`, and whether
# it was accepted.
function _mh_step(propose_at, invariant, logdensity, prior_delta, x, ℓ, k, u, logu)
    x′, logdet = propose_at(k, x, u)
    ℓ′ = invariant ? ℓ + prior_delta(x, x′) : logdensity(x′)
    logα = ℓ′ - ℓ + logdet
    accept = logu < logα
    return _select(accept, x′, x), ifelse(accept, ℓ′, ℓ), logα, accept
end

_select(accept::Bool, x′, x) = ifelse(accept, x′, x)

"""
    mh_step(ℓ, fam::AbstractMoveFamily, x, k, u, logu, logp) -> (x′, logp′, logα, accepted)
    mh_step(ℓ, fam::AbstractMoveFamily, x, k, u, logu)

One Metropolis–Hastings step of member `k` of the move family `fam` from the latent point `x` of
the transformed posterior `ℓ`, with the step `u` and the log uniform `logu`: the proposal
`(x″, logdet) = propose(fam, k, x, u)` is accepted when `logu < logα`, so a NaN `logα`
rejects. `logp` is the log density of `ℓ` at `x`; for a [`likelihood_invariant`](@ref) family
only its changes matter, `logα` is the change in the prior log density of the latent point
plus `logdet`, and the likelihood is not evaluated. Without `logp`, it is the log density at
`x` for a family that needs it and `0.0` otherwise.

Returns the point after the step (`x` or the proposal), `logp` updated in the same way, `logα`,
and whether the proposal was accepted. The step has no branch on `k` or on the acceptance, so
it runs inside a compiled or batched program with all of its arguments traced;
[`mh_steps`](@ref) runs many steps from one generator.
"""
function mh_step(ℓ, fam::AbstractMoveFamily, x, k, u, logu, logp)
    sp = _node_space(PT.transport_node(ℓ.transform))
    return _mh_step(
        (j, y, v) -> propose(fam, j, y, v), likelihood_invariant(fam), Base.Fix1(logdensityof, ℓ),
        (a, b) -> _prior_delta(sp, ℓ, a, b), x, logp, k, u, logu
    )
end

mh_step(ℓ, fam::AbstractMoveFamily, x, k, u, logu) =
    mh_step(ℓ, fam, x, k, u, logu, likelihood_invariant(fam) ? 0.0 : logdensityof(ℓ, x))

# The step loop of `mh_steps`: step `s`, for the first `n` slots `s`, proposes member
# `member[s]` of `fam` with the step `steps[s]` and the log uniform `logu[s]`. Slots past `n`
# keep `log α = NaN` and are not accepted.
function _family_steps(fam, logdensity, prior_delta, x, ℓ, member, steps, logu, n)
    propose_at = (k, x, u) -> propose(fam, k, x, u)
    invariant = likelihood_invariant(fam)
    logα = fill!(similar(steps), NaN)
    accepted = fill!(similar(steps, Bool), false)
    for s in first(eachindex(member, steps, logu), n)
        x, ℓ, a, acc = _mh_step(
            propose_at, invariant, logdensity, prior_delta, x, ℓ,
            _rget(member, s), _rget(steps, s), _rget(logu, s)
        )
        rsetindex!(logα, a, s)
        rsetindex!(accepted, acc, s)
    end
    return x, ℓ, logα, accepted
end

"""
    mh_steps(rng, ℓ, mp, θ) -> (θ′, stats)

Run `mp.n` Metropolis–Hastings steps of the move family `mp.family` from the latent point `θ`
of the transformed posterior `ℓ`, such as `asflat(post)` or `transport_to(post, StdNormal())`.
`mp` holds at least `family`, `τ` and `n`, as [`move_params`](@ref) builds it.

Each step draws a member `k` uniformly, a step `u = mp.τ[k] * randn(rng)` and the proposal
`(θ′, logdet) = propose(fam, k, θ, u)`, and accepts it with probability `min(1, α)`. For a
[`likelihood_invariant`](@ref) family, `log α` is the change in the prior log density of the
latent point plus `logdet`, and the likelihood is not evaluated or checked; otherwise it is
the change in the log density of `ℓ` plus `logdet`. A proposal with a NaN `log α` is
rejected.

Returns the final point (`θ` itself if no step was accepted) and `stats`, a `NamedTuple` of
vectors with one entry per step: the `member`, `logα` and whether it was `accepted`, as
[`adapt_scales!`](@ref) takes them. Throws if `θ` is not one latent point of `ℓ`, or if the
log density at `θ` is not finite for a family that needs it.

With an optional `mp.nmax`, the random numbers are drawn for `mp.nmax` steps and the first
`mp.n` of them are run, so `mp.n` may vary between calls up to `mp.nmax`. The `stats` then
have `mp.nmax` entries, and those past `mp.n` have `member = 0`, `logα = NaN` and are not
accepted; [`adapt_scales!`](@ref) skips them.
"""
function mh_steps(rng::AbstractRNG, ℓ, mp, θ)
    fam = mp.family
    fam isa AbstractMoveFamily ||
        throw(ArgumentError("mp.family must be an AbstractMoveFamily, got a $(typeof(fam))"))
    m = _checked_nmembers(fam)
    τ = mp.τ
    Base.require_one_based_indexing(τ)
    length(τ) == m || throw(
        ArgumentError("mp.τ has $(length(τ)) entries for the $m members of $(move_name(fam))")
    )
    nmax = get(mp, :nmax, mp.n)
    (nmax isa Integer && nmax >= 0) || throw(
        ArgumentError("the number of steps to draw, mp.nmax or mp.n, must be a non-negative integer, got $nmax")
    )
    _check_nsteps(mp.n, nmax)
    (ndims(θ) == 1 && length(θ) == dimension(ℓ)) || throw(
        DimensionMismatch("θ must be one latent point of length $(dimension(ℓ)), got size $(size(θ))")
    )
    return _mh_steps(ℓ, fam, θ, _family_draws(rng, τ, m, nmax)..., mp.n)
end

_check_nsteps(n, nmax) = (n isa Integer && 0 <= n <= nmax) ||
    throw(ArgumentError("mp.n must be an integer in 0:$nmax, got $n"))

# Members, steps and log uniforms for `n` steps of a family of `m` members with step scales `τ`.
function _family_draws(rng, τ, m, n)
    member = rand(rng, 1:m, n)
    return member, τ[member] .* randn(rng, n), log.(rand(rng, n))
end

# `mh_steps` from its random numbers: the first `n` slots of `member`, `steps` and `logu`.
function _mh_steps(ℓ, fam, θ, member, steps, logu, n)
    ℓ0 = likelihood_invariant(fam) ? 0.0 : logdensityof(ℓ, θ)
    _check_start_density(ℓ0, fam)
    sp = _node_space(PT.transport_node(ℓ.transform))
    θ′, _, logα, accepted = _family_steps(
        fam, Base.Fix1(logdensityof, ℓ), (x, x′) -> _prior_delta(sp, ℓ, x, x′),
        θ, ℓ0, member, steps, logu, n
    )
    return θ′, (; member = _stepped_members(member, n), logα, accepted)
end

_check_start_density(ℓ0, fam) = isfinite(ℓ0) ||
    error("the log density at θ is $ℓ0 before the steps of $(move_name(fam))")

_stepped_members(member, n) = ifelse.(eachindex(member) .<= n, member, 0)

"""
    adapt_scales!(mp, stats, phase) -> mp

Count the steps in `stats` (as returned by [`mh_steps`](@ref)) in `mp.counts[phase]` and,
when `phase` is `:warmup`, adapt the step scales `mp.τ`. After each step of member `k`,
`log mp.τ[k]` moves by `(min(1, α) − mp.target_accept) / nₖ^0.6`, where `nₖ` counts the
warmup steps of member `k` so far, and `mp.τ[k]` is kept within `[1e-8, 10]`. When `phase`
is `:sampling` the scales stay fixed. Entries with `member = 0` are not steps and are
skipped.
"""
function adapt_scales!(mp, stats, phase::Symbol)
    phase in (:warmup, :sampling) || throw(ArgumentError("unknown sampler phase $(repr(phase))"))
    c = mp.counts[phase]
    for s in eachindex(stats.member, stats.logα, stats.accepted)
        k = stats.member[s]
        k == 0 && continue
        _count_member!(c, k, stats.accepted[s])
        phase === :warmup &&
            (mp.τ[k] = _adapt(mp.τ[k], _accept_prob(stats.logα[s]), mp.target_accept, c.proposed[k]))
    end
    return mp
end

function _count_member!(c, k, accepted)
    c.proposed[k] += 1
    c.accepted[k] += accepted
    return c
end

_accept_prob(logα) = isnan(logα) ? 0.0 : min(1.0, exp(logα))
_adapt(τ, α, target, n) = clamp(τ * exp((α - target) / n^0.6), 1.0e-8, 10.0)

"""
    check_family(fam::AbstractMoveFamily, x; u = 1e-3) -> Nothing

Propose once from the latent point `x` with each member of `fam`, with the steps `0` and `u`,
and throw an error naming the first member whose proposal throws (such as a `BoundsError`),
modifies `x`, returns a point of another size, or returns a non-finite log-determinant.

Run it on the host before compiling [`mh_steps`](@ref) with Reactant: compiled, an index
out of range is clamped instead of raising an error. It does not test that the proposal is
correct; [`check_move`](@ref) does.
"""
function check_family(fam::AbstractMoveFamily, x; u::Real = 1.0e-3)
    x0 = copy(x)
    for k in 1:_checked_nmembers(fam), v in (zero(u), u)
        name = "member $(member_name(fam, k)) of $(move_name(fam))"
        x′, logdet = try
            propose(fam, k, x, v)
        catch e
            error("$name fails to propose with step $v: $(sprint(showerror, e))")
        end
        x == x0 || error("$name modifies the point it proposes from")
        size(x′) == size(x) ||
            error("$name proposes a point of size $(size(x′)) from one of size $(size(x))")
        (logdet isa Real && isfinite(logdet)) ||
            error("$name returns the log-determinant $logdet with step $v")
    end
    return nothing
end

# Member `k` of `fam` as a move with a `NormalStep`.
struct _FamilyMember{F <: AbstractMoveFamily} <: AbstractMove
    family::F
    k::Int
end
step_distribution(::_FamilyMember) = NormalStep()
move_name(m::_FamilyMember) = member_name(m.family, m.k)
likelihood_invariant(m::_FamilyMember) = likelihood_invariant(m.family)
propose(m::_FamilyMember, ::CoordinateView, x, u) = propose(m.family, m.k, x, u)

_members(fam::AbstractMoveFamily) = [_FamilyMember(fam, k) for k in 1:_checked_nmembers(fam)]

"""
    check_move(fam::AbstractMoveFamily, post, θs; kwargs...) -> Vector{NamedTuple}

[`check_move`](@ref) of each member of the move family `fam` as a move of its own, with the
same keyword arguments; returns one result per member. An error names the member that
failed.
"""
check_move(fam::AbstractMoveFamily, post::VLBIPosterior, θs; kwargs...) =
    [check_move(m, post, θs; kwargs...) for m in _members(fam)]

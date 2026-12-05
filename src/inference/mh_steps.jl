# Metropolis–Hastings steps of the members of a `StackedMove`, taken in member order.

export MHMoves, mh_step, mh_steps, adapt_scales!

"""
    MHMoves(tpost, moves; τ = 0.1, n = 1, nmax = n)
    MHMoves(moves, blocks, τ, n, nmax)

Sweeps of Metropolis–Hastings steps of the members of the [`StackedMove`](@ref) `moves`, as
[`mh_steps`](@ref) runs them, on the latent points of the transformed posterior `tpost` (or
of a [`CoordinateView`](@ref)). A single move runs as a `StackedMove` of one member.

  - `blocks`: the [`MoveBlocks`](@ref) of `moves`.
  - `τ`: the step scale of each member, adapted in place by [`adapt_scales!`](@ref). A number
    gives every member that scale. Moves with a [`SignStep`](@ref) ignore it.
  - `n`: the sweeps of one call of `mh_steps`; a sweep steps every member once. It may be a
    traced number under Reactant.
  - `nmax`: the sweeps whose random numbers `mh_steps` draws, which fixes the length of its
    statistics; `n` may change between calls up to `nmax`.

The keyword constructor throws if `τ` has the wrong number of entries or `n > nmax`, and as
`MoveBlocks` does.
"""
struct MHMoves{S, B, T, N}
    moves::S
    blocks::B
    τ::T
    n::N
    nmax::Int
end

function MHMoves(view::CoordinateView, moves::StackedMove; τ = 0.1, n = 1, nmax = n)
    τs = τ isa Real ? fill(float(τ), length(moves)) : τ
    length(τs) == length(moves) || throw(
        ArgumentError("τ has $(length(τs)) entries for the $(length(moves)) members of $(move_name(moves))")
    )
    n <= nmax || throw(ArgumentError("n = $n sweeps exceeds nmax = $nmax"))
    return MHMoves(moves, MoveBlocks(view, moves), τs, n, nmax)
end

MHMoves(view::CoordinateView, move::AbstractMove; kwargs...) = MHMoves(view, StackedMove((move,)); kwargs...)
MHMoves(tpost, moves; kwargs...) = MHMoves(CoordinateView(tpost), moves; kwargs...)

"""
    mh_step(ℓ, move, blocks::MoveBlocks, x, u, logu, logp) -> (x′, logp′, logα, accepted)
    mh_step(ℓ, move, blocks::MoveBlocks, x, u, logu)

One Metropolis–Hastings step of `move`, whose parameters `blocks` locates, from the latent
point `x` of the transformed posterior `ℓ`, with the step `u` and the log uniform `logu`: the
proposal is accepted when `logu < logα`, so a NaN `logα` rejects. `logp` is the log density
of `ℓ` at `x`; for a [`likelihood_invariant`](@ref) move only its changes matter, `logα` is
the change in the prior terms of the updated parameters plus the log-determinant, and neither
`ℓ` nor the likelihood is evaluated. Without `logp`, it is the log density at `x` for a move
that needs it and `0.0` otherwise.

Returns the point after the step (`x` or the proposal), `logp` updated in the same way, `logα`,
and whether the proposal was accepted. The step has no branch on the acceptance, so it runs
inside a compiled or batched program with all of its arguments traced; [`mh_steps`](@ref)
runs many steps from one generator.
"""
function mh_step(ℓ, move, blocks::MoveBlocks, x, u, logu, logp)
    x′, logdet = propose_point(move, blocks, x, u)
    logp′ = likelihood_invariant(move) ? logp + prior_change(blocks, x, x′) : logdensityof(ℓ, x′)
    logα = logp′ - logp + logdet
    accept = logu < logα
    return ifelse.(accept, x′, x), ifelse(accept, logp′, logp), logα, accept
end

mh_step(ℓ, move, blocks::MoveBlocks, x, u, logu) =
    mh_step(ℓ, move, blocks, x, u, logu, likelihood_invariant(move) ? 0.0 : logdensityof(ℓ, x))

"""
    mh_steps(rng, ℓ, s::MHMoves, θ) -> (θ′, stats)

Run `s.n` sweeps of Metropolis–Hastings steps of the members of `s.moves` from the latent
point `θ` of the transformed posterior `ℓ`, such as `asflat(post)` or
`transport_to(post, StdNormal())`. A sweep steps members `1, 2, …` in turn with
[`mh_step`](@ref), each from the point the previous one left. Member `k` steps with
`u = s.τ[k] * randn(rng)`, or `u = ±1` for a [`SignStep`](@ref).

The random numbers are drawn for `s.nmax` sweeps and the first `s.n` are run. Returns the
final point, a new array, and `stats`, a `NamedTuple` of the matrices `logα` and `accepted`
with one row per member and one column per sweep of the `s.nmax`. Columns past `s.n` have
`logα = NaN` and are not accepted. Compiled with Reactant, the loop over steps is one traced loop.
"""
function mh_steps(rng::AbstractRNG, ℓ, s::MHMoves, θ)
    steps, logu = step_draws(s.moves, rng, s.τ, s.nmax)
    return run_sweeps(ℓ, s.moves, s.blocks, θ, steps, logu, s.n)
end

"""
    step_draws(moves, rng, τ, nsweeps) -> (steps, logu)

The steps and log uniforms of `nsweeps` sweeps of the members of `moves` with step scales
`τ`, as matrices with one row per member and one column per sweep.
"""
function step_draws(moves, rng, τ, nsweeps)
    dims = (length(moves), nsweeps)
    return draw_steps(step_distribution(moves), rng, τ, dims), log.(rand(rng, Float64, dims))
end

draw_steps(::NormalStep, rng, τ, dims) = τ .* randn(rng, Float64, dims)
draw_steps(::SignStep, rng, τ, dims) = ifelse.(rand(rng, Float64, dims) .< 0.5, -1.0, 1.0)

# `mh_steps` from its random numbers: `n` sweeps from the columns of `steps` and `logu`; the
# columns of `log α` past them stay NaN and nothing there is accepted.
#
# The posterior reaches the step loops only for a stack that reads the likelihood: under
# Reactant, compiling the loops with the posterior's type costs seconds per move type. A
# stack's `likelihood_invariant` is a type parameter, so the other branch is never compiled.
run_sweeps(ℓ, moves, blocks, θ, steps, logu, n) =
    sweep_loops(likelihood_invariant(moves) ? nothing : ℓ, moves, blocks, θ, steps, logu, n)

# The traced loops write their final state into the arrays they carry, so they work on a copy
# of `θ`.
function sweep_loops(ℓ, moves, blocks, θ, steps, logu, n)
    x = copy(θ)
    lp = likelihood_invariant(moves) ? zero(eltype(x)) : logdensityof(ℓ, x)
    logα = fill!(similar(steps), NaN)
    accepted = fill!(similar(steps, Bool), false)
    @trace track_numbers = false for j in 1:n
        @trace track_numbers = false for k in 1:length(moves)
            x, lp, a, acc = mh_step(ℓ, moves[k], blocks, x, rgetindex(steps, k, j), rgetindex(logu, k, j), lp)
            rsetindex!(logα, a, k, j)
            rsetindex!(accepted, acc, k, j)
        end
    end
    return x, (; logα, accepted)
end

"""
    adapt_scales!(s::MHMoves, stats, nsweeps; target_accept = 0.45) -> s

Adapt the step scales `s.τ` toward the acceptance rate `target_accept` from the first `s.n`
sweeps in `stats`, as returned by [`mh_steps`](@ref). `nsweeps` is the number of sweeps
adapted from before. After sweep `j`, `log s.τ[k]` moves by
`(min(1, αₖ) − target_accept) / (nsweeps + j)^0.6` for each member `k`, and `s.τ[k]` is kept
within `[1e-8, 10]`. Moves with a [`SignStep`](@ref) have no scale to adapt.
"""
function adapt_scales!(s::MHMoves, stats, nsweeps; target_accept = 0.45)
    adapts_scale(step_distribution(s.moves)) || return s
    for (j, logα) in enumerate(Iterators.take(eachcol(stats.logα), s.n))
        s.τ .= _adapt.(s.τ, _accept_prob.(logα), target_accept, nsweeps + j)
    end
    return s
end

adapts_scale(::NormalStep) = true
adapts_scale(::SignStep) = false

_accept_prob(logα) = isnan(logα) ? 0.0 : min(1.0, exp(logα))
_adapt(τ, α, target, n) = clamp(τ * exp((α - target) / n^0.6), 1.0e-8, 10.0)

"""
    check_move(s::StackedMove, post, θs; kwargs...) -> Vector{NamedTuple}

[`check_move`](@ref) of each member of `s`, with the same keyword arguments; returns one
result per member.
"""
check_move(s::StackedMove, post::VLBIPosterior, θs; kwargs...) =
    [check_move(m, post, θs; kwargs...) for m in s]

# Metropolis–Hastings steps of the members of a `StackedMove`, taken in member order.

export mh_step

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
inside a compiled or batched program with all of its arguments traced; a
[`MoveSampler`](@ref) runs many steps from one generator.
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

# The steps and log uniforms of `n` sweeps of the members of `moves` with step scales `τ` on
# `K` chains, as arrays indexed by member, sweep and chain.
function step_draws(moves, rng, τ, n, K)
    dims = (length(moves), n, K)
    return draw_steps(step_distribution(moves), rng, τ, dims), log.(rand(rng, Float64, dims))
end

draw_steps(::NormalStep, rng, τ, dims) = τ .* randn(rng, Float64, dims)
draw_steps(::SignStep, rng, τ, dims) = ifelse.(rand(rng, Float64, dims) .< 0.5, -1.0, 1.0)

# `n` sweeps of `mh_step` of the members of `moves` from the latent point `θ`, with the steps
# and log uniforms of member `k` in sweep `j` at `[k, j]` of `steps` and `logu`. Returns the
# final point and the `logα` and `accepted` of each step, indexed the same way.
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

adapts_scale(::NormalStep) = true
adapts_scale(::SignStep) = false

accept_prob(logα) = ifelse(isnan(logα), zero(logα), min(one(logα), exp(logα)))

"""
    check_move(s::StackedMove, post, θs; kwargs...) -> Vector{NamedTuple}

[`check_move`](@ref) of each member of `s`, with the same keyword arguments; returns one
result per member.
"""
check_move(s::StackedMove, post::VLBIPosterior, θs; kwargs...) =
    [check_move(m, post, θs; kwargs...) for m in s]

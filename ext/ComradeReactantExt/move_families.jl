# Traced forms of the move-family helpers and of the step loop of `mh_steps`, so that
# `mh_steps` compiles with a traced point, family data, step scales and random number
# generator.

const _TracedInt = Reactant.TracedRNumber{<:Integer}

Comrade._select(accept::Reactant.TracedRNumber{Bool}, x′, x) = ifelse.(accept, x′, x)

Comrade._block(x::Reactant.TracedRArray{T, 1}, start::_TracedInt, L::Integer) where {T} =
    Reactant.Ops.dynamic_slice(x, [start], [L])

function Comrade._with_block(x::Reactant.TracedRArray{T, 1}, start::_TracedInt, v) where {T}
    return Reactant.Ops.dynamic_update_slice(x, Reactant.promote_to(Reactant.TracedRArray{T, 1}, v), [start])
end

function Comrade._with_coordinate(x::Reactant.TracedRArray{T, 1}, i::_TracedInt, v) where {T}
    return Comrade._with_block(x, i, Reactant.Ops.fill(Reactant.promote_to(Reactant.TracedRNumber{T}, v), [1]))
end

function Comrade._stepped_members(member::Reactant.AnyTracedRArray, n)
    slot = Reactant.promote_to(Reactant.TracedRArray{Int, 1}, collect(eachindex(member)))
    return ifelse.(slot .<= n, member, zero(member))
end

Comrade._check_nsteps(::_TracedInt, nmax) = nothing
Comrade._check_start_density(::Reactant.TracedRNumber, fam) = nothing

function Comrade._family_draws(rng::Reactant.ReactantRNG, τ, m, n)
    member = min.(floor.(Int, rand(rng, Float64, n) .* m) .+ 1, m)
    return member, τ[member] .* randn(rng, Float64, n), log.(rand(rng, Float64, n))
end

# `accepted` holds 1.0 or 0.0. The loop runs `n` steps with `n` traced or plain. It works on a
# copy of `x`: the traced loop writes its final state into the arrays it carries, which would
# otherwise overwrite the caller's point.
function Comrade._family_steps(
        fam, logdensity, prior_delta, x::Reactant.AnyTracedRArray, ℓ, member, steps, logu, n
    )
    propose_at = (k, y, u) -> Comrade.propose(fam, k, y, u)
    invariant = Comrade.likelihood_invariant(fam)
    x = copy(x)
    ℓ = Reactant.promote_to(Reactant.TracedRNumber{Float64}, ℓ)
    logα = fill!(similar(steps), NaN)
    accepted = zero(steps)
    @trace track_numbers = false for s in 1:n
        x, ℓ, a, acc = Comrade._mh_step(
            propose_at, invariant, logdensity, prior_delta, x, ℓ,
            Comrade._rget(member, s), Comrade._rget(steps, s), Comrade._rget(logu, s)
        )
        Comrade.rsetindex!(logα, a, s)
        Comrade.rsetindex!(accepted, ifelse(acc, 1.0, 0.0), s)
    end
    return x, ℓ, logα, accepted
end

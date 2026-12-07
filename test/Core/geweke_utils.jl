# Geweke's (2004) joint-distribution test of the kernel a `MoveSampler` runs. Each of `ngeweke`
# replicates draws parameters from the prior and data from the model
# (`simulate_observation`), then alternates `geweke_steps` steps of the kernel with new data.
# The results are compared with fresh draws of parameters and data by two-sample KS tests at
# level `ks_alpha`. Data stored in a move is not rebuilt for the new data. A move that rarely
# moves passes untested, so check that `geweke_accept` is not near zero.

using LinearAlgebra: dot
import ComradeSamplers

"""
    geweke_test(move, post, θs; space = nothing, rng = Random.default_rng(), τ = 0.1,
                ngeweke, geweke_steps = 10, ncoords = 5, ks_alpha = 1e-3) -> NamedTuple

The test of `move` alone at step scale `τ`, on up to `ncoords` of the coordinates it changes
from the points `θs`, its direction of change and the log-likelihood. Returns `geweke`,
`geweke_critical` and `geweke_accept`. For a `StackedMove`, one result per member.
"""
function geweke_test(
        move, post::VLBIPosterior, θs; space = nothing, rng = Random.default_rng(), τ = 0.1,
        ngeweke, geweke_steps = 10, ncoords = 5, ks_alpha = 1.0e-3
    )
    view = CoordinateView(post, space)
    xs = [Comrade.inverse(view.tbase, θ) for θ in θs]
    d = Comrade._step_distribution(move)
    changed, direction = Comrade._first_change(move, Comrade.MoveBlocks(view, move), d, xs, rng, τ)
    ms = MoveSampler(post, (move,); space, initial_scale = τ)
    r = geweke_test(ms, view.tbase, Comrade._spread(changed, ncoords), [direction]; ngeweke, geweke_steps, ks_alpha, rng)
    return merge(r, (; geweke_accept = only(r.geweke_accept)))
end

geweke_test(s::StackedMove, post::VLBIPosterior, θs; kwargs...) =
    [geweke_test(m, post, θs; kwargs...) for m in s]

"""
    geweke_test(ms::MoveSampler, tpost; ngeweke, geweke_steps = 10, rng = Random.default_rng(),
                ncoords = 5, ks_alpha = 1e-3) -> NamedTuple

The test of one step of `ms` on the transformed posterior `tpost` at its initial step scales. For up to `ncoords` members of each
entry, it compares up to `ncoords` of the coordinates the member changes and the position
along the member's direction. `geweke_accept` holds one rate per entry.
"""
function geweke_test(
        ms::MoveSampler, tpost; ngeweke, geweke_steps = 10, rng = Random.default_rng(), ncoords = 5,
        ks_alpha = 1.0e-3
    )
    xs = prior_sample(rng, tpost, 10)
    moved = [
        let (changed, direction) = Comrade._first_change(
                    e.moves[k], e.blocks, Comrade.step_distribution(e.moves), xs, rng, e.initial_scale
                )
                Comrade._spread(changed, ncoords), direction
            end
            for e in ms.entries for k in Comrade._spread(1:length(e.moves), ncoords)
    ]
    idx = sort!(unique(reduce(vcat, first.(moved))))
    return geweke_test(ms, tpost, idx, collect(last.(moved)); ngeweke, geweke_steps, ks_alpha, rng)
end

# The test of one step of `ms` on `tbase` on the latent coordinates `idx`, the projections onto
# `dirs` and the log-likelihood; throws if a KS statistic exceeds the critical value.
function geweke_test(ms::MoveSampler, tbase, idx, dirs; ngeweke, geweke_steps, ks_alpha, rng)
    post = tbase.lpost
    isnothing(post.dataimg) || throw(
        ArgumentError("the joint-distribution test cannot simulate the image data of the posterior")
    )
    function with_data(θ)
        data = simulate_observation(rng, post, θ)
        return Comrade.setproperties(post, (; data, lklhds = map(Comrade.makelikelihood, data)))
    end
    accepted, proposed = zeros(Int, length(ms.entries)), zeros(Int, length(ms.entries))
    moved = map(1:ngeweke) do _
        θ = prior_sample(rng, post)
        state = ComradeSamplers.initialize(rng, tbase, ms, reshape(Comrade.inverse(tbase, θ), :, 1))
        X = ComradeSamplers.getparams(state)
        py = with_data(θ)
        for t in 1:geweke_steps
            t > 1 && (py = with_data(transform(tbase, vec(X))))
            X, state = ComradeSamplers.step(rng, Comrade.TransformedVLBIPosterior(py, tbase.transform), ms, state)
            stats = Tuple(ComradeSamplers.getstats(state))
            accepted .+= map(s -> sum(s.accepted), stats)
            proposed .+= map(s -> sum(s.proposed), stats)
        end
        x = vec(X)
        return vcat(x[idx], dot.(dirs, Ref(x)), Comrade.loglikelihood(py, transform(tbase, x)))
    end
    fresh = map(1:ngeweke) do _
        θ = prior_sample(rng, post)
        x = Comrade.inverse(tbase, θ)
        return vcat(x[idx], dot.(dirs, Ref(x)), Comrade.loglikelihood(with_data(θ), θ))
    end
    ks = [Comrade._ks_statistic(getindex.(moved, k), getindex.(fresh, k)) for k in eachindex(first(fresh))]
    crit = Comrade._ks_critical(ks_alpha, length(ks), ngeweke)
    all(<=(crit), ks) || error(
        "the kernel of $(join(map(e -> Comrade.move_name(e.moves), ms.entries), ", ")) does not " *
            "leave the posterior invariant: KS statistics $(round.(ks; digits = 3)) on " *
            "coordinates $idx, $(length(dirs)) move directions and the log-likelihood against " *
            "a critical value $(round(crit; digits = 3))"
    )
    geweke_accept = accepted ./ proposed
    return (; geweke = ks, geweke_critical = crit, geweke_accept)
end

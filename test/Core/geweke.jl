using Random
import Distributions as Dists

# Geweke joint-distribution tests (`check_move` with `ngeweke`, and `check_moveset`) of every
# move kind.

# `move` with the sign of its log-determinant flipped.
struct _FlippedLogdet{M} <: Comrade.AbstractMove
    move::M
end
Comrade.step_distribution(w::_FlippedLogdet) = Comrade.step_distribution(w.move)
Comrade.move_name(w::_FlippedLogdet) = "flipped_" * Comrade.move_name(w.move)
Comrade.likelihood_invariant(w::_FlippedLogdet) = Comrade.likelihood_invariant(w.move)
Comrade.updates(w::_FlippedLogdet) = Comrade.updates(w.move)
function Comrade.propose(w::_FlippedLogdet, blocks, read, step)
    new, ld = Comrade.propose(w.move, blocks, read, step)
    return new, -ld
end

# The random-walk `move` with its step shifted by `δ`, so its proposal is not symmetric.
struct _Drift{M} <: Comrade.AbstractMove
    move::M
    δ::Float64
end
Comrade.step_distribution(w::_Drift) = Comrade.step_distribution(w.move)
Comrade.move_name(w::_Drift) = "drift_" * Comrade.move_name(w.move)
Comrade.likelihood_invariant(w::_Drift) = Comrade.likelihood_invariant(w.move)
Comrade.updates(w::_Drift) = Comrade.updates(w.move)
Comrade.reads(w::_Drift) = Comrade.reads(w.move)
Comrade.propose(w::_Drift, blocks, read, u) = Comrade.propose(w.move, blocks, read, u + w.δ)

# A wide phase chain, so that its 2π sheet moves are accepted often enough to test.
@instrument function _geweke_instrument()
    return @jones begin
        lg ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = Exponential(0.1), τ = Exponential(2.0))))
        gp ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = 4.0, τ = 2.0)); refant = SEFDReference(0.0))
        return SingleStokesGain(exp(complex(lg, gp)))
    end
end

# A phase chain with fitted hyperparameters and SEFD referencing. The τ prior spans
# correlation times both shorter and longer than the scan gaps.
@instrument function _geweke_sefd_instrument()
    return @jones begin
        gp ~ ArrayPrior(
            GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = Exponential(1.0), τ = Dists.LogNormal(log(0.02), 1.0)));
            refant = SEFDReference(0.0)
        )
        return SingleStokesGain(exp(complex(0.0, gp)))
    end
end

_noisier(d, k) = Comrade.EHTObservationTable{Comrade.datumtype(d)}(
    Comrade.measurement(d), k .* Comrade.noise(d), Comrade.arrayconfig(d)
)

# Every statistic is under the critical value and every move was accepted at least sometimes.
_passes(r) = all(<=(r.geweke_critical), r.geweke) && all(>(0.05), r.geweke_accept)

@testset "joint-distribution test of moves" begin
    sp = Comrade.PT.StdNormal()
    kw = (; ngeweke = 1000, geweke_steps = 20)

    @testset "toy sky: $(Comrade._space_name(space))" for space in (nothing, sp)
        _, vis, _, _, _ = load_data()
        prior = (
            a = Dists.LogNormal(0.0, 0.3), b = Dists.LogNormal(0.0, 0.3),
            c = Dists.Uniform(0.2, 5.0), φ = Dists.Normal(0.0, 3.0),
        )
        # total S/N of about 12: the likelihood shapes the posterior but still allows
        # large steps for the non-invariant moves
        g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
        post = VLBIPosterior(SkyModel(_moves_toy_sky, prior, g), _noisier(vis, 1000.0))
        rng = Random.Xoshiro(41)
        θs = [prior_sample(rng, post) for _ in 1:2]
        view = CoordinateView(post, space)
        ab = CompensatedMove(
            "a_b", view, @optic(_.sky.a), @optic(_.sky.b),
            (vb, old, new, read) -> vb * Comrade.value(old) / Comrade.value(new);
            likelihood_invariant = true
        )
        rw = CompensatedMove("a_rw", view, @optic(_.sky.a), @optic(_.sky.b), (vb, old, new, read) -> vb)
        @test _passes(check_move(ab, post, θs; space, rng, τ = 0.3, kw...))
        @test _passes(check_move(rw, post, θs; space, rng, kw...))
        @test _passes(check_move(_SheetToy(), post, θs; space, rng, kw...))
        @test_throws "is not reversed by its reverse step" check_move(_Drift(rw, 0.05), post, θs; space, rng)
        @test_throws "does not leave the posterior invariant" check_move(_Drift(rw, 0.05), post, θs; space, rng, rtol = Inf, kw...)
    end

    @testset "stacked moves: $(Comrade._space_name(space))" for space in (nothing, sp)
        _, vis, _, _, _ = load_data()
        g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
        post = VLBIPosterior(SkyModel(_moves_toy_sky, _stack_prior(), g), _noisier(vis, 1000.0))
        rng = Random.Xoshiro(47)
        θs = [prior_sample(rng, post) for _ in 1:2]
        prod = StackedMove([_ProductMove(1, 2), _ProductMove(3, 1)])
        walk = StackedMove([_WalkMove(1), _WalkMove(4)])
        @test all(_passes, check_move(prod, post, θs; space, rng, τ = 0.3, kw...))
        @test all(_passes, check_move(walk, post, θs; space, rng, kw...))
    end

    post = VLBIPosterior(_moves_gm_sky(), _geweke_instrument(), _moves_gm_data())
    rng = Random.Xoshiro(43)
    θs = [prior_sample(rng, post) for _ in 1:2]
    @testset "chain moves: $(Comrade._space_name(space))" for space in (nothing, sp)
        view = CoordinateView(post, space)
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        @test _passes(check_move(fg, post, θs; space, rng, kw...))
        # A sheet on its correct branch rarely moves, so its acceptance has no floor.
        r = check_move(phase_sheet_moves(view, @optic(_.instrument.gp))[2], post, θs; space, rng, kw...)
        @test all(<=(r.geweke_critical), r.geweke)
    end

    @testset "chain hyperparameters and MoveSet: $(Comrade._space_name(space))" for space in (nothing, sp)
        view = CoordinateView(post, space)
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        hm = chain_hyper_moves(view, @optic(_.instrument.lg))
        @testset "member $k" for k in (1, length(hm))
            @test _passes(check_move(hm[k], post, θs; space, rng, τ = 0.5, kw...))
        end
        sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
        @test _passes(
            check_moveset(
                MoveSet(
                    post, (fg, sheet, hm); space, rounds = [2, 1, 1],
                    initial_scale = [0.05, nothing, 0.5]
                ); rng, kw...
            )
        )
    end
    vs = CoordinateView(post, sp)
    fgs = flux_gain_move(vs; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
    hm = chain_hyper_moves(vs, @optic(_.instrument.lg))
    @test_throws "ngeweke must be positive" check_moveset(MoveSet(post, (fgs,); space = sp); ngeweke = 0)

    rpost = VLBIPosterior(_moves_gm_sky(), _geweke_sefd_instrument(), _moves_gm_data())
    rview = CoordinateView(rpost, sp)
    rθs = [prior_sample(rng, rpost) for _ in 1:2]
    rhm = chain_hyper_moves(rview, @optic(_.instrument.gp))
    @testset "SEFD-referenced chain: member $k" for k in (1, length(rhm))
        m = rhm[k]
        @test _passes(check_move(m, rpost, rθs; space = sp, rng, τ = 0.5, kw...))
    end

    @testset "broken moves fail" begin
        @test_throws "does not leave the posterior invariant" check_move(
            _FlippedLogdet(first(hm)), post, θs; space = sp, rng, τ = 0.5, logdet_atol = Inf, kw...
        )
        @test_throws "does not leave the posterior invariant" check_move(
            _Drift(fgs, 0.025), post, θs; space = sp, rng, τ = 0.05, rtol = Inf, kw...
        )
        liar = CompensatedMove("liar", vs, @optic(_.sky.f1), @optic(_.instrument.lg), (vb, old, new, read) -> vb; likelihood_invariant = true)
        @test_throws "the kernel of liar does not leave the posterior invariant" check_move(liar, post, θs; space = sp, rng, rtol = Inf, kw...)
    end
end

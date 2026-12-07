using LinearAlgebra
using Random
import Distributions as Dists
using Distributions: Exponential
using VLBIFiles

# Toy skies: the flux depends on `a * b` (and `a * c`) only, and the shift on `φ` only through
# `cos φ`, `sin φ`.
function _moves_toy_sky(θ, meta)
    g = stretched(Gaussian(), μas2rad(20.0), μas2rad(20.0))
    return (θ.a * θ.b * θ.c) * shifted(g, μas2rad(5.0) * cos(θ.φ), μas2rad(5.0) * sin(θ.φ))
end

struct _SheetToy <: Comrade.AbstractMove end
Comrade.step_distribution(::_SheetToy) = SignStep()
Comrade.move_name(::_SheetToy) = "sheet"
Comrade.likelihood_invariant(::_SheetToy) = true
Comrade.updates(::_SheetToy) = (@optic(_.sky.φ),)
Comrade.propose(::_SheetToy, (b,), read, s) = (Comrade.latent(b, Comrade.value(b) + 2π * s),), 0.0

struct _BadStep <: Comrade.AbstractMove end
Comrade.step_distribution(::_BadStep) = :gaussian
Comrade.move_name(::_BadStep) = "badstep"

using Comrade: Samplers

# The first state of the sampler `s` on the single chain `x`; `τ` replaces the step scales of
# its first entry.
function _move_state(s, tpost, x; τ = nothing)
    st = Samplers.initialize(Random.Xoshiro(0), tpost, s, reshape(x, :, 1))
    return isnothing(τ) ? st : Comrade.setproperties(st, (; τ = (float.(τ),)))
end

@testset "Comrade re-exports the sky-model modify" begin
    @test Comrade.modify === VLBISkyModels.modify
end

@testset "moves" begin
    _, vis, _, _, _ = load_data()
    prior = (
        a = Dists.LogNormal(0.0, 0.3), b = Dists.LogNormal(0.0, 0.3),
        c = Dists.Uniform(0.2, 5.0), φ = Dists.Normal(0.0, 3.0),
    )
    g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
    post = VLBIPosterior(SkyModel(_moves_toy_sky, prior, g), vis)
    sp = Comrade.PT.StdNormal()
    rng = Random.Xoshiro(3)
    θs = [prior_sample(rng, post) for _ in 1:3]

    @testset "coordinate view: $(Comrade._space_name(space))" for space in (nothing, sp)
        view = CoordinateView(post, space)
        @test Comrade.space(view) === space
        sky(k) = Comrade.PropertyLens(k) ∘ @optic(_.sky)
        @test [Comrade.coords(view, sky(k)) for k in (:a, :b, :c, :φ)] == [1:1, 2:2, 3:3, 4:4]
        x = Comrade.inverse(view.tbase, θs[1])
        for k in (:a, :b, :c, :φ)
            v = Comrade.value(view, x, sky(k))
            @test v ≈ θs[1].sky[k]
            @test Comrade.latent(view, sky(k), v) ≈ x[Comrade.coords(view, sky(k))]
        end
        @test Comrade.value(view, x, @optic(_.sky)).b ≈ θs[1].sky.b
        @test_throws "no parameter d in _.sky; found [:a, :b, :c, :φ]" Comrade.coords(view, @optic(_.sky.d))
        @test_throws "a parameter is named by an optic of field names" Comrade.coords(view, (:sky, :a))
        @test_throws "is a" Comrade.coords(view, @optic(_.sky.a.x))
    end
    @test_throws "moves act in the flat or StdNormal latent space" CoordinateView(post, Comrade.PT.StdUniform())

    # b ↦ b a / a′ keeps a b fixed; a log-normal b has an affine latent in both spaces, so
    # the latent map is a shift with unit Jacobian
    ab(view) = CompensatedMove(
        "a_b", view, @optic(_.sky.a), @optic(_.sky.b),
        (vb, old, new, read) -> vb * Comrade.value(old) / Comrade.value(new);
        likelihood_invariant = true
    )
    @testset "compensated move: $(Comrade._space_name(space))" for space in (nothing, sp)
        m = ab(CoordinateView(post, space))
        @test Comrade.step_distribution(m) == NormalStep()
        r = check_move(m, post, θs; space, rng, τ = 0.3, nprior = 400)
        @test r.reversal < 1.0e-12 && r.logdet < 1.0e-6
        @test length(r.ks) == 2 && all(<=(r.ks_critical), r.ks)
    end

    # c ↦ c a / a′ for a uniform c: in the flat (logit) space the Jacobian is not one
    view = CoordinateView(post)
    lo, hi = 0.2, 5.0
    ac(logdet) = CompensatedMove(
        "a_c", view, @optic(_.sky.a), @optic(_.sky.c),
        (vc, old, new, read) -> vc * Comrade.value(old) / Comrade.value(new);
        logdet, likelihood_invariant = true
    )
    function ac_logdet(vc, old, new, read)
        r = Comrade.value(old) / Comrade.value(new)
        c′ = vc * r
        return log(r) + log((vc - lo) * (hi - vc)) - log((c′ - lo) * (hi - c′))
    end
    θc = [merge(θ, (; sky = merge(θ.sky, (; c = 1.0 + 0.5 * k)))) for (k, θ) in enumerate(θs)]
    @test check_move(ac(ac_logdet), post, θc; rng, τ = 0.01).logdet < 1.0e-6
    @test_throws "reports logdet = 0.0, but the finite-difference Jacobian" check_move(ac((vc, old, new, read) -> 0.0), post, θc; rng, τ = 0.01)

    @testset "discrete move: $(Comrade._space_name(space))" for space in (nothing, sp)
        r = check_move(_SheetToy(), post, θs; space, rng, nprior = 400)
        @test r.logdet < 1.0e-6
        @test only(r.ks) <= r.ks_critical
    end

    # each property fails with its own message
    a_only = CompensatedMove("a_only", view, @optic(_.sky.a), @optic(_.sky.b), (vb, old, new, read) -> vb; likelihood_invariant = true)
    @test Comrade.likelihood_invariant(a_only)
    @test_throws "move a_only changed the log-likelihood" check_move(a_only, post, θs; rng)
    rwa = CompensatedMove("rw", view, @optic(_.sky.a), @optic(_.sky.b), (vb, old, new, read) -> vb)
    @test !Comrade.likelihood_invariant(rwa)
    @test check_move(rwa, post, θs; rng, nprior = 400).loglikelihood == 0
    skew = CompensatedMove(
        "skew", view, @optic(_.sky.a), @optic(_.sky.b),
        (vb, old, new, read) -> vb * exp(Comrade.value(old) - 1)
    )
    @test_throws "move skew is not reversed by its reverse step" check_move(skew, post, θs; rng)
    # a random walk that does not leave the prior invariant: it moves `a` but ignores the
    # log-determinant of the b rescaling it makes
    biased = CompensatedMove(
        "biased", view, @optic(_.sky.a), @optic(_.sky.b), (vb, old, new, read) -> vb .* 1.0;
        logdet = (vb, old, new, read) -> 2 * (only(Comrade.latent(new)) - only(Comrade.latent(old)))
    )
    @test_throws "move biased reports logdet" check_move(biased, post, θs; rng)
    @test_throws "does not leave the prior invariant" check_move(
        biased, post, θs; rng, τ = 0.3, logdet_atol = Inf, nprior = 400, nsteps = 50
    )

    @test_throws "updates (@o _.sky.a) and (@o _.sky), which share latent coordinates" CompensatedMove("x", view, @optic(_.sky.a), @optic(_.sky), identity)
    @test_throws "move badstep updates no parameter" Comrade.MoveBlocks(view, _BadStep())
    # a move reading a parameter it does not update
    ra = CompensatedMove(
        "read_a", view, @optic(_.sky.b), @optic(_.sky.c), (vc, old, new, (a,)) -> vc + Comrade.value(a) * 0;
        reads = (@optic(_.sky.a),)
    )
    @test check_move(ra, post, θs; rng).reversal < 1.0e-12
    @test_throws "index 2 is outside" CompensatedMove("x", view, @optic(_.sky.a), @optic(_.sky.b), identity; index = 2)
    @test_throws "the initial_scale of move x must be positive, got 0" MoveSampler(
        post, (CompensatedMove("x", view, @optic(_.sky.a), @optic(_.sky.b), identity),); initial_scale = 0
    )
    @test_throws "the step distribution of move badstep is a Symbol" MoveSampler(post, (_BadStep(),))
    @test_throws "the step distribution of move badstep is a Symbol" check_move(_BadStep(), post, θs)
end

# Adds `u` to sky coordinate `ishift` and `-u/2` to the two from `bstart` on. When the three
# coordinates are the latents of log-normal parameters with a common σ, the product of the
# three parameters is unchanged.
struct _ProductMove{I} <: Comrade.AbstractMove
    ishift::I
    bstart::I
end
Comrade.step_distribution(::_ProductMove) = NormalStep()
Comrade.likelihood_invariant(::_ProductMove) = true
Comrade.updates(::_ProductMove) = (@optic(_.sky),)
function Comrade.propose(m::_ProductMove, (b,), read, u)
    x = Comrade.latent(b)
    x′ = Comrade._with_coordinate(x, m.ishift, Comrade._rget(x, m.ishift) + u)
    x′ = Comrade._with_coordinate(x′, m.bstart, Comrade._rget(x, m.bstart) - u / 2)
    return (Comrade._with_coordinate(x′, m.bstart + 1, Comrade._rget(x, m.bstart + 1) - u / 2),), 0.0
end

# Adds `u + δ` to sky coordinate `i`; only `δ = 0` is reversible.
struct _WalkMove{I, T} <: Comrade.AbstractMove
    i::I
    δ::T
end
_WalkMove(i) = _WalkMove(i, 0.0)
Comrade.step_distribution(::_WalkMove) = NormalStep()
Comrade.updates(::_WalkMove) = (@optic(_.sky),)
function Comrade.propose(m::_WalkMove, (b,), read, u)
    x = Comrade.latent(b)
    return (Comrade._with_coordinate(x, m.i, Comrade._rget(x, m.i) + u + m.δ),), 0.0
end

# Adds `2π s` to the phase `φ`, which the sky reads through `cos φ` and `sin φ`.
struct _FlipMove <: Comrade.AbstractMove end
Comrade.step_distribution(::_FlipMove) = SignStep()
Comrade.likelihood_invariant(::_FlipMove) = true
Comrade.updates(::_FlipMove) = Comrade.updates(_SheetToy())
Comrade.propose(m::_FlipMove, blocks, read, s) = Comrade.propose(_SheetToy(), blocks, read, s)

_stack_prior() = (
    a = Dists.LogNormal(0.0, 0.3), b = Dists.LogNormal(0.0, 0.3),
    c = Dists.LogNormal(0.0, 0.3), φ = Dists.Normal(0.0, 3.0),
)

@testset "stacked moves" begin
    x = collect(1.0:5.0)
    @test Comrade._with_coordinate(x, Int32(5), 0.0) == [1.0, 2.0, 3.0, 4.0, 0.0] && x == 1:5

    _, vis, _, _, _ = load_data()
    g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
    post = VLBIPosterior(SkyModel(_moves_toy_sky, _stack_prior(), g), vis)
    sp = Comrade.PT.StdNormal()
    rng = Random.Xoshiro(5)
    θs = [prior_sample(rng, post) for _ in 1:3]
    prod = StackedMove([_ProductMove(1, 2), _ProductMove(3, 1)])
    walk = StackedMove([_WalkMove(1), _WalkMove(4)])
    sflip = StackedMove([_FlipMove()])
    @test Comrade.step_distribution(sflip) === SignStep()

    @testset "check_move per member: $(Comrade._space_name(space))" for space in (nothing, sp)
        r = check_move(prod, post, θs; space, rng, τ = 0.3, nprior = 400)
        @test length(r) == 2
        @test all(m -> m.reversal < 1.0e-12 && m.logdet < 1.0e-6, r)
        @test all(m -> length(m.ks) == 3 && all(<=(m.ks_critical), m.ks), r)
        r = check_move(walk, post, θs; space, rng, nprior = 400)
        @test length(r) == 2 && all(m -> only(m.ks) <= m.ks_critical, r)
    end
    @test_throws "move _ProductMove changed the log-likelihood" check_move(
        StackedMove([_ProductMove(1, 3)]), post, θs; rng
    )
    @test_throws "move _WalkMove is not reversed by its reverse step" check_move(
        StackedMove([_WalkMove(1, 0.1)]), post, θs; rng
    )

    @testset "MoveSampler steps: $(Comrade._space_name(space))" for space in (nothing, sp)
        tpost = isnothing(space) ? asflat(post) : Comrade.transport_to(post, space)
        x0 = Comrade.inverse(tpost, θs[1])
        mp = MoveSampler(post, (prod,); space, sweeps = 100, keep_steps = true)
        st0 = _move_state(mp, tpost, x0; τ = [0.2, 0.3])
        Θ1, st1 = Samplers.step(Random.Xoshiro(1), tpost, mp, st0)
        r = only(Samplers.getstats(st1)).per_step
        @test keys(r) == (:logα, :accepted) && size(r.logα) == size(r.accepted) == (2, 100, 1)
        @test any(r.accepted) && !all(r.accepted)
        @test vec(Θ1) != x0 && st1.τ === st0.τ && st1.adapted == 0
        @test Comrade.loglikelihood(post, transform(tpost, vec(Θ1))) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        @test Θ1 === st0.θ  # a step writes into the state it is given
        @test Samplers.step(Random.Xoshiro(1), tpost, mp, _move_state(mp, tpost, x0; τ = [0.2, 0.3]))[1] == Θ1

        # `mh_step` makes the steps of `run_sweeps` one at a time from the same numbers
        for s in (prod, walk)
            b = Comrade.MoveBlocks(CoordinateView(tpost), s)
            steps, logu = Comrade.step_draws(s, Random.Xoshiro(5), [0.2, 0.3], 15, 1)
            xs, st = Comrade.run_sweeps(tpost, s, b, x0, steps[:, :, 1], logu[:, :, 1], 15)
            invariant = Comrade.likelihood_invariant(s)
            x, lp = x0, invariant ? 0.0 : logdensityof(tpost, x0)
            for i in 1:30
                x, lp, a, acc = mh_step(tpost, s[mod1(i, 2)], b, x, steps[i], logu[i], lp)
                @test isequal(a, st.logα[i]) && acc == st.accepted[i]
            end
            @test x == xs
            @test isequal(
                mh_step(tpost, s[2], b, x0, 0.1, -1.0),
                mh_step(tpost, s[2], b, x0, 0.1, -1.0, invariant ? 0.0 : logdensityof(tpost, x0))
            )
            x00 = Comrade.run_sweeps(tpost, s, b, x0, steps[:, :, 1], logu[:, :, 1], 0)[1]
            @test x00 == x0 && x00 !== x0
        end

        # `log α` of an invariant move, from the prior alone, is the change in the full log
        # density; the walk's comes from the full log density
        for s in (prod, walk)
            ms1 = MoveSampler(post, (s,); space, initial_scale = 0.3, keep_steps = true)
            _, s1 = Samplers.step(Random.Xoshiro(2), tpost, ms1, _move_state(ms1, tpost, x0))
            steps, _ = Comrade.step_draws(s, Random.Xoshiro(2), [0.3, 0.3], 1, 1)
            x′, _ = Comrade.propose_point(s[1], only(ms1.entries).blocks, x0, first(steps))
            ℓ0 = Comrade.logdensityof(tpost, x0)
            @test first(only(Samplers.getstats(s1)).per_step.logα) ≈ Comrade.logdensityof(tpost, x′) - ℓ0 atol = 1.0e-9 * abs(ℓ0)
        end
        mw = MoveSampler(post, (walk,); space, sweeps = 25, initial_scale = 0.05)
        Θw, sw = Samplers.step(Random.Xoshiro(3), tpost, mw, _move_state(mw, tpost, x0))
        @test sum(only(Samplers.getstats(sw)).accepted) > 0 && vec(Θw) != x0

        # a single move runs as a stack of one member
        sa = MoveSampler(post, (_ProductMove(1, 2),); space, sweeps = 3, keep_steps = true)
        sb = MoveSampler(post, (StackedMove([_ProductMove(1, 2)]),); space, sweeps = 3, keep_steps = true)
        xa, ta = Samplers.step(Random.Xoshiro(4), tpost, sa, _move_state(sa, tpost, x0))
        xb, tb = Samplers.step(Random.Xoshiro(4), tpost, sb, _move_state(sb, tpost, x0))
        @test xa == xb && isequal(values(ta.stats), values(tb.stats)) && size(only(ta.stats).per_step.logα) == (1, 3, 1)

        # sign steps have no scale to adapt
        mf = MoveSampler(post, (sflip,); space, sweeps = 50)
        sf0 = _move_state(mf, tpost, x0)
        Θf, sf = Samplers.step_warmup(Random.Xoshiro(2), tpost, mf, sf0)
        @test 0 < only(only(Samplers.getstats(sf)).accepted) < 50
        cv = CoordinateView(tpost)
        turns = (Comrade.value(cv, vec(Θf), @optic(_.sky.φ)) - Comrade.value(cv, x0, @optic(_.sky.φ))) / 2π
        @test isapprox(turns, round(turns); atol = 1.0e-8) && Θf[1:3] == x0[1:3]
        @test sf.τ === sf0.τ && all(isnan, only(sf.τ)) && sf.adapted == 1
    end
    # The acceptance of an invariant move never reads the likelihood, so prior draws moved by
    # the sampler stay prior draws on the coordinates it changes.
    tstd = Comrade.transport_to(post, sp)
    if LONG_MOVE_TESTS
        mpp = MoveSampler(post, (prod,); space = sp, sweeps = 5, initial_scale = 1.0)
        prng = Random.Xoshiro(31)
        nd = 300
        sp3 = Samplers.initialize(prng, tstd, mpp, randn(prng, Comrade.dimension(tstd), nd))
        for _ in 1:3
            _, sp3 = Samplers.step(prng, tstd, mpp, sp3)
        end
        moved = collect(eachcol(sp3.θ[1:3, :]))
        fresh = [randn(prng, 3) for _ in 1:nd]
        crit = Comrade._ks_critical(1.0e-3, 3, nd)
        @test all(i -> Comrade._ks_statistic(getindex.(moved, i), getindex.(fresh, i)) <= crit, 1:3)
    end

    @testset "step-scale adaptation" begin
        e2 = only(MoveSampler(post, (prod,); space = sp, sweeps = 2).entries)
        logα = reshape([0.0 NaN; -Inf -Inf], 2, 2, 1)
        @test Comrade.adapt_scale(e2, fill(0.1, 2), (; logα), 0) ≈ 0.1 .* [exp(0.55), exp(-0.45)] .* exp(-0.45 / 2^0.6)
        e1 = only(MoveSampler(post, (prod,); space = sp).entries)
        @test Comrade.adapt_scale(e1, fill(0.1, 2), (; logα = reshape([0.0, -Inf], 2, 1, 1)), 3) ≈ 0.1 .* exp.([0.55, -0.45] ./ 4^0.6)
        # the acceptance probability is averaged over chains
        @test Comrade.adapt_scale(e1, fill(0.1, 2), (; logα = cat([0.0; -Inf;;], [-Inf; -Inf;;]; dims = 3)), 0) ≈ 0.1 .* exp.([0.5, 0.0] .- 0.45)
        @test Comrade.adapt_scale(e1, fill(9.9, 2), (; logα = zeros(2, 1, 1)), 0) == fill(10.0, 2)

        # from too large a scale, warmup shrinks every member's scale; the latent prior is
        # N(0, I), so the scales settle near 2
        mp = MoveSampler(post, (prod,); space = sp, sweeps = 25, initial_scale = 8.0)
        st = _move_state(mp, tstd, Comrade.inverse(tstd, θs[2]))
        for _ in 1:20
            _, st = Samplers.step_warmup(rng, tstd, mp, st)
        end
        @test st.adapted == 20 && all(τ -> 0.5 < τ < 5.0, only(st.τ))
    end
end

# A small model with a gain log-amplitude chain `lg` (fitted OU hyperparameters) and a
# real-line phase chain `gp` with a reference site: V = f1 · gᵢ conj(gⱼ) · Gaussian.
_moves_gm_data() = extract_table(
    VLBIFiles.load(VLBIFiles.UVData, joinpath(@__DIR__, "..", "test_data.uvfits")),
    Visibilities(; time_average = VLBI.GapBasedScans())
)
function _moves_gm_sky()
    tm(θ, meta) = θ.f1 * stretched(Gaussian(), θ.σ1, θ.σ1)
    prior = (f1 = VLBIUniform(0.5, 1.5), σ1 = VLBIUniform(μas2rad(10.0), μas2rad(40.0)))
    return SkyModel(tm, prior, imagepixels(μas2rad(150.0), μas2rad(150.0), 16, 16))
end
@instrument function _moves_gm_instrument()
    return @jones begin
        lg ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = Exponential(0.1), τ = Exponential(2.0))))
        gp ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = 0.5, τ = 2.0)); refant = SEFDReference(0.0))
        return SingleStokesGain(exp(complex(lg, gp)))
    end
end
@instrument function _moves_wrapped_instrument()
    return @jones begin
        gp ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), WrappedOrnsteinUhlenbeck(σ = 0.5, τ = 2.0)); refant = SEFDReference(0.0))
        return SingleStokesGain(exp(complex(0.0, gp)))
    end
end

# Updates `a` and `b`, which may overlap; adds `u` to the first coordinate of `a`.
struct _TwiceMove{O, P} <: Comrade.AbstractMove
    a::O
    b::P
end
Comrade.step_distribution(::_TwiceMove) = NormalStep()
Comrade.move_name(::_TwiceMove) = "twice"
Comrade.likelihood_invariant(::_TwiceMove) = true
Comrade.propose(m::_TwiceMove, (a, b), read, u) = (Comrade.latent(a) .+ u, Comrade.latent(b)), 0.0

@testset "chain moves and MoveSampler" begin
    post = VLBIPosterior(_moves_gm_sky(), _moves_gm_instrument(), _moves_gm_data())
    sp = Comrade.PT.StdNormal()
    rng = Random.Xoshiro(11)
    θs = [prior_sample(rng, post) for _ in 1:2]

    @testset "chain moves: $(Comrade._space_name(space))" for space in (nothing, sp)
        view = CoordinateView(post, space)
        sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
        fixed = Comrade._fixed_chain_points(view, @optic(_.instrument.gp))
        @test any(fixed) && length(sheet) == count(!, fixed) && all(m -> iszero(m.mask[fixed]), sheet)
        hm = chain_hyper_moves(view, @optic(_.instrument.lg))
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        for (m, τ) in ((sheet[1], 0.1), (hm[1], 0.3), (fg, 0.1))
            r = check_move(m, post, θs; space, rng, τ, nprior = LONG_MOVE_TESTS ? 300 : 0)
            @test r.logdet < 1.0e-6
        end
        # a sheet shifted off its branch is moved back
        m = sheet[2]
        b = Comrade.MoveBlocks(view, m)
        x = Comrade.inverse(view.tbase, θs[1])
        shifted, _ = Comrade.propose_point(m, b, x, 1.0)
        @test Comrade.prior_change(b, shifted, x) > 10
        mb = MoveSampler(post, (m,); space, sweeps = 30)
        back, _ = Samplers.step(Random.Xoshiro(12), view.tbase, mb, _move_state(mb, view.tbase, shifted))
        @test vec(back) ≈ x
    end
    @test_throws "is not a Gauss–Markov chain term with fitted hyperparameters" chain_hyper_moves(CoordinateView(post), @optic(_.instrument.gp))
    wrapped = VLBIPosterior(_moves_gm_sky(), _moves_wrapped_instrument(), _moves_gm_data())
    @test_throws "may be wrapped" phase_sheet_moves(CoordinateView(wrapped), @optic(_.instrument.gp))
    ou = OrnsteinUhlenbeck(σ = Exponential(0.1), τ = Exponential(2.0))
    cins = InstrumentModel(SingleStokesGain(x -> exp(x.lg)), (; lg = ArrayPrior(GaussMarkovSitePrior(ScanSeg(), ou; centered = true))))
    cpost = VLBIPosterior(_moves_gm_sky(), cins, _moves_gm_data())
    @test_throws "is not a non-centered real-line chain" chain_hyper_moves(CoordinateView(cpost), @optic(_.instrument.lg))
    @test_throws "power must be positive" flux_gain_move(CoordinateView(post); flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg), power = 0)

    @testset "prior change over the changed parameters" begin
        view = CoordinateView(post)
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        hm = chain_hyper_moves(view, @optic(_.instrument.lg))
        sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
        @test Comrade.updates(fg) == (@optic(_.sky.f1), @optic(_.instrument.lg))
        @test Comrade.updates(_SheetToy()) == (@optic(_.sky.φ),)
        tflat = view.tbase
        x = Comrade.inverse(tflat, θs[1])
        logprior(x) = last(Comrade.latent_pfwd_and_logdensity(tflat.transform, x))
        for (m, u) in ((fg, 0.1), (hm[1], 0.1), (sheet[1], 1.0))
            b = Comrade.MoveBlocks(view, m)
            x′, _ = Comrade.propose_point(m, b, x, u)
            @test Comrade.prior_change(b, x, x′) ≈ logprior(x′) - logprior(x) rtol = 1.0e-10
        end
        # each updated parameter contributes the change in its own prior term
        two = _TwiceMove(@optic(_.sky.f1), @optic(_.sky.σ1))
        b2 = Comrade.MoveBlocks(view, two)
        @test length(b2.terms) == 2
        x′, _ = Comrade.propose_point(two, b2, x, 0.1)
        @test Comrade.prior_change(b2, x, x′) ≈ logprior(x′) - logprior(x) rtol = 1.0e-10
        @test_throws "move twice updates (@o _.sky.f1) and (@o _.sky), which share latent coordinates" MoveSampler(
            post, (_TwiceMove(@optic(_.sky.f1), @optic(_.sky)),)
        )
    end

    @testset "MoveSampler" begin
        view = CoordinateView(post)
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
        ms = MoveSampler(post, (fg, sheet); sweeps = [5, 3], initial_scale = [0.05, nothing])
        tflat = asflat(post)
        x0 = Comrade.inverse(tflat, θs[1])
        X0 = reshape(x0, :, 1)
        st0 = Samplers.initialize(Random.Xoshiro(0), tflat, ms, X0)
        @test Samplers.getparams(st0) == X0 && Samplers.getparams(st0) !== X0
        @test st0.τ[1] == [0.05] && all(isnan, st0.τ[2]) && st0.adapted == 0
        @test keys(Samplers.getstats(st0)) == (:flux_gain, Symbol("phase_sheet[gp]"))
        @test all(s -> iszero(s.proposed) && iszero(s.accepted) && iszero(s.sum_accept_prob), Samplers.getstats(st0))
        X0 = copy(Samplers.getparams(st0))
        Θ1, st1 = Samplers.step_warmup(Random.Xoshiro(1), tflat, ms, st0)
        @test Θ1 != X0 && st1.adapted == 1
        s = Samplers.getstats(st1)
        @test s[1].proposed == [5] && s[2].proposed == fill(3, length(sheet))
        @test st1.τ[1] != [0.05] && st1.τ[2] === st0.τ[2]
        # the likelihood is invariant under both moves
        @test Comrade.loglikelihood(post, transform(tflat, vec(Θ1))) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        # scales are frozen outside warmup
        Θ2, st2 = Samplers.step(Random.Xoshiro(2), tflat, ms, st1)
        @test st2.τ === st1.τ && st2.adapted == 1
        @test occursin(Regex("flux_gain\\s*│\\s*\\d+\\s*│\\s*5\\s*│"), move_table(ms, st2))
        st3 = Samplers.setparams!!(tflat, st2, X0)
        @test Samplers.getparams(st3) == X0 && Samplers.getparams(st3) !== X0 && st3.τ === st2.τ
        @test_throws "the chains have size ($(length(x0)), 2); the move state holds ($(length(x0)), 1)" Samplers.setparams!!(tflat, st3, hcat(X0, X0))
        Samplers.test_interface(Random.Xoshiro(5), tflat, ms, hcat(x0, x0))
        @test Samplers.warmup_done(ms, st2)
        # a step that accepts nothing leaves the chains unchanged
        never = CompensatedMove(
            "never", view, @optic(_.sky.f1), @optic(_.instrument.lg), (v, old, new, read) -> v;
            logdet = (vb, old, new, read) -> -Inf
        )
        mn = MoveSampler(post, (never,))
        @test Samplers.step(Random.Xoshiro(7), tflat, mn, _move_state(mn, tflat, x0))[1] == reshape(x0, :, 1)

        # StdNormal: invariant moves are accepted without the likelihood
        vs = CoordinateView(post, sp)
        hm = chain_hyper_moves(vs, @optic(_.instrument.lg))
        fgs = flux_gain_move(vs; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        mss = MoveSampler(post, (fgs, hm); space = sp, sweeps = [4, 3])
        tstd = Comrade.transport_to(post, sp)
        ss = _move_state(mss, tstd, Comrade.inverse(tstd, θs[1]))
        accepted = [0, 0]
        for k in 1:5
            _, ss = Samplers.step_warmup(Random.Xoshiro(20 + k), tstd, mss, ss)
            accepted .+= [sum(x.accepted) for x in Samplers.getstats(ss)]
        end
        @test all(>(0), accepted)
        @test length(ss.τ[2]) == length(hm) && all(!=(0.1), ss.τ[2])
        θe = transform(tstd, vec(ss.θ))
        @test Comrade.loglikelihood(post, θe) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        @test θe.instrument.lg.hyperparams != θs[1].instrument.lg.hyperparams
        if LONG_MOVE_TESTS
            # The acceptance never reads the likelihood, so prior draws moved by the sampler
            # stay prior draws on the stepped hyperparameter coordinates.
            msp = MoveSampler(post, (hm,); space = sp, sweeps = 10, initial_scale = 1.0)
            idx = Comrade.coords(vs, @optic(_.instrument.lg))[[m.shift for m in hm]]
            prng = Random.Xoshiro(31)
            nd = 300
            sp3 = Samplers.initialize(prng, tstd, msp, randn(prng, Comrade.dimension(tstd), nd))
            naccepted = 0
            for _ in 1:3
                _, sp3 = Samplers.step(prng, tstd, msp, sp3)
                naccepted += sum(only(Samplers.getstats(sp3)).accepted)
            end
            @test naccepted > 0
            moved = collect(eachcol(sp3.θ[idx, :]))
            fresh = [randn(prng, length(idx)) for _ in 1:nd]
            crit = Comrade._ks_critical(1.0e-3, length(idx), nd)
            @test all(i -> Comrade._ks_statistic(getindex.(moved, i), getindex.(fresh, i)) <= crit, eachindex(idx))
        end

        @test isnothing(Comrade._check_std_density(vs))
        @test_throws "the StdNormal log density is not the log-likelihood plus log N(x; 0, I)" Comrade._check_std_density(CoordinateView(post, nothing))
        @test_throws "the moves act in the StdNormal space but the sampler samples the flat space" Samplers.initialize(
            rng, tflat, MoveSampler(post, (phase_sheet_moves(vs, @optic(_.instrument.gp))[2],); space = sp),
            reshape(x0, :, 1)
        )
        @test_throws "the initial positions must be a d × K matrix" Samplers.initialize(rng, tflat, ms, x0)
        @test_throws "sweeps has 1 entries for 2 moves" MoveSampler(post, (fg, sheet); sweeps = [1])
        @test_throws "initial_scale has 3 entries for 2 moves" MoveSampler(post, (fg, sheet); initial_scale = [0.1, 0.1, 0.1])
        @test_throws "the initial_scale of move flux_gain must be positive, got nothing" MoveSampler(post, (fg, sheet); initial_scale = [nothing, 0.1])
        @test_throws "target_accept must lie in (0, 1)" MoveSampler(post, (fg,); target_accept = 1.0)
        @test_throws "move names must be distinct" MoveSampler(post, (fg, fg))
        @test_throws "MoveSampler needs at least one move" MoveSampler(post, ())
        @test_throws "every move must be an AbstractMove or a StackedMove, got a Int64" MoveSampler(post, (fg, 1))

        # chains as columns: each chain steps as `run_sweeps` does with its own draws
        ms2 = MoveSampler(post, (fg, sheet); sweeps = [5, 3], keep_steps = true)
        Θ = reduce(hcat, [Comrade.inverse(tflat, θ) for θ in θs])
        K = size(Θ, 2)
        s20 = Samplers.initialize(Random.Xoshiro(0), tflat, ms2, Θ)
        Θ′, s2 = Samplers.step(Random.Xoshiro(9), tflat, ms2, s20)
        rng9 = Random.Xoshiro(9)
        draws = map((e, τ) -> Comrade.step_draws(e.moves, rng9, τ, e.sweeps, K), ms2.entries, s20.τ)
        for k in 1:K
            x = Θ[:, k]
            for (e, (steps, logu), r) in zip(ms2.entries, draws, Tuple(Samplers.getstats(s2)))
                x, rk = Comrade.run_sweeps(tflat, e.moves, e.blocks, x, steps[:, :, k], logu[:, :, k], e.sweeps)
                @test isequal(r.per_step.logα[:, :, k], rk.logα) && r.per_step.accepted[:, :, k] == rk.accepted
            end
            @test Θ′[:, k] == x
        end
        @test Θ′ != Θ
        @test [sum(x.proposed) for x in Samplers.getstats(s2)] == K .* [5, 3 * length(sheet)]
        @test Samplers.getstats(s2)[2].proposed == fill(3K, length(sheet))
        r1 = Samplers.getstats(s2)[1]
        @test r1.accepted == vec(sum(r1.per_step.accepted; dims = (2, 3)))
        @test r1.sum_accept_prob ≈ vec(sum(Comrade.accept_prob.(r1.per_step.logα); dims = (2, 3)))
        @test occursin(Regex("flux_gain\\s*│\\s*\\d+\\s*│\\s*$(5K)\\s*│"), move_table(ms2, s2))

        # `map_chains` slices nested arguments by their last dimension and stacks nested results
        out = Comrade.map_chains((x, d) -> (2x, (; s = sum(d.a), b = d.a .> 0)), [1.0 2.0; 3.0 4.0], (; a = [1.0 -1.0; 2.0 -2.0]))
        @test out == ([2.0 4.0; 6.0 8.0], (; s = [3.0, -3.0], b = Bool[1 0; 1 0]))

        lgonly = CompensatedMove("lg_only", view, @optic(_.sky.f1), @optic(_.instrument.lg), (v, old, new, read) -> v; likelihood_invariant = true)
        @test_throws "move lg_only changed the log-likelihood" check_move(lgonly, post, θs)
    end
end

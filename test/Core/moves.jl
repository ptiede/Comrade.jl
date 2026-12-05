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
    @test_throws "the initial_scale of move x must be positive, got 0" MoveSet(
        post, (CompensatedMove("x", view, @optic(_.sky.a), @optic(_.sky.b), identity),); initial_scale = 0
    )
    @test_throws "the step distribution of move badstep is a Symbol" MoveSet(post, (_BadStep(),))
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

    @testset "mh_steps: $(Comrade._space_name(space))" for space in (nothing, sp)
        tpost = isnothing(space) ? asflat(post) : Comrade.transport_to(post, space)
        x0 = Comrade.inverse(tpost, θs[1])
        mp = MHMoves(tpost, prod; τ = [0.2, 0.3], n = 100)
        x1, st = mh_steps(Random.Xoshiro(1), tpost, mp, x0)
        @test keys(st) == (:logα, :accepted) && size(st.logα) == size(st.accepted) == (2, 100)
        @test any(st.accepted) && !all(st.accepted)
        @test x1 != x0
        @test Comrade.loglikelihood(post, transform(tpost, x1)) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        @test mh_steps(Random.Xoshiro(1), tpost, mp, x0)[1] == x1

        # `mh_step` makes the steps of `mh_steps` one at a time from the same numbers
        for s in (prod, walk)
            b = Comrade.MoveBlocks(CoordinateView(tpost), s)
            steps, logu = Comrade.step_draws(s, Random.Xoshiro(5), [0.2, 0.3], 15)
            xs, st = Comrade.run_sweeps(tpost, s, b, x0, steps, logu, 15)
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
        end

        # `log α` of an invariant move, from the prior alone, is the change in the full log
        # density; the walk's comes from the full log density
        for s in (prod, walk)
            ms1 = MHMoves(tpost, s; τ = 0.3)
            _, s1 = mh_steps(Random.Xoshiro(2), tpost, ms1, x0)
            steps, _ = Comrade.step_draws(s, Random.Xoshiro(2), [0.3, 0.3], 1)
            x′, _ = Comrade.propose_point(s[1], ms1.blocks, x0, first(steps))
            ℓ0 = Comrade.logdensityof(tpost, x0)
            @test first(s1.logα) ≈ Comrade.logdensityof(tpost, x′) - ℓ0 atol = 1.0e-9 * abs(ℓ0)
        end
        xw, sw = mh_steps(Random.Xoshiro(3), tpost, MHMoves(tpost, walk; τ = 0.05, n = 25), x0)
        @test any(sw.accepted) && xw != x0

        x00 = mh_steps(rng, tpost, MHMoves(tpost, prod; n = 0), x0)[1]
        @test x00 == x0 && x00 !== x0
        x5, s5 = mh_steps(Random.Xoshiro(1), tpost, MHMoves(prod, mp.blocks, mp.τ, 5, 20), x0)
        @test size(s5.logα) == (2, 20) && !any(isnan, s5.logα[:, 1:5])
        @test all(isnan, s5.logα[:, 6:end]) && !any(s5.accepted[:, 6:end])

        # a single move runs as a stack of one member
        xa, sa = mh_steps(Random.Xoshiro(4), tpost, MHMoves(tpost, _ProductMove(1, 2); n = 3), x0)
        xb, sb = mh_steps(Random.Xoshiro(4), tpost, MHMoves(tpost, StackedMove([_ProductMove(1, 2)]); n = 3), x0)
        @test xa == xb && isequal(sa, sb) && size(sa.logα) == (1, 3)

        # sign steps
        mpf = MHMoves(tpost, sflip; τ = 0.5, n = 50)
        xflip, sfl = mh_steps(Random.Xoshiro(2), tpost, mpf, x0)
        @test any(sfl.accepted) && !all(sfl.accepted)
        cv = CoordinateView(tpost)
        turns = (Comrade.value(cv, xflip, @optic(_.sky.φ)) - Comrade.value(cv, x0, @optic(_.sky.φ))) / 2π
        @test isapprox(turns, round(turns); atol = 1.0e-8) && xflip[1:3] == x0[1:3]
        adapt_scales!(mpf, sfl, 0)
        @test mpf.τ == [0.5]
    end
    # The acceptance of an invariant move never reads the likelihood, so prior draws passed
    # through `mh_steps` stay prior draws on the coordinates it changes.
    tstd = Comrade.transport_to(post, sp)
    @test_throws "τ has 3 entries for the 2 members of stack[_ProductMove]" MHMoves(tstd, prod; τ = [0.1, 0.1, 0.1])
    @test_throws "n = 21 sweeps exceeds nmax = 20" MHMoves(tstd, prod; n = 21, nmax = 20)
    if LONG_MOVE_TESTS
        mpp = MHMoves(tstd, prod; τ = 1.0, n = 5)
        prng = Random.Xoshiro(31)
        nd = 300
        moved = map(1:nd) do _
            x = randn(prng, Comrade.dimension(tstd))
            for _ in 1:3
                x, _ = mh_steps(prng, tstd, mpp, x)
            end
            x[1:3]
        end
        fresh = [randn(prng, 3) for _ in 1:nd]
        crit = Comrade._ks_critical(1.0e-3, 3, nd)
        @test all(i -> Comrade._ks_statistic(getindex.(moved, i), getindex.(fresh, i)) <= crit, 1:3)
    end

    @testset "adapt_scales!" begin
        mp = MHMoves(tstd, prod; τ = 0.1, n = 2)
        st = (logα = [0.0 NaN; -Inf -Inf], accepted = [true false; false false])
        @test adapt_scales!(mp, st, 0; target_accept = 0.45) === mp
        @test mp.τ ≈ 0.1 .* [exp(0.55), exp(-0.45)] .* exp(-0.45 / 2^0.6)
        mp = MHMoves(tstd, prod; τ = 0.1)
        adapt_scales!(mp, st, 3)
        @test mp.τ ≈ 0.1 .* exp.([0.55, -0.45] ./ 4^0.6)
        # only the first `n` sweeps of `stats` are steps
        τ = copy(mp.τ)
        adapt_scales!(MHMoves(prod, mp.blocks, mp.τ, 0, 2), st, 0)
        @test mp.τ == τ

        # from too large a scale, warmup shrinks every member's scale; the latent prior is
        # N(0, I), so the scales settle near 2
        mp = MHMoves(tstd, prod; τ = 8.0, n = 25)
        x = Comrade.inverse(tstd, θs[2])
        for i in 1:20
            x, s = mh_steps(rng, tstd, mp, x)
            adapt_scales!(mp, s, (i - 1) * mp.n)
        end
        @test all(τ -> 0.5 < τ < 5.0, mp.τ)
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

mutable struct _MovesState
    position::Vector{Float64}
end

@testset "chain moves and MoveSet" begin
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
        back = MoveSet(post, (m,); space, rounds = 30)(shifted, view.tbase, Random.Xoshiro(12); adapt = false)
        @test back ≈ x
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
        @test_throws "move twice updates (@o _.sky.f1) and (@o _.sky), which share latent coordinates" MoveSet(
            post, (_TwiceMove(@optic(_.sky.f1), @optic(_.sky)),)
        )
    end

    @testset "MoveSet" begin
        view = CoordinateView(post)
        fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
        dir = mktempdir()
        ms = MoveSet(
            post, (fg, sheet); θ0 = θs[1], rounds = [5, 3], initial_scale = [0.05, nothing],
            recorder = MoveCounts(; output = joinpath(dir, "moves.jls"))
        )
        @test move_summary(ms)[1].τ == [0.05]
        tflat = asflat(post)
        x0 = Comrade.inverse(tflat, θs[1])
        @test move_seconds(ms) == 0
        x1 = ms(copy(x0), tflat, Random.Xoshiro(1); adapt = true, step = 10, total = 100)
        @test move_seconds(ms) > 0
        @test x1 != x0
        s = move_summary(ms)
        @test [x.warmup.proposed for x in s] == [5, 3 * length(sheet)]
        @test s[2].members.warmup.proposed == fill(3, length(sheet))
        @test sum(s[2].members.warmup.accepted) == s[2].warmup.accepted
        @test s[1].τ != [0.05] && isnothing(s[2].τ)
        @test Comrade.deserialize(joinpath(dir, "moves.jls"))[1].warmup == s[1].warmup
        # the likelihood is invariant under both moves
        @test Comrade.loglikelihood(post, transform(tflat, x1)) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        # scales are frozen during sampling
        τ = s[1].τ
        x2 = ms(x1, tflat, Random.Xoshiro(2); adapt = false)
        @test move_summary(ms)[1].τ == τ && move_summary(ms)[1].sampling.proposed == 5
        saved, summary = move_state(ms), move_summary(ms)
        ms(x2, tflat, Random.Xoshiro(8); adapt = false)
        @test move_summary(ms)[1].sampling.proposed == 10
        @test move_summary(restore_moves!(ms, saved)) == summary
        @test_throws "the move state holds the moves [\"flux_gain\" => 1, \"phase_sheet[gp]\" => $(length(sheet))]; this MoveSet has [\"flux_gain\" => 1]" restore_moves!(MoveSet(post, (fg,)), saved)
        # the hook form moves `state.position`; a warmup call logs only when `info.report` is
        # true or absent, with the acceptances of every call since the last table
        warm(k) = (; phase = :warmup, step = 10k, total = 100)
        st = _MovesState(copy(x2))
        accepted() = sum(x -> x.warmup.accepted, move_summary(ms))
        a0 = accepted()
        @test_logs ms(st, tflat, merge(warm(2), (; report = false)), Random.Xoshiro(3))
        @test (st.position != x2) == (accepted() > a0)
        @test_logs (:info, r"moves after warmup step 30/100 \(2 calls from step 20, .* s\)(.|\n)*flux_gain\s*│\s*\d+\s*│\s*10\s*│") ms(
            st, tflat, merge(warm(3), (; report = true)), Random.Xoshiro(4)
        )
        @test st.position != x2
        @test_logs (:info, r"moves after warmup step 40/100 \(1 call, ") ms(st, tflat, warm(4), Random.Xoshiro(5))
        @test_logs (:info, r"moves after warmup \(1 call, ") ms(st.position, tflat, Random.Xoshiro(6); adapt = true)
        # a call that accepts nothing leaves the position unchanged
        never = CompensatedMove(
            "never", view, @optic(_.sky.f1), @optic(_.instrument.lg), (v, old, new, read) -> v;
            logdet = (vb, old, new, read) -> -Inf
        )
        @test MoveSet(post, (never,))(x0, tflat, Random.Xoshiro(7); adapt = false) == x0

        # StdNormal: invariant moves are accepted without the likelihood
        vs = CoordinateView(post, sp)
        hm = chain_hyper_moves(vs, @optic(_.instrument.lg))
        fgs = flux_gain_move(vs; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
        mss = MoveSet(post, (fgs, hm); space = sp, θ0 = θs[1], rounds = [4, 3])
        tstd = Comrade.transport_to(post, sp)
        ss = _MovesState(Comrade.inverse(tstd, θs[1]))
        for k in 1:5
            mss(ss, tstd, warm(k), Random.Xoshiro(20 + k))
        end
        sm = move_summary(mss)
        @test [x.warmup.proposed for x in sm] == 5 .* [4, 3 * length(hm)]
        @test all(x -> x.warmup.accepted > 0, sm)
        @test length(sm[2].τ) == length(hm) && all(!=(0.1), sm[2].τ)
        θe = transform(tstd, ss.position)
        @test Comrade.loglikelihood(post, θe) ≈ Comrade.loglikelihood(post, θs[1]) rtol = 1.0e-8
        @test θe.instrument.lg.hyperparams != θs[1].instrument.lg.hyperparams
        if LONG_MOVE_TESTS
            # The acceptance never reads the likelihood, so prior draws passed through the
            # MoveSet stay prior draws on the stepped hyperparameter coordinates.
            msp = MoveSet(post, (hm,); space = sp, rounds = 10, initial_scale = 1.0)
            idx = Comrade.coords(vs, @optic(_.instrument.lg))[[m.shift for m in hm]]
            prng = Random.Xoshiro(31)
            nd = 300
            moved = map(1:nd) do _
                x = randn(prng, Comrade.dimension(tstd))
                for _ in 1:3
                    x = msp(x, tstd, prng; adapt = false)
                end
                x[idx]
            end
            @test all(x -> x.sampling.accepted > 0, move_summary(msp))
            fresh = [randn(prng, length(idx)) for _ in 1:nd]
            crit = Comrade._ks_critical(1.0e-3, length(idx), nd)
            @test all(i -> Comrade._ks_statistic(getindex.(moved, i), getindex.(fresh, i)) <= crit, eachindex(idx))
        end

        @test isnothing(Comrade._check_std_density(vs))
        @test_throws "the StdNormal log density is not the log-likelihood plus log N(x; 0, I)" Comrade._check_std_density(CoordinateView(post, nothing))
        @test_throws "the moves act in the StdNormal space but the sampler samples the flat space" MoveSet(post, (phase_sheet_moves(vs, @optic(_.instrument.gp))[2],); space = sp)(st, tflat, warm(1), rng)
        @test_throws "rounds has 1 entries for 2 moves" MoveSet(post, (fg, sheet); rounds = [1])
        @test_throws "initial_scale has 3 entries for 2 moves" MoveSet(post, (fg, sheet); initial_scale = [0.1, 0.1, 0.1])
        @test_throws "the initial_scale of move flux_gain must be positive, got nothing" MoveSet(post, (fg, sheet); initial_scale = [nothing, 0.1])
        @test_throws "target_accept must lie in (0, 1)" MoveSet(post, (fg,); target_accept = 1.0)
        @test_throws "move names must be distinct" MoveSet(post, (fg, fg))
        @test_throws "MoveSet needs at least one move" MoveSet(post, ())
        @test_throws "every move must be an AbstractMove or a StackedMove, got a Int64" MoveSet(post, (fg, 1))

        # during sampling a call is `mh_steps` with the entry's scales and sweeps
        rw = CompensatedMove("f1_rw", view, @optic(_.sky.f1), @optic(_.instrument.lg), (v, old, new, read) -> v)
        msf = MoveSet(post, (rw,); rounds = 7)
        xf0 = Comrade.inverse(tflat, θs[2])
        xf = msf(copy(xf0), tflat, Random.Xoshiro(4); adapt = false)
        xq, sq = mh_steps(Random.Xoshiro(4), tflat, MHMoves(tflat, rw; τ = 0.1, n = 7), xf0)
        @test xf == xq && xf != xf0
        @test only(move_summary(msf)).sampling.accepted == count(sq.accepted)

        lgonly = CompensatedMove("lg_only", view, @optic(_.sky.f1), @optic(_.instrument.lg), (v, old, new, read) -> v; likelihood_invariant = true)
        @test_throws "move lg_only changed the log-likelihood" MoveSet(post, (lgonly,); θ0 = θs[1])
    end
end

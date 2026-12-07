using Reactant
using Random
using Comrade: Samplers

# The toy sky of test/Core/moves.jl with log-scale parameters, whose Gaussian priors compile
# with Reactant: the flux depends on `a + b + c` only.
function _log_toy_sky(θ, meta)
    g = stretched(Gaussian(), μas2rad(20.0), μas2rad(20.0))
    return exp(θ.a + θ.b + θ.c) * shifted(g, μas2rad(5.0) * cos(θ.φ), μas2rad(5.0) * sin(θ.φ))
end
_log_toy_prior() = (
    a = VLBIGaussian(0.0, 0.3), b = VLBIGaussian(0.0, 0.3), c = VLBIGaussian(0.0, 0.3),
    φ = VLBIGaussian(0.0, 3.0),
)

# Adds `u w` to the sky coordinates: a stack of these stores the directions `w` as a matrix.
struct _DirectionMove{V} <: Comrade.AbstractMove
    w::V
end
Comrade.step_distribution(::_DirectionMove) = NormalStep()
Comrade.updates(::_DirectionMove) = (@optic(_.sky),)
Comrade.propose(m::_DirectionMove, (b,), read, u) = (Comrade.latent(b) .+ u .* m.w,), 0.0

_hlo_ops(f, args...) = count("stablehlo.", string(@code_hlo optimize = false f(args...)))

# `run_sweeps` of stacked moves compiled with Reactant: the same random numbers give the same
# steps as on the host, the step loop has no branch on the member, and the number of sweeps is
# a runtime input. Uses the test moves of test/Core/moves.jl.
@testset "stacked moves under Reactant" begin
    _, vis, _, _, _ = load_data()
    vis = Comrade.EHTObservationTable{Comrade.datumtype(vis)}(
        Comrade.measurement(vis), 1000 .* Comrade.noise(vis), Comrade.arrayconfig(vis)
    )
    g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
    post_cpu = VLBIPosterior(SkyModel(_log_toy_sky, _log_toy_prior(), g), vis; admode = nothing)
    post_dev = Comrade.prepare_device(post_cpu, Comrade.ComradeBase.ReactantEx())
    sp = Comrade.PT.StdNormal()
    @testset "$(Comrade._space_name(space))" for space in (nothing, sp)
        thost = isnothing(space) ? asflat(post_cpu) : Comrade.transport_to(post_cpu, space)
        tdev = isnothing(space) ? asflat(post_dev) : Comrade.transport_to(post_dev, space)
        x0 = Comrade.inverse(thost, prior_sample(Random.Xoshiro(1), post_cpu))
        xd = Reactant.to_rarray(x0)
        nmax = 20
        @testset "$(Comrade.move_name(fam))" for fam in (
                StackedMove([_ProductMove(1, 2), _ProductMove(3, 1)]), StackedMove([_WalkMove(1), _WalkMove(4)]),
                StackedMove([_DirectionMove([1.0, 0.0, 0.0, 0.0]), _DirectionMove([0.0, 0.5, 0.5, 0.0])]),
            )
            famd = Reactant.to_rarray(fam)
            blocks = Comrade.MoveBlocks(CoordinateView(thost), fam)
            draws = map(a -> a[:, :, 1], Comrade.step_draws(fam, Random.Xoshiro(2), [0.2, 0.3], nmax, 1))
            drawsd = map(Reactant.to_rarray, draws)
            steps = @compile Comrade.run_sweeps(tdev, famd, blocks, xd, drawsd..., Reactant.ConcreteRNumber(nmax))
            hlo = string(@code_hlo Comrade.run_sweeps(tdev, famd, blocks, xd, drawsd..., Reactant.ConcreteRNumber(nmax)))
            @test occursin("stablehlo.while", hlo)
            @test !occursin("stablehlo.if", hlo) && !occursin("stablehlo.case", hlo)
            for n in (nmax, 7, 0)
                xh, sh = Comrade.run_sweeps(thost, fam, blocks, x0, draws..., n)
                xdn, sd = steps(tdev, famd, blocks, xd, drawsd..., Reactant.ConcreteRNumber(n))
                @test Array(xdn) ≈ xh atol = 1.0e-12
                @test isequal(isnan.(Array(sd.logα)), isnan.(sh.logα))
                @test filter(!isnan, Array(sd.logα)) ≈ filter(!isnan, sh.logα) atol = 1.0e-10
                @test Array(sd.accepted) == sh.accepted
                n == nmax && @test 0 < count(sh.accepted) < 2nmax
                n == 0 && @test Array(xdn) == x0
            end
        end

        # the compiled program does not grow with the number of members
        @testset "$name" for (name, mk) in (
                ("walk", i -> _WalkMove(mod1(i, 4))), ("direction", i -> _DirectionMove(Float64.(1:4 .== mod1(i, 4)))),
            )
            nops = map((2, 32)) do m
                s = StackedMove([mk(i) for i in 1:m])
                draws = map(a -> Reactant.to_rarray(a[:, :, 1]), Comrade.step_draws(s, Random.Xoshiro(3), fill(0.1, m), 5, 1))
                blocks = Comrade.MoveBlocks(CoordinateView(thost), s)
                _hlo_ops(Comrade.run_sweeps, tdev, Reactant.to_rarray(s), blocks, xd, draws..., Reactant.ConcreteRNumber(5))
            end
            @test nops[1] == nops[2]
        end
    end
end

_move_chains(tpost, entries, Θ, draws) =
    Comrade.map_chains((x, d) -> Comrade.move_chain(tpost, entries, x, d), Θ, draws)

# A MoveSampler compiled with Reactant: the chains step in one batched program, as on the host,
# and the compiled step reuses the buffers of the state it is given.
@testset "MoveSampler under Reactant" begin
    _, vis, _, _, _ = load_data()
    vis = Comrade.EHTObservationTable{Comrade.datumtype(vis)}(
        Comrade.measurement(vis), 1000 .* Comrade.noise(vis), Comrade.arrayconfig(vis)
    )
    g = imagepixels(μas2rad(150.0), μas2rad(150.0), 8, 8)
    post_cpu = VLBIPosterior(SkyModel(_log_toy_sky, _log_toy_prior(), g), vis; admode = nothing)
    ex = Comrade.ComradeBase.ReactantEx()
    thost, tdev = asflat(post_cpu), asflat(Comrade.prepare_device(post_cpu, ex))
    mv = StackedMove([_DirectionMove([1.0, 0.0, 0.0, 0.0]), _DirectionMove([0.0, 0.5, 0.5, 0.0])])
    ms = MoveSampler(post_cpu, (mv, _WalkMove(4)); sweeps = [3, 2], keep_steps = true)
    chains(K) = reduce(hcat, [Comrade.inverse(thost, prior_sample(Random.Xoshiro(k), post_cpu)) for k in 1:K])
    device_state(Θ) = Comrade.prepare_device(Samplers.initialize(Random.Xoshiro(0), thost, ms, Θ), ex)
    K = 3
    Θ0 = chains(K)

    # each chain takes the host's steps from the same draws
    draws = map(ms.entries) do e
        steps, logu = Comrade.step_draws(e.moves, Random.Xoshiro(5), fill(0.3, length(e.moves)), e.sweeps, K)
        return (; steps, logu)
    end
    Θh, rh = _move_chains(thost, ms.entries, Θ0, draws)
    Θd, rd = @jit _move_chains(tdev, ms.entries, Reactant.to_rarray(Θ0), Reactant.to_rarray(draws))
    @test Array(Θd) ≈ Θh atol = 1.0e-10
    for (a, b) in zip(rd, rh)
        @test Array(a.accepted) == b.accepted
        @test isequal(isnan.(Array(a.logα)), isnan.(b.logα))
        @test filter(!isnan, Array(a.logα)) ≈ filter(!isnan, b.logα) atol = 1.0e-10
    end
    @test any(rh[1].accepted) && !all(rh[1].accepted)

    # step and step_warmup compile once each; the warmup adapts on the device
    rng = Reactant.ReactantRNG(Reactant.to_rarray(UInt64[1, 2]))
    st0 = device_state(Θ0)
    step = @compile assert_nonallocating = true Samplers.step(rng, tdev, ms, st0)
    warmup = @compile Samplers.step_warmup(rng, tdev, ms, st0)
    Θ1, st1 = step(rng, tdev, ms, st0)
    @test typeof(st1) == typeof(st0) && Array(Θ1) != Θ0
    @test Array(st1.stats[1].proposed) == fill(3K, 2) && Array(st1.stats[2].proposed) == [2K]
    @test size(st1.stats[1].per_step.logα) == (2, 3, K)
    τ1 = Array(st1.τ[1])
    _, st2 = warmup(rng, tdev, ms, st1)
    _, st3 = warmup(rng, tdev, ms, st2)
    @test typeof(st3) == typeof(st0) && Reactant.to_number(st3.adapted) == 2
    @test Array(st3.τ[1]) != τ1
    τ3 = Array(st3.τ[1])
    _, st4 = step(rng, tdev, ms, st3)
    @test Array(st4.τ[1]) == τ3 && Reactant.to_number(st4.adapted) == 2
    @test Samplers.getparams(st4) === st4.θ

    # the program does not grow with the number of chains
    @test _hlo_ops(Samplers.step, rng, tdev, ms, device_state(chains(2))) ==
        _hlo_ops(Samplers.step, rng, tdev, ms, device_state(chains(8)))
end

# Hyperpriors whose StdNormal transports compile with Reactant.
@instrument function _gm_moves_instrument()
    return @jones begin
        lg ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = VLBIExponential(0.1), τ = VLBIExponential(2.0))))
        gp ~ ArrayPrior(GaussMarkovSitePrior(ScanSeg(), OrnsteinUhlenbeck(σ = 2.0, τ = 2.0)); refant = SEFDReference(0.0))
        return SingleStokesGain(exp(complex(lg, gp)))
    end
end

# The built-in chain moves compiled with Reactant take the same steps as on the host.
@testset "chain moves under Reactant" begin
    _, vis, _, _, _ = load_data()
    skym = SkyModel(test_model, test_prior(), imagepixels(μas2rad(150.0), μas2rad(150.0), 12, 12))
    post_cpu = VLBIPosterior(skym, _gm_moves_instrument(), vis; admode = nothing)
    sp = Comrade.PT.StdNormal()
    thost = Comrade.transport_to(post_cpu, sp)
    tdev = Comrade.transport_to(Comrade.prepare_device(post_cpu, Comrade.ComradeBase.ReactantEx()), sp)
    view = CoordinateView(thost)
    x0 = Comrade.inverse(thost, prior_sample(Random.Xoshiro(1), post_cpu))
    xd = Reactant.to_rarray(x0)
    nmax = 4
    @testset "$(Comrade.move_name(s))" for s in (
            phase_sheet_moves(view, @optic(_.instrument.gp)), chain_hyper_moves(view, @optic(_.instrument.lg)),
            StackedMove((flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg)),)),
        )
        draws = map(a -> a[:, :, 1], Comrade.step_draws(s, Random.Xoshiro(2), fill(0.3, length(s)), nmax, 1))
        sd, drawsd = Reactant.to_rarray(s), map(Reactant.to_rarray, draws)
        blocks = Comrade.MoveBlocks(view, s)
        steps = @compile Comrade.run_sweeps(tdev, sd, blocks, xd, drawsd..., Reactant.ConcreteRNumber(nmax))
        xh, sh = Comrade.run_sweeps(thost, s, blocks, x0, draws..., nmax)
        xr, sr = steps(tdev, sd, blocks, xd, drawsd..., Reactant.ConcreteRNumber(nmax))
        @test Array(xr) ≈ xh atol = 1.0e-10
        @test Array(sr.accepted) == sh.accepted && any(sh.accepted)
        @test Array(sr.logα) ≈ sh.logα atol = 1.0e-10
    end

end

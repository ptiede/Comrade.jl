using Reactant
using Random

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

# `mh_steps` of stacked moves compiled with Reactant: the same random numbers give the same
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
            )
            famd = Reactant.to_rarray(fam)
            draws = Comrade.step_draws(fam, Random.Xoshiro(2), [0.2, 0.3], nmax)
            drawsd = map(Reactant.to_rarray, draws)
            steps = @compile Comrade.run_sweeps(tdev, famd, xd, drawsd..., Reactant.ConcreteRNumber(nmax))
            hlo = string(@code_hlo Comrade.run_sweeps(tdev, famd, xd, drawsd..., Reactant.ConcreteRNumber(nmax)))
            @test occursin("stablehlo.while", hlo)
            @test !occursin("stablehlo.if", hlo) && !occursin("stablehlo.case", hlo)
            for n in (nmax, 7, 0)
                xh, sh = Comrade.run_sweeps(thost, fam, x0, draws..., n)
                xdn, sd = steps(tdev, famd, xd, drawsd..., Reactant.ConcreteRNumber(n))
                @test Array(xdn) ≈ xh atol = 1.0e-12
                @test isequal(isnan.(Array(sd.logα)), isnan.(sh.logα))
                @test filter(!isnan, Array(sd.logα)) ≈ filter(!isnan, sh.logα) atol = 1.0e-10
                @test Array(sd.accepted) == sh.accepted
                n == nmax && @test 0 < count(sh.accepted) < 2nmax
                n == 0 && @test Array(xdn) == x0
            end

            mp = MHMoves(famd; τ = Reactant.to_rarray([0.2, 0.3]), n = Reactant.ConcreteRNumber(nmax), nmax)
            rng = Reactant.ReactantRNG()
            run = @compile mh_steps(rng, tdev, mp, xd)
            x1, s1 = run(rng, tdev, mp, xd)
            @test size(Array(s1.logα)) == (2, nmax) && !any(isnan, Array(s1.logα))
            @test 0 < sum(Array(s1.accepted)) < 2nmax
            @test Array(x1) != x0
            x2, s2 = run(rng, tdev, MHMoves(famd, mp.τ, Reactant.ConcreteRNumber(5), nmax), xd)
            @test all(isnan, Array(s2.logα)[:, 6:end]) && !any(Array(s2.accepted)[:, 6:end])
            h = MHMoves(fam; τ = [0.2, 0.3], n = 5)
            adapt_scales!(h, map(Array, s2), 0)
            @test all(isfinite, h.τ) && h.τ != [0.2, 0.3]
        end
    end
end

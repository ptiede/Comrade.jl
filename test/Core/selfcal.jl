using Distributions
using Enzyme
using VLBIFiles
using VLBIImagePriors
using LinearAlgebra
using Random

_selfcal_test_data() = load_test_table()

function _selfcal_test_sky()
    tm(θ, _, _) = θ.f1 * stretched(Gaussian(), θ.σ1, θ.σ1) + θ.f2 * shifted(Gaussian(), θ.x, 0.0)
    prior = (
        f1 = VLBIUniform(0.5, 1.5), σ1 = VLBIUniform(μas2rad(1.0), μas2rad(100.0)),
        f2 = VLBIUniform(0.1, 0.5), x = VLBIUniform(μas2rad(10.0), μas2rad(40.0)),
    )
    return SkyModel(tm, prior, spatialgrid(μas2rad(150.0), μas2rad(150.0), 32, 32))
end

@jones function amplitude_gains()
    lg ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)))
    return Jones(complex(exp(lg)))
end

@jones function named_residual()
    selfcal_residual ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)))
    return Jones(complex(exp(selfcal_residual)))
end

@jones function phase_gains()
    lg ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)))
    gp ~ ArrayPrior(IIDStationPrior(IntegSeg(), VLBIUniform(-π, π)); refant = SensitiveReference(0.0))
    return Jones(exp(complex(lg, gp)))
end

_withphase(θ, φ) = (sky = θ.sky, instrument = (lg = θ.instrument.lg, gp = φ))
_wrapdiff(a, b) = abs(angle(cis(a - b)))

@testset "Self-calibrated station phase" begin
    rng = Random.Xoshiro(17)
    dvis = _selfcal_test_data()
    skym = _selfcal_test_sky()
    post = VLBIPosterior(dvis; sky = skym, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
    plain = VLBIPosterior(dvis; sky = skym, instrument = InstrumentModel(phase_gains()))

    @testset "the likelihood is that of the plain model at φ = φ̂ + selfcal_residual" begin
        for _ in 1:3
            θ = prior_sample(rng, post)
            φ = selfcal_phase(post, θ)
            @test Comrade.loglikelihood(post, θ) ≈ Comrade.loglikelihood(plain, _withphase(θ, φ))
        end
    end

    @testset "the Jones matrices include the solved phase" begin
        θ = prior_sample(rng, post)
        J = parent(instrumentmodel(post, θ))
        Jp = parent(instrumentmodel(plain, _withphase(θ, selfcal_phase(post, θ))))
        @test isequal(isnan.(J), isnan.(Jp))
        @test J[.!isnan.(J)] ≈ Jp[.!isnan.(Jp)]
    end

    @testset "φ̂ is the station phase of noise-free data, and zero at the fixed entries" begin
        θtrue = prior_sample(rng, plain)
        dsim = only(simulate_observation(rng, plain, θtrue; add_thermal_noise = false))
        spost = VLBIPosterior(dsim; sky = skym, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        θ = prior_sample(rng, spost)
        res0 = map(zero, θ.instrument.selfcal_residual)
        θ = (sky = θtrue.sky, instrument = (lg = θtrue.instrument.lg, selfcal_residual = res0))
        φ = selfcal_phase(spost, θ)
        # the true phases are referenced to a different station, so compare within each group
        d = parent(φ) .- parent(θtrue.instrument.gp)
        ref = Comrade.instrumentmodel(spost).layout.refentry
        @test maximum(_wrapdiff.(d, d[ref])) < 1.0e-8
        fixed = VLBIInstrumentModels.fixed_indices(spost.prior.instrument.selfcal_residual)
        @test !isempty(fixed) && all(iszero, parent(φ)[fixed])
        splain = VLBIPosterior(dsim; sky = skym, instrument = InstrumentModel(phase_gains()))
        @test Comrade.loglikelihood(spost, θ) ≈ Comrade.loglikelihood(splain, θtrue)
    end

    @testset "the gradient matches finite differences" begin
        tpost = transport_to(post, Comrade.PT.StdNormal())
        x = randn(rng, dimension(tpost)) .* 0.3
        ℓ, g = Comrade.LogDensityProblems.logdensity_and_gradient(tpost, x)
        @test isfinite(ℓ) && all(isfinite, g)
        v = normalize(randn(rng, length(x)))
        h = 1.0e-5
        fd = (Comrade.logdensityof(tpost, x .+ h .* v) - Comrade.logdensityof(tpost, x .- h .* v)) / 2h
        @test dot(g, v) ≈ fd rtol = 1.0e-4
    end

    @testset "fields at different times" begin
        fields = (; M87 = dvis, CAL = later(dvis, 1))
        skies = (; M87 = skym, CAL = skym)
        fpost = VLBIPosterior(fields; sky = skies, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        fplain = VLBIPosterior(fields; sky = skies, instrument = InstrumentModel(phase_gains()))
        θ = prior_sample(rng, fpost)
        φ = selfcal_phase(fpost, θ)
        @test Comrade.loglikelihood(fpost, θ) ≈ Comrade.loglikelihood(fplain, _withphase(θ, φ))
        @test keys(Comrade.instrumentmodel(fpost, θ)) == (:M87, :CAL)
        measuredjones(J) = (j = parent(J); j[.!isnan.(j)])
        @test all(map((a, b) -> measuredjones(a) ≈ measuredjones(b), instrumentmodel(fpost, θ), instrumentmodel(fplain, _withphase(θ, φ))))

        tpost = transport_to(fpost, Comrade.PT.StdNormal())
        x = randn(rng, dimension(tpost)) .* 0.3
        _, g = Comrade.LogDensityProblems.logdensity_and_gradient(tpost, x)
        v = normalize(randn(rng, length(x)))
        h = 1.0e-5
        fd = (Comrade.logdensityof(tpost, x .+ h .* v) - Comrade.logdensityof(tpost, x .- h .* v)) / 2h
        @test dot(g, v) ≈ fd rtol = 1.0e-4

        same = (; M87 = dvis, CAL = dvis)
        spost = VLBIPosterior(same; sky = skies, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        θs = prior_sample(rng, spost)
        @test Comrade.loglikelihood(spost, θs) ≈
            Comrade.loglikelihood(VLBIPosterior(same; sky = skies, instrument = InstrumentModel(phase_gains())), _withphase(θs, selfcal_phase(spost, θs)))
        @test_throws "for the field CAL" VLBIPosterior((; M87 = dvis, CAL = ObsTable(VisAmplitudes(), later(dvis, 1))); sky = skies, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
    end

    @testset "a source with simultaneous bands" begin
        ν0 = only(info(dvis).channels.frequency)
        lo = with_channel(dvis, ν0 / 2)[Fr = At(ν0 / 2)]
        data = (; M87 = (; lo, hi = dvis), CAL = later(dvis, 1))
        skies = (; M87 = skym, CAL = skym)
        perband = InstrumentModel(
            Jones(
                (x, c) -> exp(complex(x.lg, x.gp));
                lg = ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1))),
                gp = ArrayPrior(IIDStationPrior(IntegSeg() ⊗ BandSeg(bands(lo)..., bands(dvis)...), VLBIUniform(-π, π)); refant = SensitiveReference(0.0)),
            )
        )
        npost = VLBIPosterior(data; sky = skies, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        nplain = VLBIPosterior(data; sky = skies, instrument = perband)
        θ = prior_sample(rng, npost)
        φ = selfcal_phase(npost, θ)
        @test Comrade.loglikelihood(npost, θ) ≈ Comrade.loglikelihood(nplain, _withphase(θ, φ))
        @test keys(Comrade.instrumentmodel(npost, θ).M87) == (:lo, :hi)
    end

    @testset "construction is validated" begin
        @test InstrumentModel(amplitude_gains(); selfcal = true).selfcal && !InstrumentModel(amplitude_gains()).selfcal
        @test_throws "the prior already has one" InstrumentModel(named_residual(); selfcal = true)
        t = dvis
        @test_throws "exactly one table" VLBIPosterior(ObsTable(VisAmplitudes(), t); sky = skym, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        @test_throws "exactly one table" VLBIPosterior(t, ObsTable(VisAmplitudes(), t); sky = skym, instrument = InstrumentModel(amplitude_gains(); selfcal = true))
        @test_throws "exactly one table" VLBIPosterior(ObsTable(ClosurePhases(), t); sky = skym, instrument = InstrumentModel(amplitude_gains(); selfcal = true))

        scan_selfcal = InstrumentModel(Jones((x, c) -> complex(exp(x.lg)); lg = ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)))); selfcal = ScanSeg())
        @test dimension(VLBIPosterior(t; sky = skym, instrument = scan_selfcal)) == dimension(post)
        @test_throws "exactly one table" VLBIPosterior(ObsTable(ClosurePhases(), t); sky = skym, instrument = scan_selfcal)
    end
end

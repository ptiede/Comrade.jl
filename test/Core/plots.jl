using CairoMakie

@testset "plots" begin
    _, vis, amp, lcamp, cphase, dcoh = load_data()

    skym = SkyModel(test_model, test_prior(), spatialgrid(μas2rad(150.0), μas2rad(150.0), 64, 64))
    post = VLBIPosterior(lcamp, cphase; sky = skym)
    θ = prior_sample(post)
    res = Comrade.residuals(post, θ)
    @test fieldplot(res[1], :uvdist, :res) isa Makie.FigureAxisPlot
    fig = Comrade.residualplot(post, θ)
    @test fig isa Makie.Figure
    @test count(c -> c isa Makie.Axis, fig.content) == 2
    @test Comrade.residualplot(post, θ; figure = (; size = (300, 400))).scene.viewport[].widths == [300, 400]

    # Several fields give one row per product, titled by field name.
    mpost = VLBIPosterior((; A = (lcamp, cphase), B = vis); sky = (; A = skym, B = skym))
    axs = filter(c -> c isa Makie.Axis, Comrade.residualplot(mpost, prior_sample(mpost)).content)
    @test sort(map(a -> a.title[], axs)) == ["A", "A", "B"]

    # A transformed posterior takes the latent point.
    tpost = asflat(post)
    x = Comrade.inverse(tpost, θ)
    @test all(map((a, b) -> baseimage(measurement(a)) ≈ baseimage(measurement(b)), Comrade.residuals(tpost, x), res))
    @test all(chi2(tpost, x) .≈ chi2(post, θ))
    @test count(c -> c isa Makie.Axis, Comrade.residualplot(tpost, x).content) == 2

    G = Jones((x, c) -> exp(complex(x.lg, x.gp)); lg = ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1))),
        gp = ArrayPrior(IIDStationPrior(ScanSeg(), DiagonalVonMises(0.0, inv(π^2))); refant = SensitiveReference(0.0)))
    skyp = SkyModel(test_skymodel_polarized, test_prior(), spatialgrid(μas2rad(150.0), μas2rad(150.0), 64, 64); metadata = (; lp = 0.1))
    postc = VLBIPosterior(dcoh; sky = skyp, instrument = InstrumentModel(G))
    figc = Comrade.residualplot(postc, prior_sample(postc))
    @test count(c -> c isa Makie.Axis, figc.content) == 4
end

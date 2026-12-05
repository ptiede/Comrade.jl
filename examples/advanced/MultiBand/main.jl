import Pkg #hide
__DIR = @__DIR__ #hide
pkg_io = open(joinpath(__DIR, "pkg.log"), "w") #hide
Pkg.activate(__DIR; io = pkg_io) #hide
Pkg.develop(; path = joinpath(__DIR, "..", "..", ".."), io = pkg_io) #hide
Pkg.instantiate(; io = pkg_io) #hide
Pkg.precompile(; io = pkg_io) #hide
close(pkg_io) #hide

# # Fitting Several Bands with One Sky Model

# Observations of one source in different bands, such as a GMVA observation at 86 GHz and an
# EHT observation at 230 GHz, see the same source at different resolutions and with different
# spectra for its components. Each band is recorded in several intermediate frequency bands
# (IFs, or spectral windows), whose gains differ somewhat. A joint fit uses one sky model whose
# brightness depends on frequency, and each band keeps its own data table, stations and gains.

# In this tutorial we fit simulated observations at 230 GHz and 86 GHz, taken a day apart and
# each recorded in four IFs, with a sky model of two components with different spectral
# indices.

using Comrade
using VLBIFiles
using Distributions, VLBIImagePriors
using Dates
using StableRNGs
rng = StableRNG(7)

# ## Building the Observations

# We take the time stamps and baselines of the 2017 M87 data at 230 GHz. Its visibilities are
# replaced with simulated ones below.
uvd = VLBIFiles.load(
    VLBIFiles.UVData,
    joinpath(__DIR, "..", "..", "Data", "SR1_M87_2017_096_lo_hops_netcal_StokesI.uvfits")
)
dvis = average(ObsTable(IPol(), uvd), ByScan());

# A table holds the visibilities of its records along its channels, and each channel carries the
# label `spw` of its IF. A band's table has one channel per IF after averaging the data of each
# IF, `average(t, ByScan(), BySpw())`. We build such tables from the records of `dvis`: the
# 230 GHz band has four 2 GHz wide IFs at 213.1, 215.1, 227.1 and 229.1 GHz, as the EHT has
# recorded since 2018, and the 86 GHz band four 250 MHz wide IFs, observed a day later on the
# baselines between five of the stations. The baselines are given in meters, so the same
# records at 86 GHz are about 2.6 times shorter in wavelengths.
function observe_band(t, frequency, width; epoch = info(t).epoch, keep = stations(t))
    a = info(t)
    d = domain(t)
    names = a.stations.name
    rows = findall(i -> names[d.ant1[i]] in keep && names[d.ant2[i]] in keep, eachindex(d.u))
    records = (; uvw = tuple.(d.u, d.v, d.w)[rows], Ti = d.Ti[rows], ant1 = names[d.ant1[rows]], ant2 = names[d.ant2[rows]], inttime = d.inttime[rows])
    channels = (; frequency, width = fill(width, length(frequency)), spw = collect(eachindex(frequency)))
    b = ArrayInfo(; a.stations, channels, a.scans, a.tracks, a.source, epoch)
    V = zeros(ComplexF64, length(rows), length(frequency))
    w = repeat(vec(collect(weight(t)))[rows], 1, length(frequency))
    return ObsTable(IPol(), records, V, w; info = b)
end
t230 = observe_band(dvis, [213.1e9, 215.1e9, 227.1e9, 229.1e9], 2.0e9);
t86 = observe_band(
    dvis, [85.875e9, 86.125e9, 86.375e9, 86.625e9], 0.25e9;
    epoch = info(dvis).epoch + Day(1), keep = (:AA, :AZ, :LM, :PV, :SM)
);
info(t230).channels

# ## The Sky Model

# The source is a ring and a Gaussian component offset from it. The flux density of each
# component is a power law in frequency, `F(ν) = F₀ (ν/ν₀)^α`, with `ν₀ = 230 GHz`. In
# VLBISkyModels, `MultiDomainParams` pairs the flux density at `ν₀` with the `PolySpectral`
# law, and the model reads the frequency of each visibility it is evaluated at.
const ν0 = 230.0e9
@sky function source(grid)
    fring ~ VLBIUniform(0.1, 2.0)
    αring ~ VLBIUniform(-3.0, 3.0)
    radius ~ VLBIUniform(μas2rad(10.0), μas2rad(30.0))
    width ~ VLBIUniform(μas2rad(1.0), μas2rad(10.0))
    ma ~ VLBIUniform(0.0, 0.5)
    mp ~ VLBIUniform(0.0, 2π)
    fg ~ VLBIUniform(0.0, 2.0)
    αg ~ VLBIUniform(-3.0, 3.0)
    σg ~ VLBIUniform(μas2rad(5.0), μas2rad(60.0))
    xg ~ VLBIUniform(-μas2rad(80.0), μas2rad(80.0))
    yg ~ VLBIUniform(-μas2rad(80.0), μas2rad(80.0))
    ring = smoothed(stretched(MRing((ma * cos(mp),), (ma * sin(mp),)), radius, radius), width)
    g = shifted(stretched(Gaussian(), σg, σg), xg, yg)
    Sring = MultiDomainParams(fring, PolySpectral(αring, ν0))
    Sg = MultiDomainParams(fg, PolySpectral(αg, ν0))
    return Sring * ring + Sg * g
end
skym = source(spatialgrid(μas2rad(200.0), μas2rad(200.0), 64, 64));

# ## The Instrument Model

# The two bands are observed on different days, so their scans differ and every gain belongs
# to one band; a station that observed in both bands has gains in both. A segmentation states
# how a parameter is shared: `ScanSeg()` gives one value per scan, shared by all IFs of the
# band, and `ScanSeg() ⊗ SpwSeg()` one value per scan and IF. Each station's gain amplitude
# is
#   - `lg`, a log gain per scan shared by the IFs, known to about 10% (50% at LM), times
#   - `lif`, a small log offset per IF that is constant over the night (`EpochSeg()`, one value
#     per observing night) and known to about 5%.
# Its gain phase `gp` is free per scan and IF. `SensitiveReference` fixes the phase of one
# station in each scan and IF to zero, the one with the largest total data weight, since only
# phase differences are measured. We simulate the data with this model.
@instrument function gains()
    return @jones begin
        lg ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)); LM = IIDStationPrior(ScanSeg(), Normal(0.0, 0.5)))
        lif ~ ArrayPrior(IIDStationPrior(EpochSeg() ⊗ SpwSeg(), Normal(0.0, 0.05)))
        gp ~ ArrayPrior(IIDStationPrior(ScanSeg() ⊗ SpwSeg(), DiagonalVonMises(0.0, inv(π^2))); refant = SensitiveReference(0.0))
        return Jones(exp(complex(lg + lif, gp)))
    end
end

# A posterior of one source with several tables takes a `NamedTuple` of tables and a single
# sky model. Every table is evaluated on its own baselines and frequencies, and all of them
# share the sky parameters.
using Enzyme
post_sim = VLBIPosterior((; B86 = t86, B230 = t230); sky = skym, instrument = gains());

# ## Simulating the Data

# The ring has a flat spectrum, and the Gaussian component is bright at 86 GHz and faint at
# 230 GHz.
θ = prior_sample(rng, post_sim);
truth = (;
    sky = (;
        fring = 0.6, αring = 0.0, radius = μas2rad(21.0), width = μas2rad(4.0), ma = 0.3, mp = 2.5,
        fg = 0.3, αg = -1.5, σg = μas2rad(20.0), xg = μas2rad(30.0), yg = μas2rad(-20.0),
    ),
    θ.instrument,
)
obs = simulate_observation(rng, post_sim, truth);

# To compare fits with the truth we list the sky parameters with sizes in μas:
skysummary(sky) = (;
    sky.fring, sky.αring, radius = rad2μas(sky.radius), width = rad2μas(sky.width), sky.ma, sky.mp,
    sky.fg, sky.αg, σg = rad2μas(sky.σg), xg = rad2μas(sky.xg), yg = rad2μas(sky.yg),
)
skysummary(truth.sky)

# ## Fitting

# We fit in two steps. Closure phases and log closure amplitudes do not depend on the station
# gains, so a fit of the sky to the closures of both bands needs no instrument model. Its 11
# parameters are few enough for a global optimizer, which avoids the local optima of this sky
# model.
using Optimization, OptimizationBBO
closures(t) = (ObsTable(LogClosureAmplitudes(), t), ObsTable(ClosurePhases(), t))
vis86, vis230 = only(obs.B86), only(obs.B230);
post_closures = VLBIPosterior((; B86 = closures(vis86), B230 = closures(vis230)); sky = skym);
xclosures, = estimate_mode(post_closures, BBO_adaptive_de_rand_1_bin_radiuslimited(); maxiters = 50_000);
skysummary(xclosures.sky)

# The closure fit finds the structure and the difference of the two spectral indices, which
# sets how the flux density ratio of the components changes with frequency. Closures do not
# measure the total flux density, so the fluxes and the spectral indices themselves are not
# constrained. The second step fits the visibilities.
# Gain phases free over the whole circle give the posterior many local optima, and an optimizer
# started at random phases rarely finds the global one. We therefore self-calibrate the station
# phases: with `selfcal = ScanSeg() ⊗ SpwSeg()` the phase of each station, scan and IF is the
# self-calibration solution for the current sky model plus a residual parameter
# `selfcal_residual` (see [`InstrumentModel`](@ref)). The Jones term holds only the gain
# amplitudes, with the same two terms as the simulation.
@instrument selfcal = ScanSeg() ⊗ SpwSeg() function amplitudes()
    return @jones begin
        lg ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)); LM = IIDStationPrior(ScanSeg(), Normal(0.0, 0.5)))
        lif ~ ArrayPrior(IIDStationPrior(EpochSeg() ⊗ SpwSeg(), Normal(0.0, 0.05)))
        return Jones(complex(exp(lg + lif)))
    end
end
post = VLBIPosterior((; B86 = vis86, B230 = vis230); sky = skym, instrument = amplitudes());

# We start L-BFGS from the closure fit, unit gain amplitudes and zero phase residuals. The
# residuals have a prior on the circle, which has no transport to the flat space
# `estimate_mode` uses by default, so we optimize in the standard-normal space instead.
using OptimizationLBFGSB
x0 = prior_sample(rng, post);
x0 = (; sky = xclosures.sky, instrument = map(p -> map(zero, p), x0.instrument));
xopt, = estimate_mode(post, LBFGSB(); initial_params = x0, transport_method = StdNormal(), maxiters = 20_000, g_tol = 1.0e-1);

# The fit recovers the true sky parameters, including both spectral indices:
skysummary(xopt.sky)

# The sky model depends on frequency, so its image is drawn on a grid with a frequency axis.
# Here are the fitted images at both bands:
using CairoMakie
using DisplayAs
xy = range(-μas2rad(80.0), μas2rad(80.0); length = 128);
gimg = RectiGrid((; X = xy, Y = xy, Fr = [86.0e9, 230.0e9]));
img = intensitymap(skymodel(post, xopt), gimg);
fig = Figure(; size = (800, 400))
for (i, ν) in enumerate((86.0e9, 230.0e9))
    ax = Axis(fig[1, i]; title = "$(round(Int, ν / 1.0e9)) GHz", xreversed = true, aspect = 1)
    image!(ax, img[Fr = At(ν)]; colormap = :afmhot)
    hidedecorations!(ax)
end
fig |> DisplayAs.PNG |> DisplayAs.Text

# The offsets between the IFs are recovered as well. A common shift of one station's offsets
# is matched by the opposite shift of its scan gains, and only the priors separate the two, so
# the points scatter slightly about the line.
lif_fit = vec(parent(Comrade.stationparams(xopt.instrument.lif)));
lif_true = vec(parent(Comrade.stationparams(truth.instrument.lif)));
fig = Figure(; size = (500, 400))
ax = Axis(fig[1, 1]; xlabel = "true IF log-amplitude offset", ylabel = "fitted IF log-amplitude offset", aspect = 1)
scatter!(ax, lif_true, lif_fit)
lines!(ax, [-0.15, 0.15], [-0.15, 0.15]; color = :black)
fig |> DisplayAs.PNG |> DisplayAs.Text

# The normalized residuals of each band are of order one, as expected for a good fit:
res = residuals(post, xopt);
fig = Figure(; size = (800, 350))
for (i, k) in enumerate(keys(res))
    fieldplot!(Axis(fig[1, i]; title = String(k)), only(res[k]), :uvdist, :res)
end
fig |> DisplayAs.PNG |> DisplayAs.Text

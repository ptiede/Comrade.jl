import Pkg #hide
__DIR = @__DIR__ #hide
pkg_io = open(joinpath(__DIR, "pkg.log"), "w") #hide
Pkg.activate(__DIR; io = pkg_io) #hide
Pkg.develop(; path = joinpath(__DIR, "..", "..", ".."), io = pkg_io) #hide
Pkg.instantiate(; io = pkg_io) #hide
Pkg.precompile(; io = pkg_io) #hide
close(pkg_io) #hide

# # Fitting Several Fields with One Instrument

# A VLBI observation often records more than one source. A calibrator may sit in the primary
# beam of the target, or the correlator may produce visibilities at several phase centers from
# one recording. The stations' gains are the same for every source observed at the same time,
# so a calibrator of known structure constrains the gains that corrupt the target.

# In this tutorial we fit two fields jointly: a ring-like target and a compact calibrator
# observed at the same time by the 2017 EHT array. The data are simulated, so we can compare
# the fit with the truth.

using Comrade
using VLBIFiles
using Distributions, VLBIImagePriors
using StableRNGs
rng = StableRNG(12)

# ## Building the Observation

# We take the time stamps and baselines of the 2017 M87 data and replace its visibilities with
# simulated ones. First, load the scan-averaged Stokes I table:
uvd = VLBIFiles.load(
    VLBIFiles.UVData,
    joinpath(__DIR, "..", "..", "Data", "SR1_M87_2017_096_lo_hops_netcal_StokesI.uvfits")
)
dvis = average(ObsTable(IPol(), uvd), ByScan());

# A table is tied to one source through its [`ArrayInfo`](@ref). To make the table of the
# calibrator we copy the records (baselines, times and stations) of `dvis` into a new table
# whose source is the calibrator. Its noise is that of the M87 data.
function observe_source(t, source)
    a = info(t)
    d = domain(t)
    records = (; uvw = tuple.(d.u, d.v, d.w), d.Ti, d.ant1, d.ant2, d.inttime)
    b = ArrayInfo(; a.stations, a.channels, a.scans, a.tracks, source, a.epoch)
    V = zeros(ComplexF64, length(d.u))
    w = vec(collect(weight(t)))
    return ObsTable(IPol(), records, V, w; info = b)
end
src = info(dvis).source
target = observe_source(dvis, Source(:TARGET, src.ra, src.dec));
calib = observe_source(dvis, Source(:CAL, src.ra + 0.002, src.dec + 0.001));

# ## The Sky and Instrument Models

# The target is a smoothed m-ring: a thin ring with a brightness asymmetry, blurred by a
# Gaussian kernel.
@sky function ring(grid)
    f ~ VLBIUniform(0.2, 2.0)
    radius ~ VLBIUniform(μas2rad(10.0), μas2rad(30.0))
    width ~ VLBIUniform(μas2rad(1.0), μas2rad(10.0))
    ma ~ VLBIUniform(0.0, 0.5)
    mp ~ VLBIUniform(0.0, 2π)
    m = smoothed(stretched(MRing((ma * cos(mp),), (ma * sin(mp),)), radius, radius), width)
    return f * m
end

# The calibrator is a compact elliptical Gaussian whose flux density is known to be 1 Jy, so
# only its shape is fit.
@sky function gaussian(grid)
    σ ~ VLBIUniform(μas2rad(1.0), μas2rad(20.0))
    τ ~ VLBIUniform(0.0, 0.5)
    ξ ~ VLBIUniform(0.0, π)
    return rotated(stretched(Gaussian(), σ, σ * (1 + τ)), ξ)
end

grid = spatialgrid(μas2rad(150.0), μas2rad(150.0), 64, 64)
skyms = (; TARGET = ring(grid), CAL = gaussian(grid));

# Each station has a complex gain per scan. The gain amplitudes are known to about 10%, except
# at LM (50%), and the phases are unknown. Only phase differences between stations are
# measured, so `SensitiveReference` fixes the phase of one station in each scan to zero: the
# one with the largest total data weight. In scans that ALMA (AA) missed it picks another
# station.
@instrument function gains()
    return @jones begin
        lg ~ ArrayPrior(IIDStationPrior(ScanSeg(), Normal(0.0, 0.1)); LM = IIDStationPrior(ScanSeg(), Normal(0.0, 0.5)))
        gp ~ ArrayPrior(IIDStationPrior(ScanSeg(), DiagonalVonMises(0.0, inv(π^2))); refant = SensitiveReference(0.0))
        return Jones(exp(complex(lg, gp)))
    end
end
intmodel = gains();

# A posterior of several fields takes a `NamedTuple` of tables and a `NamedTuple` of sky models
# with the same keys. The instrument is bound to every field at once: the two fields share
# their stations and scans, so they share each gain.
using Enzyme
post_sim = VLBIPosterior((; TARGET = target, CAL = calib); sky = skyms, instrument = intmodel);

# The parameters of the sky are grouped by field:
θ = prior_sample(rng, post_sim);
keys(θ.sky)

# ## Simulating the Data

# We pick the true sky parameters, keep the gains drawn from the prior, and simulate the
# observation with thermal noise.
truth = (;
    sky = (;
        TARGET = (; f = 0.6, radius = μas2rad(21.0), width = μas2rad(4.0), ma = 0.3, mp = 2.5),
        CAL = (; σ = μas2rad(8.0), τ = 0.2, ξ = 1.0),
    ),
    θ.instrument,
)
obs = simulate_observation(rng, post_sim, truth);
keys(obs)

# The result has one entry per field, each holding that field's data products. We build the
# joint posterior from the simulated data.
post = VLBIPosterior((; TARGET = only(obs.TARGET), CAL = only(obs.CAL)); sky = skyms, instrument = intmodel);

# ## Fitting

# We find the maximum a posteriori (MAP) estimate with L-BFGS. With hundreds of gain
# parameters the posterior has local optima, and a run started from a single draw from the
# prior can stop in one. We therefore start from several draws and keep the fit with the
# highest log density.
using Optimization, OptimizationLBFGSB
fits = map(1:8) do _
    x, = estimate_mode(post, LBFGSB(); initial_params = prior_sample(rng, post), maxiters = 2000, g_tol = 1.0e-1)
    return x
end;
lps = map(x -> logdensityof(post, x), fits)
# The runs that end within a few units of the highest value found the same optimum; the others
# stopped in local optima far below it.
xopt = fits[argmax(lps)];

# The joint fit recovers the parameters of both fields. Sizes are stored in radians; we show
# them in μas:
skysummary(sky) = (;
    sky.TARGET.f, radius = rad2μas(sky.TARGET.radius), width = rad2μas(sky.TARGET.width),
    sky.TARGET.ma, sky.TARGET.mp, σcal = rad2μas(sky.CAL.σ), sky.CAL.τ, sky.CAL.ξ,
)
skysummary(xopt.sky)
# The truth is
skysummary(truth.sky)

# The fitted images of the two fields:
using CairoMakie
using DisplayAs
gimg = spatialgrid(μas2rad(100.0), μas2rad(100.0), 128, 128);
imgs = skymodel(post, xopt);
fig = Figure(; size = (800, 400))
for (i, k) in enumerate(keys(imgs))
    ax = Axis(fig[1, i]; title = String(k), xreversed = true, aspect = 1)
    image!(ax, intensitymap(imgs[k], gimg); colormap = :afmhot)
    hidedecorations!(ax)
end
fig |> DisplayAs.PNG |> DisplayAs.Text

# The normalized residuals of each field are close to unit variance:
res = residuals(post, xopt);
fig = Figure(; size = (800, 350))
for (i, k) in enumerate(keys(res))
    fieldplot!(Axis(fig[1, i]; title = String(k)), only(res[k]), :uvdist, :res)
end
fig |> DisplayAs.PNG |> DisplayAs.Text

# Finally, the gain phases of the joint fit follow the true ones in every scan, including
# those without ALMA:
gp_fit = angle.(cis.(Comrade.stationparams(xopt.instrument.gp)));
gp_true = angle.(cis.(Comrade.stationparams(truth.instrument.gp)));
fig = Figure(; size = (500, 400))
ax = Axis(fig[1, 1]; xlabel = "true gain phase (rad)", ylabel = "fitted gain phase (rad)", aspect = 1)
scatter!(ax, vec(parent(gp_true)), vec(parent(gp_fit)))
lines!(ax, [-π, π], [-π, π]; color = :black)
fig |> DisplayAs.PNG |> DisplayAs.Text

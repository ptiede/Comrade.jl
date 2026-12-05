import Pkg #hide
__DIR = @__DIR__ #hide
pkg_io = open(joinpath(__DIR, "pkg.log"), "w") #hide
Pkg.activate(__DIR; io = pkg_io) #hide
Pkg.develop(; path = joinpath(__DIR, "..", "..", ".."), io = pkg_io) #hide
Pkg.instantiate(; io = pkg_io) #hide
Pkg.precompile(; io = pkg_io) #hide
close(pkg_io) #hide


# # Stokes I Simultaneous Image and Instrument Modeling

# In this tutorial, we will create a preliminary reconstruction of the 2017 M87 data on April 6
# by simultaneously creating an image and model for the instrument. By instrument model, we
# mean something akin to self-calibration in traditional VLBI imaging terminology. However,
# unlike traditional self-cal, we will solve for the gains each time we update the image
# self-consistently. This allows us to model the correlations between gains and the image.

# To get started we load Comrade.
using Comrade


using VLBIFiles
using LinearAlgebra

# For reproducibility we use a stable random number genreator
using StableRNGs
rng = StableRNG(42)


# ## Load the Data


# To download the data visit https://doi.org/10.25739/g85n-f134
# First we will load our data:
uvd = VLBIFiles.load(
    VLBIFiles.UVData,
    joinpath(__DIR, "..", "..", "Data", "SR1_M87_2017_096_lo_hops_netcal_StokesI.uvfits")
)
# Scan-average the Stokes I complex visibilities. Then inflate the noise by 2% to account for
# residual calibration errors.
dvis = average(ObsTable(IPol(), uvd), ByScan())
dvis = add_fractional_noise(dvis, 0.02)

# ##Building the Model/Posterior

# Now, we must build our intensity/visibility model. That is, the model that takes in a
# named tuple of parameters and perhaps some metadata required to construct the model.
# For our model, we will use a raster or `ContinuousImage` for our image model.
# The model is given below:


# The model construction is very similar to [Imaging a Black Hole using only Closure Quantities](@ref),
# except we include a large scale gaussian since we want to model the zero baselines.
# For more information about the image model please read the closure-only example.
# We use the `@sky` macro to bundle the model and its priors in one block. Each
# `name ~ dist` line adds an entry to the prior; everything else is the model body.
using VLBIImagePriors
using Distributions
@sky function sky(grid; ftot, mimg, cprior)
    c ~ cprior
    σimg ~ VLBITruncated(VLBIGaussian(0.0, 0.5); lower = 0.0)
    fg ~ VLBIUniform(0.0, 1.0)
    ## Apply the GMRF fluctuations to the image
    rast = apply_fluctuations(CenteredLR(), mimg, σimg .* c.params)
    pimg = parent(rast)
    @. pimg = (ftot * (1 - fg)) * pimg
    m = ContinuousImage(rast, BSplinePulse{3}())
    ## Add a large-scale gaussian to deal with the over-resolved mas flux density
    g = modify(Gaussian(), Stretch(μas2rad(500.0), μas2rad(500.0)), Renormalize(ftot * fg))
    x, y = centroid(m)
    return shifted(m, -x, -y) + g
end


# Now, let's set up our image model. The EHT's nominal resolution is 20-25 μas. Additionally,
# the EHT is not very sensitive to a larger field of view. Typically 60-80 μas is enough to
# describe the compact flux density of M87. Given this, we only need to use a small number of pixels
# to describe our image.
npix = 64
fovx = μas2rad(200.0)
fovy = μas2rad(200.0)

# Now let's form our cache's. First, we have our usual image cache which is needed to numerically
# compute the visibilities.
grid = spatialgrid(fovx, fovy, npix, npix)

# Since we are using a Gaussian Markov random field prior we need to first specify our `mean`
# image. This behaves somewhat similary to a entropy regularizer in that it will
# start with an initial guess for the image structure. For this tutorial we will use a
# a symmetric Gaussian with a FWHM of 50 μas
fwhmfac = 2 * sqrt(2 * log(2))
mpr = modify(Gaussian(), Stretch(μas2rad(50.0) ./ fwhmfac))
mimg_raw = intensitymap(mpr, grid)
mimg = mimg_raw ./ Comrade.fluxdensity(mimg_raw)


# To make the Gaussian Markov random field efficient we first precompute a bunch of quantities
# that allow us to scale things linearly with the number of image pixels. The returns a
# functional that accepts a single argument related to the correlation length of the field.
# The second argument defines the underlying random field of the Markov process. Here
# we are using a zero mean and unit variance Gaussian Markov random field.
# For this tutorial we will use the first order random field
cprior = corr_image_prior(grid, dvis)


# Now we can construct our sky model. We fix the total flux density to the observed value 1.1
# because total flux density is degenerate with a global shift in the gain amplitudes.
skym = sky(grid; ftot = 1.1, mimg, cprior)

# Unlike other imaging examples
# (e.g., [Imaging a Black Hole using only Closure Quantities](@ref)) we also need to include
# a model for the instrument, i.e., gains. The gains will be broken into two components
#   - Gain amplitudes which are typically known to 10-20%, except for LMT, which has amplitudes closer to 50-100%.
#   - Gain phases which are more difficult to constrain and can shift rapidly.

# Rather than treating every integration as independent, we will use the time-correlated
# [`GaussMarkovStationPrior`](@ref). For the gain *amplitudes* each station's log-gain series is
# a stationary [`OrnsteinUhlenbeck`](@ref) process (the continuous-time AR(1) process)
# whose marginal standard deviation `σ` and correlation time `τ` (in hours) can either be
# fixed numbers or hyperparameters that are fit alongside the gains — pass a
# `Distribution` to fit a hyperparameter with that prior.

# The gain *phases* live on the circle: the likelihood only sees a phase through `exp(iθ)`,
# so a real-line (Gaussian) prior on a phase creates spurious posterior modes at 2π shifts.
# We therefore use the circular process [`WrappedBrownian`](@ref), whose wrapped-normal
# transitions make the prior exactly 2π-periodic — all wrapped modes are equivalent, and
# the fitted coherence time `τ` is unbiased by phase wraps. In the visibility domain the
# process decorrelates as `exp(-Δt/τ)`, so `τ` is the phase coherence time in hours — the
# same units as the amplitude chain's `τ`. Starting each chain uniformly on the circle
# (`init = UniformInit()`) absorbs the per-track phase offset, so no separate offset term
# is needed. The data measure only phase differences between stations, so at each time
# stamp `SensitiveReference` fixes the phase of one station to zero: the one with the largest
# total data weight. A time stamp at which that station did not observe gets another
# reference.

# We set `centered = true` for the amplitude chains, which can help with mixing/
# divergences in HMC sampling when every gain is strongly data-constrained. The wrapped
# phase chains keep the default [`NonCentered`](@ref) coordinates: each phase's coordinate
# is its scaled step onto the previous one, so the flat target is `N(0, I)` and the chain's
# own correlation — which a diagonal mass matrix cannot absorb, and which couples a whole
# station's phases to the image structure at once — is not handed to the sampler. Sheet
# weights keep those coordinates proper, so the sampler sees a single mode rather than the
# 2π-shifted copies the phase periodicity would otherwise produce, and the circular model
# itself is exactly unchanged.

# To reduce repetition we define small helpers that build the amplitude and phase
# processes,
ou_amp(σ0) = GaussMarkovStationPrior(IntegSeg(); Ti = OrnsteinUhlenbeck(σ = VLBIExponential(σ0), τ = VLBIInverseGamma(1.0, -log(0.1) * 0.1)), centered = true)
wb_phase(τ0) = GaussMarkovStationPrior(IntegSeg(); Ti = WrappedBrownian(τ = VLBIInverseGamma(1.0, -log(0.1) * τ0)), init = UniformInit())

# Just like the sky model, we use the `@instrument` macro to bundle the Jones matrices and
# their priors in one block. Each Jones term is a `@jones` block whose `name ~ ArrayPrior(...)`
# lines are its priors and whose body builds and returns the Jones matrix.
@instrument function instrument()
    return @jones begin
        lg ~ ArrayPrior(ou_amp(0.2); LM = ou_amp(0.5))
        gp ~ ArrayPrior(wb_phase(0.5); refant = SensitiveReference(0.0))
        ## A single complex gain for each station.
        return Jones(exp(complex(lg, gp)))
    end
end
intmodel = instrument()


# To form the posterior we just combine the skymodel, instrument model and the data. To utilize
# gradients of the posterior we also need to load `Enzyme.jl`. Under the hood, Comrade will use
# Enzyme to compute the gradients of the posterior.
using Enzyme
post = VLBIPosterior(dvis; sky = skym, instrument = intmodel);

# ## Optimization and Sampling

# Now we need to actually compute our image. For this we will first follow standard approaches in
# VLBI and find the maximum a posteriori (MAP) estimate of the image and instrument model.
# This is done using the `estimate_mode` function which accepts the posterior, an optimization
# algorithm, and some keyword arguments. For this tutorial we will use the L-BFGS algorithm.
# For more information about the optimization algorithms available see the Optimization.jl
# [docs](https://docs.sciml.ai/Optimization/stable/).
using Optimization, OptimizationLBFGSB
xopt, sol = estimate_mode(
    post, LBFGSB(); initial_params = prior_sample(rng, post),
    maxiters = 2000, g_tol = 1.0e-1
);

# !!! warning
#     Fitting gains tends to be very difficult, meaning that optimization can take a lot longer.
#     The upside is that we usually get nicer images.
#-
# First we will evaluate our fit by plotting the residuals
using CairoMakie
using DisplayAs
res = residuals(post, xopt)
fieldplot(res[1], :uvdist, :res) |> DisplayAs.PNG |> DisplayAs.Text

# These look reasonable, although there may be some minor overfitting. This could be
# improved in a few ways, but that is beyond the goal of this quick tutorial.
# Plotting the image, we see that we have a much cleaner version of the closure-only image from
# [Imaging a Black Hole using only Closure Quantities](@ref).
g = spatialgrid(fovx, fovy, 128, 128)
img = intensitymap(skymodel(post, xopt), g)
imageviz(img, size = (500, 400)) |> DisplayAs.PNG |> DisplayAs.Text


# Because we also fit the instrument model, we can inspect their parameters.
# First, let's query the posterior object with the optimal parameters to get
# the instrument model.
intopt = instrumentmodel(post, xopt)
# This returns the gain of every station, time stamp and frequency channel of the data as an
# array with the dimensions `(Ant, Ti, Fr)`; a station without data at a time stamp holds `NaN`.
# To visualize the gains we use the fitted parameters, which are `StationArray`s holding the gain
# terms as a flat vector with metadata about the stations, time, and frequency. The
# `caltableplot` function plots them directly. We will first plot the gain phases.
gphase = angle.(cis.(Comrade.stationparams(xopt.instrument.gp)))
caltableplot(gphase) |> DisplayAs.PNG |> DisplayAs.Text

# Due to the a priori calibration of the data, the gain phases are quite stable and just drift
# over time. ALMA (AA) is the reference whenever it observed. It did not observe the scan near
# 2.4 UT, where LMT is the reference instead, so the other stations' phases jump on that scan.


# We can also plot the gain amplitudes
gamp = exp.(Comrade.stationparams(xopt.instrument.lg))
caltableplot(gamp) |> DisplayAs.PNG |> DisplayAs.Text
# Here we find relatively stable gains for most stations. The exception is LMT which
# has a large offset after 2.5 UT. This is a known issue with the LMT in 2017 and is
# due to pointing issues. However, we can see the power of simultaneous imaging and
# instrument modeling as we are able to solve for the gain amplitudes and get a reasonable
# image.

# Because the amplitude and phase processes have fitted hyperparameters, their samples are
# named tuples with a `params` field holding the gain series and a `hyperparams` field
# holding the process hyperparameters, nested under each station's name. Let's look at the
# fitted amplitude variability `σ` and correlation time `τ` (in hours) for each station,
xopt.instrument.lg.hyperparams
# and the per-station phase coherence times `τ` (also in hours)
xopt.instrument.gp.hyperparams
# !!! warning
#     Joint MAP estimates of hierarchical hyperparameters are systematically biased: the
#     mode prefers smaller `σ` and longer `τ` than the truth. Use the posterior samples
#     below for reliable hyperparameter inference.

# # Why we should Sample from the Posterior
# One problem with the MAP estimate is that it does not provide uncertainties on the image.
# That is we are unable to statistically assess which components of the image are certain.
# Comrade is really a Bayesian imaging and calibration package for VLBI. Therefore, our
# goal is to sample from the posterior distribution of the image and instrument model.
# This is a very high-dimensional distribution with typically 1,000 - 100,000 parameters.
# To sample from this very high dimensional distribution, Comrade has an array of samplers
# that can be used. However, note that `Comrade` also satisfies the `LogDensityProblems.jl`
# interface. Therefore, you can use any package that supports `LogDensityProblems.jl` if you
# have your own fancy sampler.
# -
# For this example, we will use HMC, specifically the NUTS algorithm. For
# However, due to the need to sample a large number of gain parameters, constructing the posterior
# can take a few minutes. Therefore, for this tutorial, we will only do a quick preliminary
# run.
#-
using AdvancedHMC
chain = sample(rng, post, NUTS(0.8), 700; n_adapts = 500, initial_params = xopt, progress = false)
#-
# !!! note
#     The above sampler will store the samples in memory, i.e. RAM. For large models this
#     can lead to out-of-memory issues. To avoid this we recommend using the
#     `saveto = DiskStore()` kwargs which periodically saves the samples to disk limiting memory
#     useage. You can load the chain using `load_samples(diskout)` where `diskout` is
#     the object returned from sample.
#-


# Now we prune the adaptation phase
chain = chain[(begin + 500):end]

#-
# !!! warning
#     This should be run for likely an order of magnitude more steps to properly estimate expectations of the posterior
#-


# Now that we have our posterior, we can put error bars on all of our plots above.
# Let's start by finding the mean and standard deviation of the gain phases
mchain = Comrade.rmap(mean, chain);
schain = Comrade.rmap(std, chain);
# Now we can use the measurements package to automatically plot everything with error bars.
# First we create a `caltable` the same way but making sure all of our variables have errors
# attached to them. For the hierarchical (Gauss-Markov) terms we only want the gain series,
# so we unwrap the `(params, hyperparams)` named tuples with `Comrade.stationparams`.
using Measurements
gmeas = map(
    (x, y) -> Measurements.measurement.(Comrade.stationparams(x), Comrade.stationparams(y)),
    mchain.instrument, schain.instrument
)
ctable_am = caltable(exp.(gmeas.lg))
ctable_ph = caltable(angle.(cis.(gmeas.gp)))

# Now let's plot the phase curves
caltableplot(ctable_ph) |> DisplayAs.PNG |> DisplayAs.Text
#-
# and now the amplitude curves
caltableplot(ctable_am) |> DisplayAs.PNG |> DisplayAs.Text

# Finally let's construct some representative image reconstructions.
samples = skymodel.(Ref(post), chain[begin:5:end])
imgs = intensitymap.(samples, Ref(g))

mimg = mean(imgs)
simg = std(imgs)
fig = Figure(; size = (700, 700));
axs = [Axis(fig[i, j], xreversed = true, aspect = 1) for i in 1:2, j in 1:2]
image!(axs[1, 1], mimg, colormap = :afmhot); axs[1, 1].title = "Mean"
image!(axs[1, 2], simg ./ (max.(mimg, 1.0e-8)), colorrange = (0.0, 2.0), colormap = :afmhot);axs[1, 2].title = "Frac. Uncer."
image!(axs[2, 1], imgs[1], colormap = :afmhot);
image!(axs[2, 2], imgs[end], colormap = :afmhot);
hidedecorations!.(axs)
fig |> DisplayAs.PNG |> DisplayAs.Text


# And viola, you have just finished making a preliminary image and instrument model reconstruction.
# In reality, you should run the `sample` step for many more MCMC steps to get a reliable estimate
# for the reconstructed image and instrument model parameters.

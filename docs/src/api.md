# Comrade API

## Index

```@index
Pages = ["api.md"]
```

## Model Definitions


### Models

For the description of the model API see [VLBISkyModels](https://ehtjulia.github.io/VLBISkyModels.jl/stable/).




## Data Interface


### Data Tables

```@docs
Comrade.AbstractVLBITable
Comrade.datatable
Comrade.AbstractArrayConfiguration
Comrade.EHTArrayBaselineDatum
Comrade.EHTArrayConfiguration
Comrade.ClosureConfig
Comrade.sites(::Comrade.AbstractArrayConfiguration)
Comrade.domain(::Comrade.AbstractArrayConfiguration)
Comrade.beamsize(::Comrade.AbstractArrayConfiguration)
Comrade.logclosure_amplitudes
Comrade.closure_phases
Comrade.AbstractObservationTable
Comrade.EHTObservationTable
Comrade.domain(::Comrade.AbstractObservationTable)
Comrade.arrayconfig(::Comrade.AbstractObservationTable)
Comrade.beamsize(::Comrade.AbstractObservationTable)
Comrade.sites(::Comrade.AbstractObservationTable)
Comrade.TimeTable
Comrade.Scan
Comrade.timetable
Comrade.flag
Base.filter(::Any, ::Comrade.EHTObservationTable)
Comrade.select_baseline
Comrade.add_fractional_noise
Comrade.load_array_txt
Comrade.reset_mounts!
```

### Datums

```@docs
Comrade.AbstractVisibilityDatum
Comrade.EHTCoherencyDatum
Comrade.EHTVisibilityDatum
Comrade.EHTVisibilityAmplitudeDatum
Comrade.EHTLogClosureAmplitudeDatum
Comrade.EHTClosurePhaseDatum
Comrade.triangle
Comrade.baseline
Comrade.quadrangle
```

### Data Products

```@docs
Comrade.extract_table
Comrade.Visibilities
Comrade.VisibilityAmplitudes
Comrade.ClosurePhases
Comrade.LogClosureAmplitudes
Comrade.Coherencies
```



## VLBI Modeling

### Sky Models

```@docs
Comrade.@sky
Comrade.AbstractSkyModel
Comrade.SkyModel
Comrade.FixedSkyModel
Comrade.MultiSkyModel
Comrade.idealmaps
Comrade.skymodel(::Comrade.AbstractVLBIPosterior, ::Any)
```

### Instrument Models

```@docs
Comrade.@instrument
Comrade.@jones
Comrade.CalTable
Comrade.caltable(::Comrade.SiteArray)
Comrade.siteparams
Comrade.sites(::Comrade.CalTable)
Comrade.IIDSitePrior
Comrade.GaussMarkovSitePrior
Comrade.AbstractChainParameterization
Comrade.Centered
Comrade.NonCentered
Comrade.AngleEmbedded
Comrade.AbstractGaussMarkovProcess
Comrade.OrnsteinUhlenbeck
Comrade.BrownianMotion
Comrade.WrappedBrownian
Comrade.WrappedOrnsteinUhlenbeck
Comrade.VonMisesProcess
Comrade.stationary_moments
Comrade.transition_moments
Comrade.isstationary
Comrade.AbstractInitialPrior
Comrade.StationaryInit
Comrade.FixedInit
Comrade.GaussianInit
Comrade.UniformInit
Comrade.initial_moments
Comrade.marginal_moments
Comrade.hyperprior
Comrade.materialize
Comrade.ArrayPrior
Comrade.Segmentation
Comrade.IntegSeg
Comrade.ScanSeg
Comrade.TrackSeg
Comrade.timestamps
Comrade.SingleReference
Comrade.MultiReference
Comrade.SEFDReference
Comrade.gauge_pins
Comrade.default_gauge_preference
Comrade.SingleStokesGain
Comrade.JonesG
Comrade.JonesD
Comrade.JonesR
Comrade.JonesF
Comrade.GenericJones
Comrade.JonesSandwich
Comrade.AbstractInstrumentModel
Comrade.IdealInstrumentModel
Comrade.InstrumentModel
Comrade.SiteArray
Comrade.SiteLookup
Comrade.forward_jones
Comrade.selfcal_phase
```


### Posterior Constructions

```@docs
Comrade.AbstractVLBIPosterior
Comrade.logprior
Comrade.loglikelihood
Comrade.dataproducts
Comrade.skymodel
Comrade.instrumentmodel(::Comrade.AbstractVLBIPosterior)
Comrade.instrumentmodel(::Comrade.AbstractVLBIPosterior, ::Any)
Comrade.prior_sample
Comrade.likelihood
Comrade.VLBIPosterior
Comrade.simulate_observation
Comrade.residuals
Comrade.TransformedVLBIPosterior
Comrade.ImgNormalData
Comrade.transform(::Comrade.TransformedVLBIPosterior, ::Any)
Comrade.inverse(::Comrade.TransformedVLBIPosterior, ::Any)
Comrade.ascube(::Comrade.VLBIPosterior)
Comrade.asflat(::Comrade.VLBIPosterior)
Comrade.transport_to(::Comrade.VLBIPosterior, ::Comrade.PT.AbstractStdDist)
```

### Inference
```@docs
Comrade.comrade_opt
Comrade.MemoryStore
Comrade.DiskStore
Comrade.load_samples
Comrade.PosteriorSamples
Comrade.postsamples
Comrade.samplerstats
Comrade.samplerinfo
Comrade.resample_equal
Comrade.residual
Comrade.residual_data
Comrade.chi2
Comrade.ReactantNUTS
Comrade.default_disk_callback
```

### Moves

```@docs
Comrade.AbstractMove
Comrade.MoveSet
Comrade.NormalStep
Comrade.ComponentwiseNormalStep
Comrade.SymmetricDiscreteStep
Comrade.CompensatedMove
Comrade.AbstractMoveFamily
Comrade.mh_step
Comrade.mh_steps
Comrade.move_params
Comrade.adapt_scales!
Comrade.ChainHyperMove
Comrade.PhaseSheetMove
Comrade.chain_hyper_moves
Comrade.flux_gain_move
Comrade.CoordinateView
Comrade.check_move
Comrade.check_family
Comrade.check_moveset
Comrade.move_summary
Comrade.move_seconds
```

The protocol a move implements, and the helpers for writing and checking one:

```@docs
Comrade.propose
Comrade.step_distribution
Comrade.move_name
Comrade.nmembers
Comrade.member_name
Comrade.likelihood_invariant
Comrade.context_data
Comrade.traceable
Comrade.move_context
Comrade.update_context!
Comrade.step_label
Comrade.component_coords
Comrade.component_label
Comrade.node
Comrade.coords
Comrade.value
Comrade.latent
```

## Misc

```@docs
Comrade.site_tuple
Comrade.dirty_image
Comrade.dirty_beam
Comrade.beamsize
Comrade.apply_fluctuations
Comrade.apply_fluctuations!
Comrade.UnitFluxMap
Comrade.corr_image_prior
Comrade.rmap
```

## Internal (Not Public API)

```@docs
Comrade.build_datum
Comrade.ObservedSkyModel
Comrade.forward_model_map
Comrade.fixed_indices

```

### Data Internals (Internal)

```@docs
Comrade.extract_amp
Comrade.extract_cphase
Comrade.extract_lcamp
Comrade.extract_vis
Comrade.extract_coherency
Comrade.closure_designmat
Comrade.elevation_parallactic
Comrade.ecef_to_geodetic
Comrade.build_closure_config

```

## Plotting


**Warning**
A user must first load `Makie` or a `Makie` backend, e.g., `CairoMakie` to use this functionality

```@docs
Comrade.plotfields
Comrade.plotfields!
Comrade.axisfields
Comrade.plotcaltable
Comrade.baselineplot
Comrade.baselineplot!
ComradeMakieExt.BaselinePlot
```
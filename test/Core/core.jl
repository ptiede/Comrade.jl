#println(PyCall.libpython)
using Pyehtim
using Comrade
using FFTW
using Statistics
using Test
using Plots
using VLBIImagePriors

include(joinpath(@__DIR__, "observation.jl"))
include(joinpath(@__DIR__, "observation_vlbifiles.jl"))
include(joinpath(@__DIR__, "partially_fixed.jl"))
include(joinpath(@__DIR__, "refant.jl"))
include(joinpath(@__DIR__, "selfcal.jl"))
include(joinpath(@__DIR__, "gauge.jl"))
include(joinpath(@__DIR__, "gauge_instrument.jl"))
include(joinpath(@__DIR__, "gauss_markov.jl"))
include(joinpath(@__DIR__, "models.jl"))
include(joinpath(@__DIR__, "imgnormal.jl"))
include(joinpath(@__DIR__, "bayes.jl"))
include(joinpath(@__DIR__, "posteriorsamples.jl"))
include(joinpath(@__DIR__, "stacked_move.jl"))
include(joinpath(@__DIR__, "samplers.jl"))
include(joinpath(@__DIR__, "moves.jl"))
LONG_MOVE_TESTS && include(joinpath(@__DIR__, "geweke.jl"))
include(joinpath(@__DIR__, "macro.jl"))

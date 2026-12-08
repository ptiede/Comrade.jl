#if lowercase(get(ENV, "CI", "false")) == "true"
#    include("install_pycall.jl")
#end
using Pkg, Distributions
using ChainRulesTestUtils
using Pyehtim
using Optimization
using Comrade
using Test
using LinearAlgebra
using CairoMakie
import Plots
using Serialization

#using PyCall

include(joinpath(@__DIR__, "test_util.jl"))

# Pkg.develop(PackageSpec(url = "https://github.com/ptiede/ComradeBase.jl"))
@testset "Comrade.jl" begin
    include(joinpath(@__DIR__, "Core/core.jl"))
    include(joinpath(@__DIR__, "ext/comradekineticsamplers.jl"))
    include(joinpath(@__DIR__, "ext/comradeahmc.jl"))
    include(joinpath(@__DIR__, "ext/comradeabstractmcmc.jl"))
    include(joinpath(@__DIR__, "ext/comrademcmcdiagnostictools.jl"))
    include(joinpath(@__DIR__, "ext/comradeoptimization.jl"))
    include(joinpath(@__DIR__, "ext/comradepigeons.jl"))
    include(joinpath(@__DIR__, "ext/comradedynesty.jl"))
    include(joinpath(@__DIR__, "ext/comradenested.jl"))
    include(joinpath(@__DIR__, "ext/comradereactant.jl"))
    include(joinpath(@__DIR__, "ext/comradereactant_stacked.jl"))
end

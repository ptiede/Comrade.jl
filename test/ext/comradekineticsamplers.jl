using Comrade
using Comrade.Samplers: test_interface
using KineticSamplers: KineticSampler, MCLMC, IsokineticParameters, PooledAdaptation
using LogDensityProblems: LogDensityProblems
using Random
using Test

struct KSStdNormal
    d::Int
end
LogDensityProblems.capabilities(::Type{KSStdNormal}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(ℓ::KSStdNormal) = ℓ.d
LogDensityProblems.logdensity_and_gradient(::KSStdNormal, θ) = (-sum(abs2, θ) / 2, -θ)

@testset "ComradeKineticSamplersExt" begin
    d, K = 3, 4
    Θ0 = randn(Xoshiro(7), d, K)
    fixed = KineticSampler(MCLMC(); adaptation = IsokineticParameters(0.4, 1.5, ones(d)), n = 10)
    pooled = KineticSampler(MCLMC(); adaptation = PooledAdaptation(3000; block = 10))
    test_interface(Xoshiro.(1:K), KSStdNormal(d), fixed, Θ0)
    test_interface(Xoshiro.(1:K), KSStdNormal(d), pooled, Θ0; nwarmup = 2)
end

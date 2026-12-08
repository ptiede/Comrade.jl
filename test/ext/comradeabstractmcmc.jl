using AdvancedHMC: NUTS
using Comrade
using Comrade.Samplers: Samplers, test_interface
using LogDensityProblems: LogDensityProblems
using Random
using Statistics
using Test

struct AMCMCStdNormal
    d::Int
end
LogDensityProblems.capabilities(::Type{AMCMCStdNormal}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(ℓ::AMCMCStdNormal) = ℓ.d
LogDensityProblems.logdensity(::AMCMCStdNormal, θ) = -sum(abs2, θ) / 2
LogDensityProblems.logdensity_and_gradient(::AMCMCStdNormal, θ) = (-sum(abs2, θ) / 2, -θ)

@testset "ComradeAbstractMCMCExt" begin
    d, K = 3, 4
    ℓ = AMCMCStdNormal(d)
    Θ0 = randn(Xoshiro(7), d, K)
    test_interface(Xoshiro.(1:K), ℓ, NUTS(0.8), Θ0)

    @test Samplers.getparams(Samplers.initialize(Xoshiro.(1:K), ℓ, NUTS(0.8), Θ0)) == Θ0
    @test_throws "got 3 generators for 4 chains" Samplers.initialize(Xoshiro.(1:3), ℓ, NUTS(0.8), Θ0)

    rngs = Xoshiro.(1:K)
    state = Samplers.initialize(rngs, ℓ, NUTS(0.8), Θ0)
    for _ in 1:300
        _, state = Samplers.step_warmup(rngs, ℓ, NUTS(0.8), state; n_adapts = 300)
    end
    draws = map(1:1000) do _
        _, state = Samplers.step(rngs, ℓ, NUTS(0.8), state)
        return copy(Samplers.getparams(state))
    end
    X = reduce(hcat, draws)
    @test all(abs.(mean(X; dims = 2)) .< 0.15)
    @test all(abs.(var(X; dims = 2) .- 1) .< 0.2)
    @test length(Samplers.getstats(state).step_size) == K
end

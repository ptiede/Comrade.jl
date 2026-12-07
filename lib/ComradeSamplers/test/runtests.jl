using ComradeSamplers
using ComradeSamplers: initialize, step, step_warmup, warmup_done, getparams, setparams!!, getstats,
    test_interface
using KineticSamplers: KineticSampler, MCLMC, IsokineticParameters, PooledAdaptation
using LogDensityProblems: LogDensityProblems
using Random
using Test

# Random-walk Metropolis on `model(θ)`, one column per chain, updating the state in place.
struct RandomWalk
    scale::Float64
end

struct RandomWalkState{M <: AbstractMatrix, A <: AbstractVector{Bool}}
    Θ::M
    accepted::A
end

function ComradeSamplers.initialize(rng, model, ::RandomWalk, Θ)
    return RandomWalkState(copy(Θ), fill(false, size(Θ, 2)))
end

function ComradeSamplers.step(rng, model, s::RandomWalk, state)
    for (k, θ) in zip(eachindex(state.accepted), eachcol(state.Θ))
        θ′ = θ .+ s.scale .* randn(rng, length(θ))
        state.accepted[k] = log(rand(rng)) < model(θ′) - model(θ)
        state.accepted[k] && (θ .= θ′)
    end
    return state.Θ, state
end

ComradeSamplers.getparams(state::RandomWalkState) = state.Θ
ComradeSamplers.getstats(state::RandomWalkState) = (; accepted = count(state.accepted))

function ComradeSamplers.setparams!!(model, state::RandomWalkState, Θ)
    state.Θ .= Θ
    return state
end

# Accepts any size: the conformance helper must report it.
struct Lenient end
struct LenientState{M}
    Θ::M
end
ComradeSamplers.initialize(rng, model, ::Lenient, Θ) = LenientState(copy(Θ))
ComradeSamplers.step(rng, model, ::Lenient, state) = nothing, state
ComradeSamplers.getparams(state::LenientState) = state.Θ
ComradeSamplers.setparams!!(model, ::LenientState, Θ) = LenientState(Θ)

# Records results instead of reporting them, so failing checks can be inspected.
struct RecordingTestSet <: Test.AbstractTestSet
    description::String
    results::Vector{Any}
end
RecordingTestSet(description; kwargs...) = RecordingTestSet(description, [])
Test.record(ts::RecordingTestSet, result) = (push!(ts.results, result); result)
function Test.finish(ts::RecordingTestSet)
    Test.get_testset_depth() > 0 && Test.record(Test.get_testset(), ts)
    return ts
end
flat_results(ts::RecordingTestSet) = mapreduce(flat_results, vcat, ts.results; init = [])
flat_results(result) = [result]

stdnormal(θ) = -sum(abs2, θ) / 2

struct StdNormal
    d::Int
end
LogDensityProblems.capabilities(::Type{StdNormal}) = LogDensityProblems.LogDensityOrder{1}()
LogDensityProblems.dimension(ℓ::StdNormal) = ℓ.d
LogDensityProblems.logdensity_and_gradient(::StdNormal, θ) = (stdnormal(θ), -θ)

@testset "ComradeSamplers" begin
    @testset "defaults" begin
        rng = Xoshiro(1)
        s = RandomWalk(0.5)
        state = initialize(rng, stdnormal, s, zeros(3, 2))
        @test warmup_done(s, state)
        @test getstats(nothing) == NamedTuple()

        Θ = copy(getparams(state))
        _, state = step_warmup(Xoshiro(2), stdnormal, s, state)
        _, expected = step(Xoshiro(2), stdnormal, s, RandomWalkState(Θ, fill(false, 2)))
        @test getparams(state) == getparams(expected)
    end

    @testset "conformance" begin
        test_interface(Xoshiro(3), stdnormal, RandomWalk(0.5), randn(Xoshiro(4), 3, 4))
        test_interface(Xoshiro(3), stdnormal, RandomWalk(0.5), randn(Xoshiro(4), 3, 1); nwarmup = 0)
    end

    @testset "KineticSamplers" begin
        d, K = 3, 4
        Θ0 = randn(Xoshiro(7), d, K)
        fixed = KineticSampler(MCLMC(); adaptation = IsokineticParameters(0.4, 1.5, ones(d)), n = 10)
        pooled = KineticSampler(MCLMC(); adaptation = PooledAdaptation(3000; block = 10))
        test_interface(Xoshiro.(1:K), StdNormal(d), fixed, Θ0)
        test_interface(Xoshiro.(1:K), StdNormal(d), pooled, Θ0; nwarmup = 2)
    end

    @testset "conformance failures are reported" begin
        ts = @testset RecordingTestSet "lenient" begin
            test_interface(Xoshiro(5), stdnormal, Lenient(), randn(Xoshiro(6), 3, 2))
        end
        failures = filter(r -> !(r isa Test.Pass), flat_results(ts))
        @test length(failures) == 1
        @test only(failures) isa Test.Fail
    end

    @testset "error hint without Test" begin
        ext = Base.get_extension(ComradeSamplers, :ComradeSamplersTestExt)
        @test !isnothing(ext)
        msg = sprint(Base.showerror, MethodError(test_interface, (1,)))
        @test !occursin("using Test", msg)
    end
end

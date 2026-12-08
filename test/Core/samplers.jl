using Comrade: Samplers
using Comrade.Samplers: initialize, step, step_warmup, adapt!!, warmup_done, getparams,
    setparams!!, getstats, test_interface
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

function Samplers.initialize(rng, model, ::RandomWalk, Θ)
    return RandomWalkState(copy(Θ), fill(false, size(Θ, 2)))
end

function Samplers.step(rng, model, s::RandomWalk, state)
    for (k, θ) in zip(eachindex(state.accepted), eachcol(state.Θ))
        θ′ = θ .+ s.scale .* randn(rng, length(θ))
        state.accepted[k] = log(rand(rng)) < model(θ′) - model(θ)
        state.accepted[k] && (θ .= θ′)
    end
    return state.Θ, state
end

Samplers.getparams(state::RandomWalkState) = state.Θ
Samplers.getstats(state::RandomWalkState) = (; accepted = count(state.accepted))

function Samplers.setparams!!(model, state::RandomWalkState, Θ)
    state.Θ .= Θ
    return state
end

# A random walk whose warmup steps must each be followed by `adapt!!`.
struct HostAdapted
    walk::RandomWalk
end

mutable struct HostAdaptedState{S}
    walk::S
    pending::Bool
end

Samplers.initialize(rng, model, s::HostAdapted, Θ) =
    HostAdaptedState(initialize(rng, model, s.walk, Θ), false)
function Samplers.step(rng, model, s::HostAdapted, state)
    transition, state.walk = step(rng, model, s.walk, state.walk)
    return transition, state
end
function Samplers.step_warmup(rng, model, s::HostAdapted, state)
    state.pending && error("step_warmup called without adapt!! after the previous one")
    state.pending = true
    return step(rng, model, s, state)
end
function Samplers.adapt!!(rng, model, ::HostAdapted, state)
    state.pending = false
    return state
end
Samplers.getparams(state::HostAdaptedState) = getparams(state.walk)
function Samplers.setparams!!(model, state::HostAdaptedState, Θ)
    state.walk = setparams!!(model, state.walk, Θ)
    return state
end

# Accepts any size: the conformance helper must report it.
struct Lenient end
struct LenientState{M}
    Θ::M
end
Samplers.initialize(rng, model, ::Lenient, Θ) = LenientState(copy(Θ))
Samplers.step(rng, model, ::Lenient, state) = nothing, state
Samplers.getparams(state::LenientState) = state.Θ
Samplers.setparams!!(model, ::LenientState, Θ) = LenientState(Θ)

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

@testset "Samplers" begin
    @testset "defaults" begin
        rng = Xoshiro(1)
        s = RandomWalk(0.5)
        state = initialize(rng, stdnormal, s, zeros(3, 2))
        @test warmup_done(s, state)
        @test adapt!!(rng, stdnormal, s, state) === state
        @test getstats(nothing) == NamedTuple()

        Θ = copy(getparams(state))
        _, state = step_warmup(Xoshiro(2), stdnormal, s, state)
        _, expected = step(Xoshiro(2), stdnormal, s, RandomWalkState(Θ, fill(false, 2)))
        @test getparams(state) == getparams(expected)
    end

    @testset "conformance" begin
        test_interface(Xoshiro(3), stdnormal, RandomWalk(0.5), randn(Xoshiro(4), 3, 4))
        test_interface(Xoshiro(3), stdnormal, RandomWalk(0.5), randn(Xoshiro(4), 3, 1); nwarmup = 0)
        test_interface(Xoshiro(3), stdnormal, HostAdapted(RandomWalk(0.5)), randn(Xoshiro(4), 3, 2))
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
        @test !isnothing(Base.get_extension(Comrade, :ComradeTestExt))
        msg = sprint(Base.showerror, MethodError(test_interface, (1,)))
        @test !occursin("using Test", msg)
    end
end

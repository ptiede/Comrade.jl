module ComradeSamplersTestExt

using ComradeSamplers: ComradeSamplers, step, step_warmup, warmup_done, getparams,
    setparams!!, getstats
using Test: @test, @testset, @test_throws

function ComradeSamplers.test_interface(rng, model, sampler, Θ0; nwarmup = 2, nsteps = 2)
    d, K = size(Θ0)
    @testset "ComradeSamplers interface: $(nameof(typeof(sampler)))" begin
        state = check_step(step(rng, model, sampler; initial_params = Θ0), d, K)
        for _ in 1:nwarmup
            @test warmup_done(sampler, state) isa Bool
            state = check_step(step_warmup(rng, model, sampler, state), d, K)
        end
        for _ in 1:nsteps
            state = check_step(step(rng, model, sampler, state), d, K)
        end

        state = setparams!!(model, state, copy(Θ0))
        @test Array(getparams(state)) ≈ Array(Θ0)
        state = check_step(step(rng, model, sampler, state), d, K)

        @test_throws DimensionMismatch setparams!!(model, state, similar(Θ0, d + 1, K))
    end
    return nothing
end

function check_step(result, d, K)
    @test result isa Tuple{Any, Any}
    _, state = result
    @test size(getparams(state)) == (d, K)
    @test getstats(state) isa NamedTuple
    return state
end

end

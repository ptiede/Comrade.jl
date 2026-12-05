module ComradeOptimizationExt

using Comrade

using Optimization
using Distributions
using LinearAlgebra
using LogDensityProblems
using Optimization: SciMLBase

function Optimization.OptimizationFunction(post::Comrade.TransformedVLBIPosterior, args...; kwargs...)
    ℓ(x, p = post) = -logdensityof(p, x)
    if isnothing(Comrade.admode(post))
        return SciMLBase.OptimizationFunction(ℓ, args...; kwargs...)
    else
        function grad(G, x, p)
            (_, dx) = Comrade.LogDensityProblems.logdensity_and_gradient(post, x)
            G .= -dx
            return G
        end
        return SciMLBase.OptimizationFunction(ℓ, args...; grad = grad, kwargs...)
    end
end

"""
    estimate_mode(post::AbstractVLBIPosterior, opt, args...; initial_params = nothing, lb = nothing, ub = nothing, transport_method = nothing, kwargs...)

The mode of the posterior `post`, found with the optimizer `opt`. Returns the parameters at the
mode and the `Optimization.jl` solution.

!!! warning
    To use use a gradient optimizer with AD, `VLBIPosterior` must be created with a specific `admode` specified.
    The `admode` can be a union of `Nothing` and `<:EnzymeCore.Mode` types. We recommend
    using `Enzyme.set_runtime_activity(Enzyme.Reverse)`.


## Arguments

 - `post` : The posterior to optimize, a `VLBIPosterior` or one already in a latent space
   (e.g. `ascube(post)`).
 - `opt` : The optimizer to use. This can be any optimizer from `Optimization.jl`.
 - `args` : Additional arguments passed to the `Optimization`, `solve` method

## Keyword Arguments

 - `initial_params` : The initial parameters to start the optimization. If `nothing` then
    the initial parameters are sampled from the prior. If not `nothing` then the initial
    parameters are transformed to the transformed space.
 -  `lb`: The lower bounds for the parameters. This is expected to be a NamedTuple of a similar structure as samples from the posterior.
 - `ub` : The upper bounds for the parameters. This is expected to be a NamedTuple of a similar structure as samples from the posterior.
 - `transport_method`: The latent space to optimize in, as for `sample`: `StdUniform()` for the unit
                hypercube, `TVFlat()` for ℝⁿ, or `nothing` to choose between them from the optimizer's
                bounds and gradient requirements and the dimension of the posterior. With `nothing`,
                a posterior already in a latent space keeps it.
 - `kwargs` : Additional keyword arguments passed `Optimization.jl` `solve` method.

"""
function Comrade.estimate_mode(
        post::Comrade.AbstractVLBIPosterior, opt, args...;
        initial_params = nothing, lb = nothing, ub = nothing, transport_method = nothing, kwargs...
    )

    (!isnothing(lb) & isnothing(ub)) && throw(ArgumentError("You specified lower bounds but not upper bounds. Please specify both or neither."))
    (!isnothing(ub) & isnothing(lb)) && throw(ArgumentError("You specified upper bounds but not lower bounds. Please specify both or neither."))

    tpost = _transport_heuristic(post, opt, lb, transport_method)
    if !SciMLBase.allowsbounds(opt)
        isnothing(lb) || throw(ArgumentError("the optimizer $(nameof(typeof(opt))) does not support bounds, but `lb` and `ub` were given"))
        Comrade._is_cube(tpost) && throw(
            ArgumentError(
                "the unit hypercube needs an optimizer that supports bounds, and $(nameof(typeof(opt))) " *
                    "does not; use an unbounded space (e.g. the default `asflat`) or a bounded optimizer"
            )
        )
    end
    f = OptimizationFunction(tpost)

    if isnothing(initial_params)
        initial_params = prior_sample(tpost)
    else
        initial_params = Comrade.inverse(tpost, initial_params)
    end


    lbt = nothing
    ubt = nothing

    if Comrade._is_cube(tpost)
        lbt = fill(0.0001, dimension(tpost))
        ubt = fill(0.9999, dimension(tpost))
    end

    if SciMLBase.allowsbounds(opt) && !isnothing(lb)
        lbt = Comrade.inverse(tpost, lb)
        ubt = Comrade.inverse(tpost, ub)
    end


    prob = OptimizationProblem(f, initial_params, tpost; lb = lbt, ub = ubt)
    sol = solve(prob, opt, args...; kwargs...)
    return Comrade.transform(tpost, sol), sol
end

_transport_heuristic(tpost::Comrade.TransformedVLBIPosterior, opt, lb, ::Nothing) = tpost

@noinline function _transport_heuristic(post, opt, lb, transport_method)
    if isnothing(transport_method)
        # If bounds if no gradient then the cubic transform is the most appropriate
        if SciMLBase.requiresbounds(opt) && !SciMLBase.requiresgradient(opt)
            return ascube(post)
            # If bounds and gradients but the size of the problem is small then we still use the cubic transform
        elseif SciMLBase.requiresbounds(opt) && Comrade.dimension(post) < 100
            return ascube(post)
        elseif SciMLBase.requiresbounds(opt) && !isnothing(lb)
            return asflat(post)
        elseif SciMLBase.requiresbounds(opt) && (isnothing(lb))
            throw(
                ArgumentError(
                    "You are using the $(nameof(typeof(opt))) optimizer which requires bounds, is high dimensional, and wants gradients.\n" *
                        "`asflat` is the best choice here but it requires you to manually specify the bounds.\n" *
                        "Please specify the bounds for the optimization problem."
                )
            )
        else
            return asflat(post)
        end
    else
        return Comrade.transport_to(post, transport_method)
    end
end

end

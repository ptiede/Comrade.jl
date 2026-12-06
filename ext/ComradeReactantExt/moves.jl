function Comrade.prepare_device(state::Comrade.MoveState, ::ReactantEx)
    return Reactant.to_rarray(state; track_numbers = Number)
end

# One batched program over the chains: `Ops.batch` maps over leading dimensions, so the chain
# dimension moves from last to first on the way in and back on the way out.
function Comrade.map_chains(f, Θ::Reactant.TracedRArray{<:Any, 2}, args...)
    inputs = (Θ, args...)
    in_skeleton = skeleton(inputs)
    out_skeleton = Ref{Any}()
    function chain(xs...)
        out = f(first(rebuild(in_skeleton, xs))...)
        out_skeleton[] = skeleton(out)
        return leaves(out)
    end
    ins = Reactant.TracedRArray[chain_first(a) for a in leaves(inputs)]
    outs = Reactant.Ops.batch(chain, ins, [size(Θ, 2)])
    nout = nleaves(out_skeleton[])
    length(outs) == nout || error(
        "map_chains: the batched program returned $(length(outs)) arrays for $nout results; " *
            "results that alias each other or an input are not supported"
    )
    return first(rebuild(out_skeleton[], map(chain_last, Tuple(outs))))
end

chain_first(a) = permutedims(a, (ndims(a), 1:(ndims(a) - 1)...))
chain_last(a) = permutedims(a, (2:ndims(a)..., 1))

leaves(a::AbstractArray) = (a,)
leaves(a::Union{Tuple, NamedTuple}) = reduce((l, b) -> (l..., leaves(b)...), Tuple(a); init = ())

nleaves(::Nothing) = 1
nleaves(s::Union{Tuple, NamedTuple}) = sum(nleaves, s; init = 0)

skeleton(::AbstractArray) = nothing
skeleton(a::Union{Tuple, NamedTuple}) = map(skeleton, a)

rebuild(::Nothing, xs) = first(xs), Base.tail(xs)
rebuild(::Tuple{}, xs) = (), xs
function rebuild(s::Tuple, xs)
    a, xs = rebuild(first(s), xs)
    b, xs = rebuild(Base.tail(s), xs)
    return (a, b...), xs
end
function rebuild(s::NamedTuple{N}, xs) where {N}
    v, xs = rebuild(Tuple(s), xs)
    return NamedTuple{N}(v), xs
end

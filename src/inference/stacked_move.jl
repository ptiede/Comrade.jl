export StackedMove

"""
    StackedMove(moves; name = "stack[<type name>]")

Moves of one concrete type stored compactly, so that one compiled step serves every member.
A `StackedMove` behaves as a read-only vector of its members: `length(s)`, `s[k]` and
iteration, in the iteration order of `moves`. A sweep of a [`MoveSampler`](@ref) steps
the members in that order.

Each field of the member type is stored once:

  - an array field, which must have the same axes in every member, as one array with a
    trailing member dimension;
  - a number field other than a `Bool` as a vector over members;
  - any other field (`Bool` flags, transform nodes, optics, closures, …), which must be
    `isequal` in every member, as its single value.

`s[k]` rebuilds member `k`, so the member type needs a constructor taking all its fields in
order. `name` labels the stack in statistics and errors.

Throws if `moves` is empty, if the moves differ in type, in
[`likelihood_invariant`](@ref), [`updates`](@ref) or [`reads`](@ref), if a field does not
stack, or if a member cannot be rebuilt from its fields.
"""
struct StackedMove{T, I, F <: NamedTuple}
    name::String
    n::Int
    fields::F
    function StackedMove{T, I}(name, n, fields::F) where {T, I, F}
        return new{T, I, F}(name, n, fields)
    end
end

function StackedMove(moves; name = nothing)
    moves = collect(moves)
    isempty(moves) && throw(ArgumentError("a StackedMove needs at least one move"))
    m1 = first(moves)
    T = typeof(m1)
    for (k, m) in enumerate(moves)
        typeof(m) === T || throw(
            ArgumentError(
                "moves of a StackedMove must share one concrete type: member 1 is a $T, " *
                    "member $k is a $(typeof(m)); list them separately or make one stack per type"
            )
        )
        likelihood_invariant(m) == likelihood_invariant(m1) || throw(
            ArgumentError(
                "moves of a StackedMove must agree in likelihood_invariant: members 1 and $k differ"
            )
        )
        isequal((updates(m), reads(m)), (updates(m1), reads(m1))) || throw(
            ArgumentError(
                "moves of a StackedMove must update and read the same parameters: members 1 " *
                    "and $k differ"
            )
        )
    end
    fields = NamedTuple{fieldnames(T)}(
        map(f -> stack_field(f, [getfield(m, f) for m in moves]), fieldnames(T))
    )
    I = likelihood_invariant(m1)
    s = StackedMove{T, I}(something(name, "stack[$(nameof(T))]"), length(moves), fields)
    check_rebuild(s, m1)
    return s
end

function stack_field(f, vals::AbstractVector{<:AbstractArray})
    a1 = first(vals)
    for (k, v) in enumerate(vals)
        axes(v) == axes(a1) || throw(
            DimensionMismatch(
                "field $f does not stack: member 1 has axes $(axes(a1)), member $k has axes " *
                    "$(axes(v)); list those moves separately or make two stacks"
            )
        )
    end
    return stack(vals)
end

stack_field(f, vals::AbstractVector{<:Number}) = vals
stack_field(f, vals::AbstractVector{Bool}) = shared_field(f, vals)
stack_field(f, vals) = shared_field(f, vals)

function shared_field(f, vals)
    v1 = first(vals)
    for (k, v) in enumerate(vals)
        isequal(v, v1) || throw(
            ArgumentError(
                "field $f does not stack: it is a Bool or neither an array nor a number, so " *
                    "it must be equal in every member, but members 1 and $k differ; " *
                    "list those moves separately or make two stacks"
            )
        )
    end
    return v1
end

function check_rebuild(s::StackedMove{T}, m1) where {T}
    args = map(v -> member_field(v, 1), values(s.fields))
    rebuilds = applicable(ConstructionBase.constructorof(T), args...) && let m = s[1]
        m isa T && all(f -> isequal(getfield(m, f), getfield(m1, f)), fieldnames(T))
    end
    rebuilds || throw(
        ArgumentError(
            "a StackedMove of $T cannot rebuild its members: $T needs a constructor taking " *
                "all of its fields in order, returning a $T"
        )
    )
    return nothing
end

function Base.getindex(s::StackedMove{T}, k) where {T}
    return ConstructionBase.constructorof(T)(map(v -> member_field(v, k), values(s.fields))...)
end

member_field(v::AbstractVector, k) = _rget(v, k)
member_field(a::AbstractArray, k) = a[ntuple(_ -> Colon(), ndims(a) - 1)..., k]
member_field(v, k) = v

Base.length(s::StackedMove) = s.n
Base.eltype(::Type{<:StackedMove{T}}) where {T} = T
Base.iterate(s::StackedMove, k = 1) = k > length(s) ? nothing : (s[k], k + 1)

move_name(s::StackedMove) = s.name
likelihood_invariant(::StackedMove{T, I}) where {T, I} = I
step_distribution(s::StackedMove) = step_distribution(s[1])

MoveBlocks(view::CoordinateView, s::StackedMove) = MoveBlocks(view, s[1])

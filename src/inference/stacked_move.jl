export StackedMove, SequentialStack, SeparableStack, stack_kind, member

"""
    SequentialStack()

The [`stack_kind`](@ref) of a [`StackedMove`](@ref) whose members take one step each in
member order, each accepted or rejected on the full density change.
"""
struct SequentialStack end

"""
    SeparableStack()

The [`stack_kind`](@ref) of a [`StackedMove`](@ref) whose members all propose from the same
point in one step and are accepted or rejected each on its own density change. For a member
of such a stack, the second value [`propose`](@ref) returns is that member's full log-density
change (its prior change plus its log-determinant), not only the log-determinant.
"""
struct SeparableStack end

"""
    StackedMove(moves; separable = false, name = "stack[<type name>]")

Moves of one concrete type stored as one move, so that one compiled step serves every
member. Members are numbered `1:nmembers(s)` in the iteration order of `moves`.

Each field of the member type is stored once:

  - an array field, which must have the same axes in every member, as one array with a
    trailing member dimension;
  - a number field as a vector over members;
  - any other field (transform nodes, paths, closures, …), which must be `isequal` in every
    member, as its single value.

[`member`](@ref)`(s, k)` rebuilds member `k`, so the member type needs a constructor taking
all its fields in order. Member `k` is named `"<name>[k]"` in statistics. `separable = true` makes a [`SeparableStack`](@ref), otherwise a
[`SequentialStack`](@ref); see [`stack_kind`](@ref).

Throws if `moves` is empty, if the moves differ in type or in
[`likelihood_invariant`](@ref), if a field does not stack, or if a member cannot be rebuilt
from its fields.
"""
struct StackedMove{T, K, F <: NamedTuple} <: AbstractMove
    name::String
    n::Int
    fields::F
    kind::K
    function StackedMove{T}(name, n, fields::F, kind::K) where {T, K, F}
        return new{T, K, F}(name, n, fields, kind)
    end
end

function StackedMove(moves; separable::Bool = false, name = nothing)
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
    end
    fields = NamedTuple{fieldnames(T)}(
        map(f -> stack_field(f, [getfield(m, f) for m in moves]), fieldnames(T))
    )
    kind = separable ? SeparableStack() : SequentialStack()
    s = StackedMove{T}(something(name, "stack[$(nameof(T))]"), length(moves), fields, kind)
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

function stack_field(f, vals)
    v1 = first(vals)
    for (k, v) in enumerate(vals)
        isequal(v, v1) || throw(
            ArgumentError(
                "field $f does not stack: it is neither an array nor a number, so it must be " *
                    "equal in every member, but members 1 and $k differ; " *
                    "list those moves separately or make two stacks"
            )
        )
    end
    return v1
end

function check_rebuild(s::StackedMove{T}, m1) where {T}
    args = map(v -> member_field(v, 1), values(s.fields))
    rebuilds = applicable(ConstructionBase.constructorof(T), args...) && let m = member(s, 1)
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

"""
    member(s::StackedMove, k)

Member `k` of `s`, rebuilt from its fields.
"""
function member(s::StackedMove{T}, k) where {T}
    return ConstructionBase.constructorof(T)(map(v -> member_field(v, k), values(s.fields))...)
end

member_field(v::AbstractVector, k) = v[k]
member_field(a::AbstractArray, k) = copy(selectdim(a, ndims(a), k))
member_field(v, k) = v

"""
    stack_kind(s::StackedMove)

[`SequentialStack`](@ref)`()` or [`SeparableStack`](@ref)`()`.
"""
stack_kind(s::StackedMove) = s.kind

nmembers(s::StackedMove) = s.n
member_name(s::StackedMove, k) = "$(s.name)[$k]"
move_name(s::StackedMove) = s.name
likelihood_invariant(s::StackedMove) = likelihood_invariant(member(s, 1))

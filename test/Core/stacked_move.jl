using Comrade
using OffsetArrays
using Test

struct _StackToy{V <: AbstractVector, F} <: Comrade.AbstractMove
    i::Int
    w::V
    f::F
    invariant::Bool
end
_StackToy(i, w, f = sin) = _StackToy(i, w, f, true)
Comrade.likelihood_invariant(m::_StackToy) = m.invariant

struct _NamedToy <: Comrade.AbstractMove
    name::String
    i::Int
end

struct _DerivedToy <: Comrade.AbstractMove
    i::Int
    twice::Int
    _DerivedToy(i) = new(i, 2i)
end

adder(a) = x -> x + a

samefields(a, b) = typeof(a) === typeof(b) &&
    all(f -> isequal(getfield(a, f), getfield(b, f)), fieldnames(typeof(a)))

@testset "StackedMove" begin
    moves = [_StackToy(1, [1.0, 2.0]), _StackToy(3, [3.0, 4.0]), _StackToy(5, [5.0, 6.0])]
    s = StackedMove(moves)

    @testset "construction" begin
        @test Comrade.nmembers(s) == 3
        @test Comrade.member_name.(Ref(s), 1:3) == ["stack[_StackToy][1]", "stack[_StackToy][2]", "stack[_StackToy][3]"]
        @test Comrade.move_name(s) == "stack[_StackToy]"
        @test Comrade.move_name(StackedMove(moves; name = "toys")) == "toys"
        @test Comrade.member_name(StackedMove(moves; name = "toys"), 2) == "toys[2]"
        @test stack_kind(s) === SequentialStack()
        @test stack_kind(StackedMove(moves; separable = true)) === SeparableStack()
        @test s.fields.w == [1.0 3.0 5.0; 2.0 4.0 6.0]
        @test s.fields.i == [1, 3, 5]
        @test s.fields.f === sin
        @test StackedMove([_StackToy(k, [1.0], adder(1.0)) for k in 1:2]).fields.f(1.0) == 2.0
        @test Comrade.likelihood_invariant(s)
        @test samefields(member(StackedMove((_StackToy(2, [0.0]),)), 1), _StackToy(2, [0.0]))
    end

    @testset "member round trip" begin
        @test all(k -> samefields(member(s, k), moves[k]), eachindex(moves))
    end

    @testset "construction errors" begin
        @test_throws "a StackedMove needs at least one move" StackedMove(_StackToy[])
        @test_throws "must share one concrete type: member 1 is a _StackToy{Vector{Float64}, typeof(sin)}, member 2 is a" StackedMove(
            [_StackToy(1, [1.0]), _StackToy(2, 1:1)]
        )
        @test_throws "must agree in likelihood_invariant: members 1 and 2 differ" StackedMove(
            [_StackToy(1, [1.0]), _StackToy(2, [1.0], sin, false)]
        )
        @test_throws "field w does not stack: member 1 has axes (Base.OneTo(2),), member 2 has axes (Base.OneTo(3),)" StackedMove(
            [_StackToy(1, [1.0, 2.0]), _StackToy(2, [1.0, 2.0, 3.0])]
        )
        @test_throws "field f does not stack: it is neither an array nor a number, so it must be equal in every member, but members 1 and 2 differ" StackedMove(
            [_StackToy(1, [1.0], adder(1.0)), _StackToy(2, [1.0], adder(2.0))]
        )
        @test_throws "field name does not stack" StackedMove([_NamedToy("a", 1), _NamedToy("b", 2)])
        @test_throws "_DerivedToy needs a constructor taking all of its fields in order" StackedMove(
            [_DerivedToy(1), _DerivedToy(2)]
        )
    end

    @testset "generic indexing" begin
        so = StackedMove(OffsetVector(moves, -1))
        @test Comrade.nmembers(so) == 3
        @test all(k -> samefields(member(so, k), moves[k]), eachindex(moves))

        ow = [_StackToy(k, OffsetVector([k, k + 1.0], 0:1)) for k in 1:2]
        sw = StackedMove(ow)
        @test all(k -> samefields(member(sw, k), ow[k]), eachindex(ow))
        @test axes(member(sw, 2).w) == (0:1,)
    end
end

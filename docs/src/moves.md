```@meta
CurrentModule = Comrade
```

# Writing and using moves

!!! warning "Experimental"
    The move API is experimental. It may change, including removals, in minor releases.

A move is a Metropolis–Hastings transition on the latent point of a posterior. A correct
move leaves the posterior invariant, so it can be interleaved with the transitions of any
MCMC sampler that also leaves the posterior invariant. Moves target directions that
gradient samplers explore slowly, for example a degeneracy between the total flux and the
gain amplitudes, the 2π ambiguity of a gain phase, or the hyperparameters of a gain chain
against the chain values.

## What a move does

A move acts on the base latent point `x` of the posterior, in one of two spaces:

  - the flat space of [`asflat`](@ref), or
  - the standard normal space of `transport_to(post, StdNormal())`.

A move names the parameters it changes, as optics such as `@optic(_.sky.f1)`. Given `x`, a
step `u` is drawn from the move's step distribution, and the move proposes new latent
coordinates for those parameters, which give the proposal `x′`. The proposal is accepted
with probability `min(1, α)`,

```math
\log \alpha = \ell(x') - \ell(x) + \log\left|\det \frac{\partial x'}{\partial x}\right|,
```

where ``\ell`` is the log density in the base space. This is a valid Metropolis–Hastings
step when the reverse step `-u` returns `x′` to `x` and is drawn with the same probability as
`u`.

In both spaces the log density is ``\ell(x) = \log p(y \mid T(x)) + \log \pi(x)``, where
``T`` maps the latent point to the model parameters and ``\pi`` is the prior density of the
latent point. Only the prior terms that hold the changed parameters are evaluated for the
change in ``\log \pi``. In the standard normal space ``\log \pi(x)`` is
``-\lVert x \rVert^2/2`` up to a constant; in the flat space it is the prior density of
``T(x)`` times the Jacobian of ``T``. A move that leaves the likelihood unchanged
([`likelihood_invariant`](@ref)) is accepted from the change in ``\log \pi`` and the
log-determinant alone, without evaluating the likelihood.

## Using moves

### Built-in moves

A [`CoordinateView`](@ref) maps parameters, named by optics of field names such as
`@optic(_.instrument.lg)`, to latent coordinates in a chosen space. Comrade provides these
moves:

  - [`flux_gain_move`](@ref): a [`FluxGainMove`](@ref) that trades a scalar flux parameter
    against the gain log-amplitudes, keeping `F · exp(power · g)` fixed;
  - [`phase_sheet_moves`](@ref): a stack of [`PhaseSheetMove`](@ref)s, each adding `±2π` to
    one site's path of a real-line Gauss–Markov phase chain, from a free point up to the next
    point the model fixes;
  - [`chain_hyper_moves`](@ref): a stack of [`ChainHyperMove`](@ref)s, one per fitted
    hyperparameter and site of a Gauss–Markov chain term, each updating the hyperparameter
    while keeping the chain values fixed;
  - [`CompensatedMove`](@ref): a random-walk move that shifts one latent coordinate of a
    parameter and recomputes another parameter to compensate (see
    [A compensated move](@ref)).

The two stacks are [`StackedMove`](@ref)s: many moves of one type, stored together and
stepped one after another (see [Stacked moves](@ref)).

### Building a `MoveSampler`

A [`MoveSampler`](@ref) holds a list of moves and stacks and how to run them:

```julia
using Comrade

sp = StdNormal()
view = CoordinateView(post, sp)
fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
hyper = chain_hyper_moves(view, @optic(_.instrument.lg))

ms = MoveSampler(
    post, (fg, sheet, hyper); space = sp,
    sweeps = [5, 1, 2], initial_scale = [0.05, nothing, 0.5],
)
```

Each entry of the list, a single move or a stack, is called an entry below. A single move is
an entry of one member. The options are per entry: a number applies to every entry and a
vector gives one value per entry.

  - `sweeps`: the sweeps of each entry per step. A sweep steps every member of the entry
    once, in order.
  - `initial_scale`: the starting step scale `τ` of every member of an entry with a
    [`NormalStep`](@ref). It is ignored for an entry with a [`SignStep`](@ref), whose value
    may be `nothing`.
  - `target_accept`: the acceptance rate each step scale is adapted toward during warmup
    (default `0.45`).
  - `keep_steps`: also keep the `logα` and `accepted` of every step in the statistics
    (default `false`).

Entry names ([`move_name`](@ref)) must be distinct. The moves, the `MoveSampler`, and the
posterior it steps must all use the same latent space; a step throws an error otherwise. A
`MoveSampler` does not check that its moves are correct: check each new move with
[`check_move`](@ref) first (see [Checking a move](@ref)).

### Stepping

A `MoveSampler` implements the [Sampler interface](@ref) (`Comrade.Samplers`: `initialize`,
`step`, `step_warmup`, `getparams`, `setparams!!`, `getstats`). The sampler holds only its configuration; the chains, the step scales
and the statistics of the last step are in a [`MoveState`](@ref):

```julia
using Random
using Comrade: Samplers

rng = Random.default_rng()
tpost = transport_to(post, sp)
Θ0 = reduce(hcat, [prior_sample(rng, tpost) for _ in 1:4])

state = Samplers.initialize(rng, tpost, ms, Θ0)
for i in 1:1000
    Θ, state = Samplers.step_warmup(rng, tpost, ms, state)
    i % 100 == 0 && @info "moves after warmup step $i\n" * move_table(ms, state)
end
for i in 1:1000
    Θ, state = Samplers.step(rng, tpost, ms, state)
end
```

The chains are a `d × K` matrix with one latent point per column; a single chain is a
`d × 1` matrix. `Samplers.initialize` moves nothing. Each step runs the entries in order on
every chain, each for its `sweeps`. A step writes the new chains, scales and statistics into
the arrays of the state it is given and returns a state holding those arrays: use only the
returned state, and copy `Θ` or `Samplers.getparams(state)` to keep them past the next step.
`Samplers.initialize` copies `Θ0`, and `Samplers.setparams!!` copies the chains it is given, so
steps never overwrite the caller's arrays. A proposal with a NaN acceptance ratio is rejected.
All chains draw their random numbers from `rng`.

`step_warmup` also adapts the log step scale of each member by a Robbins–Monro recursion
toward `target_accept`, on the acceptance probability averaged over the chains (see
[`MoveSampler`](@ref)); `step` keeps the scales fixed.

### With another sampler

Moves interleave with the steps of another sampler on the same chains: hand the sampler's
positions to the move state with `Samplers.setparams!!`, step, and read the moved
positions back with `Samplers.getparams`. A sampler that caches the log density or
gradient at the old positions must recompute them.

```julia
function run_chains(ms, tpost, Θ0, rng; nwarmup, nsamples)
    state = Samplers.initialize(rng, tpost, ms, Θ0)
    Θ = Samplers.getparams(state)
    for i in 1:(nwarmup + nsamples)
        Θ = my_sampler_step(Θ)
        state = Samplers.setparams!!(tpost, state, Θ)
        move = i <= nwarmup ? Samplers.step_warmup : Samplers.step
        Θ, state = move(rng, tpost, ms, state)
    end
    return Θ, state
end
```

With KineticSamplers loaded, its samplers implement the `Samplers` functions, so one loop runs
both samplers on the same chains, a move step after each block of KineticSamplers steps;
the moves adapt while KineticSamplers warms up.
`Samplers.setparams!!` on a KineticSamplers state recomputes the log density and gradient at the
moved positions. The gradient of `tpost` needs Enzyme.

```julia
import KineticSamplers as KS
using Enzyme

function run_chains(ms, tpost, Θ0, rng; nwarmup, nsamples)
    K = size(Θ0, 2)
    ks = KS.KineticSampler(KS.MCLMC(); adaptation = KS.PooledAdaptation(nwarmup))
    rngs = [Xoshiro(rand(rng, UInt)) for _ in 1:K]
    kstate = Samplers.initialize(rngs, tpost, ks, Θ0)
    mstate = Samplers.initialize(rng, tpost, ms, Θ0)
    draws = []
    while length(draws) < nsamples
        warm = !Samplers.warmup_done(ks, kstate)
        step = warm ? Samplers.step_warmup : Samplers.step
        transition, kstate = step(rngs, tpost, ks, kstate)
        warm && (kstate = Samplers.adapt!!(rngs, tpost, ks, kstate))
        mstate = Samplers.setparams!!(tpost, mstate, Samplers.getparams(kstate))
        _, mstate = step(rng, tpost, ms, mstate)
        kstate = Samplers.setparams!!(tpost, kstate, Samplers.getparams(mstate))
        warm || push!(draws, copy(transition))
    end
    return draws, kstate, mstate
end
```

Each transition holds the positions of the block's KineticSamplers steps, `d × n × K`; the
move step comes after them. `Samplers.adapt!!` runs KineticSamplers' host-side warmup
update after each warmup block; a `MoveSampler` needs no `adapt!!`, since it adapts inside
`step_warmup`. On a device, compile `step`, `step_warmup` and `setparams!!` of both samplers
once each, as in [On a device](@ref), and call `adapt!!` uncompiled. Uncompiled,
`setparams!!` on device arrays is slow, since its copy is traced again on every call.

### Reading the statistics

```julia
stats = Samplers.getstats(state)
stats.flux_gain.accepted ./ stats.flux_gain.proposed   # per-member acceptance rates
state.τ                                                 # step scales of each entry
print(move_table(ms, state))
```

`Samplers.getstats` returns the statistics of the last step, one entry per entry of the
sampler keyed by its move name: `proposed`, `accepted` and `sum_accept_prob` (the summed
acceptance probabilities), each a vector over the entry's members, summed over the step's
sweeps and chains. With `keep_steps = true`, `per_step` also holds the `logα` and `accepted`
of every step. [`move_table`](@ref) formats them, or the sum of the statistics of several
steps passed as `stats`.

A `MoveState` holds plain arrays, so saving it (for example with `Serialization.serialize`)
between steps checkpoints the moves.

### On a device

With a posterior moved to a Reactant device, compile `step` and `step_warmup` once each and
call the compiled functions. The chains step in one batched program whose size does not
depend on their number, the random numbers are drawn on the device from a `ReactantRNG`, and
the step scales adapt on the device. The compiled `step` reuses the buffers of the state it is
given.

```julia
using Reactant

ex = Comrade.ComradeBase.ReactantEx()
tdev = transport_to(Comrade.prepare_device(post, ex), sp)
state = Samplers.initialize(rng, tpost, ms, Θ0)  # on the host
state = Comrade.prepare_device(state, ex)
drng = Reactant.ReactantRNG(Reactant.to_rarray(rand(rng, UInt64, 2)))

step = @compile Samplers.step(drng, tdev, ms, state)
warmup = @compile Samplers.step_warmup(drng, tdev, ms, state)
for i in 1:1000
    Θ, state = warmup(drng, tdev, ms, state)
end
for i in 1:1000
    Θ, state = step(drng, tdev, ms, state)
end
```

The sampler `ms` is built from the host posterior. Every device array the moves or the
posterior read is copied once per chain inside the batched program.

## Writing a move

A move is a subtype of [`AbstractMove`](@ref). Its fields hold the optics of the parameters
it changes and any plain data it needs, such as indices or masks. It implements:

  - [`propose`](@ref)`(move, blocks, read, u) -> (new, logdet)`: the proposal with the
    step `u`;
  - [`step_distribution`](@ref)`(move)`: [`NormalStep`](@ref)`()`, a scalar
    `u ~ N(0, τ²)`, or [`SignStep`](@ref)`()`, `u = ±1` with equal probability and no scale.

Optional methods:

  - [`updates`](@ref)`(move)`: the parameters the move changes, as a tuple of optics. The
    default is the fields of the move that are optics. They must not share latent
    coordinates.
  - [`reads`](@ref)`(move)` (default `()`): parameters `propose` reads without changing them.
  - [`likelihood_invariant`](@ref)`(move)` (default `false`): declares that the move leaves
    the likelihood unchanged, so it is accepted without evaluating the likelihood.
  - [`move_name`](@ref)`(move)` (default: the type name): the name in logs and statistics.

These functions are not exported, so extend them as `Comrade.propose` and so on.

`propose` receives `blocks` and `read`, tuples of the [`Block`](@ref)s of the parameters in
`updates(move)` and `reads(move)`, in that order, at the current point. A block holds a
parameter's latent coordinates and the transform that maps them to its value:

  - `Comrade.value(b)`: the parameter's value; `Comrade.value(b, y)` its value at the latent
    coordinates `y`;
  - `Comrade.latent(b)`: the latent coordinates; `Comrade.latent(b, v)` the latent
    coordinates that give the parameter the value `v`.

`propose` returns `new`, a tuple with the new latent coordinates of each block in `blocks`,
and `logdet = log|det ∂x′/∂x|` over those coordinates. It must not modify the blocks.
Proposing with `-u` from the proposal must return the original coordinates, with
log-determinant `-logdet`. `propose` never sees the posterior: the
[`MoveSampler`](@ref), or [`mh_step`](@ref), slices the blocks out of `x`, writes the new blocks into a copy, and
computes the change in the prior.

On a device position the moves compile with Reactant, so `propose` must trace: its control
flow must not depend on the values of the blocks or of number fields (use `ifelse`), and an
index stored in a field is read and written with `ComradeBase.rgetindex` and
`ComradeBase.rsetindex!`, because inside a stack it is a traced number.

### A custom move

If the likelihood depends on a phase `φ` only through `cos φ` and `sin φ`, and `φ` has an
unbounded prior such as a normal distribution, then shifts by `±2π` leave the likelihood
unchanged:

```julia
struct PhaseWrap{O} <: Comrade.AbstractMove
    phase::O
end

Comrade.step_distribution(::PhaseWrap) = SignStep()
Comrade.likelihood_invariant(::PhaseWrap) = true

function Comrade.propose(::PhaseWrap, (b,), read, s)
    return (Comrade.latent(b, Comrade.value(b) + 2π * s),), 0.0
end

move = PhaseWrap(@optic(_.sky.φ))
```

The field `phase` is an optic, so `updates(move)` is `(@optic(_.sky.φ),)`. For a normal
prior the latent coordinate is an affine function of `φ` in both spaces, so the
log-determinant is zero.

### A compensated move

Suppose the sky model depends on two parameters `a` and `b` only through their product
`a * b`. A [`CompensatedMove`](@ref) can random-walk the latent coordinate of `a` and set
`b′ = b a / a′`, which leaves the likelihood unchanged:

```julia
view = CoordinateView(post, sp)
ab = CompensatedMove(
    "a_b", view, @optic(_.sky.a), @optic(_.sky.b),
    (vb, old, new, read) -> vb * Comrade.value(old) / Comrade.value(new);
    likelihood_invariant = true,
)
```

The function `compensate(vb, old, new, read)` receives the value `vb` of `b` before the
move and the blocks `old` and `new` of `a` before and after the step. It returns the new
value of `b`. With log-normal priors on `a` and `b`, the latent coordinate of each is an
affine function of its logarithm in both spaces, so the latent map is a translation and the
default `logdet = 0` is correct. Otherwise pass `logdet = (vb, old, new, read) -> ...`.

## Stacked moves

A [`StackedMove`](@ref) holds many moves of one concrete type, such as random walks on
different coordinates, compactly: array fields are stored with a trailing member dimension
and number fields as vectors, so one compiled step serves every member. It behaves as a
read-only vector of its members (`length(s)`, `s[k]`, iteration); each member is an ordinary
move. The members must agree in [`likelihood_invariant`](@ref), [`updates`](@ref) and
[`reads`](@ref).

```julia
using Comrade.ComradeBase: rgetindex, rsetindex!

struct CoordinateWalk{O, I} <: Comrade.AbstractMove
    param::O
    i::I
end

Comrade.step_distribution(::CoordinateWalk) = NormalStep()

function Comrade.propose(m::CoordinateWalk, (b,), read, u)
    y = copy(Comrade.latent(b))
    rsetindex!(y, rgetindex(y, m.i) + u, m.i)
    return (y,), 0.0
end

walks = StackedMove([CoordinateWalk(@optic(_.sky), i) for i in (1, 4)])
```

A `StackedMove` is an entry of a `MoveSampler` like a single move, with one step scale per
member. A sweep steps members `1, 2, …` in turn with [`mh_step`](@ref), which also runs a
single Metropolis–Hastings step for users writing their own loop.

## Checking a move

Run [`check_move`](@ref) on every new move before using it in a sampler. It takes the move,
the posterior, and a collection of constrained parameter points, and throws an error that
names the first failed property:

```julia
θs = [prior_sample(post) for _ in 1:3]
r = check_move(move, post, θs; space = sp, τ = 0.1, nprior = 400)
```

At each point in `θs` it checks:

  - reversal: the reverse step from the proposal returns to the start, with the opposite
    log-determinant;
  - log-determinant: `logdet` agrees with a central finite-difference Jacobian (step `h`)
    over the coordinates the proposal changes;
  - invariance: a move flagged [`likelihood_invariant`](@ref) leaves the log-likelihood
    unchanged.

With `nprior > 0` it also tests that the move leaves the prior invariant: `nprior` prior
draws each take `nsteps` Metropolis–Hastings steps of the move targeting the prior, and are
compared with fresh prior draws on up to `ncoords` changed coordinates by two-sample
Kolmogorov–Smirnov tests at level `ks_alpha`. Steps are drawn at scale `τ`.

The result reports the largest reversal and log-determinant errors, the largest
log-likelihood change, and the KS statistics `ks` with their critical value `ks_critical`.
On a `StackedMove`, `check_move` checks each member and returns one result per member.

These checks do not test the acceptance step that a `MoveSampler` runs. Comrade's test suite
tests its built-in moves with Geweke's (2004) joint-distribution test
(`test/Core/geweke_utils.jl`), which does.

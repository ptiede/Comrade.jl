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

### Building a `MoveSet`

A [`MoveSet`](@ref) holds a list of moves and stacks, their step scales and their
statistics:

```julia
using Comrade

sp = StdNormal()
view = CoordinateView(post, sp)
fg = flux_gain_move(view; flux = @optic(_.sky.f1), gains = @optic(_.instrument.lg))
sheet = phase_sheet_moves(view, @optic(_.instrument.gp))
hyper = chain_hyper_moves(view, @optic(_.instrument.lg))

ms = MoveSet(
    post, (fg, sheet, hyper); space = sp,
    rounds = [5, 1, 2], initial_scale = [0.05, nothing, 0.5],
)
```

Each entry of the list, a single move or a stack, is called an entry below. A single move is
an entry of one member. The options are per entry: a number applies to every entry and a
vector gives one value per entry.

  - `rounds`: the sweeps of each entry per call. A sweep steps every member of the entry
    once, in order.
  - `initial_scale`: the starting step scale `τ` of every member of an entry with a
    [`NormalStep`](@ref). It is ignored for an entry with a [`SignStep`](@ref), whose value
    may be `nothing`.
  - `target_accept`: the acceptance rate each step scale is adapted toward during warmup
    (default `0.45`).
  - `recorder`: what records the statistics of each call; by default a
    [`MoveCounts`](@ref) (see [Reading the statistics](@ref)).

Entry names ([`move_name`](@ref)) must be distinct. The moves, the `MoveSet`, and the
sampler must all use the same latent space; a call throws an error otherwise. A `MoveSet`
does not check that its moves are correct: check each new move with [`check_move`](@ref)
first (see [Checking a move](@ref)).

### With any sampler

Call the `MoveSet` on the latent point between the sampler's steps:

```julia
using Random

function run_chain(ms, tpost, x, rng; nwarmup, nsamples)
    for i in 1:nwarmup
        x = my_sampler_step(x)
        x = ms(x, tpost, rng; adapt = true, step = i, total = nwarmup, report = i % 100 == 0)
    end
    for i in 1:nsamples
        x = my_sampler_step(x)
        x = ms(x, tpost, rng; adapt = false)
    end
    return x
end

tpost = transport_to(post, sp)
x = run_chain(ms, tpost, prior_sample(tpost), Random.default_rng(); nwarmup = 1000, nsamples = 1000)
```

`tpost` must sample in the space of the `MoveSet`. Each call runs the entries in order, each
for its `rounds` sweeps with [`mh_steps`](@ref), and returns a new array; a sampler that
caches the log density or gradient at `x` must recompute them. A proposal with a NaN
acceptance ratio is rejected.

With `adapt = true`, the log step scale of each member follows a Robbins–Monro recursion
toward `target_accept` (see [`adapt_scales!`](@ref)); with `adapt = false` the scales are
fixed. An adapting call with `report = true` (the default) logs a table of acceptance rates
and step scales over the adapting calls since the last table, labeled with `step` out of
`total`.

A sampler that runs several chains can move each one with [`Comrade.sweep_moves`](@ref) on the
entries of the `MoveSet` and pass the statistics of each to [`update_moves!`](@ref), which
adapts the scales and records the call as a call of the `MoveSet` does.

### With `ReactantNUTS`

Pass the `MoveSet` to `sample` as `between_chunks`, and request the same latent space with
`transport_method`:

```julia
using Reactant

out = sample(
    post_device, ReactantNUTS(; n_adapts = 2000), 2000;
    transport_method = sp, between_chunks = ms,
    saveto = DiskStore(name = "Results", stride = 50),
).out
```

Build the `MoveSet` from the host posterior `post`; `post_device` may be its device copy.
The moves run after every warmup chunk (`warmup_chunk`, by default the `DiskStore` stride or
`chunk_size`) and after every sampling chunk except the last, so the chunk length sets how
often they run. They adapt during warmup. The chain stores only the NUTS draws. When the
moves change the position, the next chunk recomputes the gradient and keeps the step size,
metric, and adaptation state.

With a device position, all entries run as one compiled Reactant program, built at the first
call for each posterior and position type, and the position stays on the device. The
program draws its random numbers from a device generator seeded from the host generator, so
it takes different steps than a host call with the same seed. The step scales and sweep
counts are inputs to the program, so adapting them does not recompile it. Every move must
therefore compile with Reactant (see [Writing a move](@ref)).

The method `ms(state, tpost, info, rng)` is the `between_chunks` form used by
`ReactantNUTS`. It updates `state.position`, adapts in the `:warmup` phase of `info`, and
reads `step`, `total`, and `report` from it.

### Reading the statistics

```julia
for s in move_summary(ms)
    rate = s.sampling.accepted / s.sampling.proposed
    println(s.name, ": sampling acceptance = ", rate, ", step scales = ", s.τ)
end
move_seconds(ms)   # total wall time spent in the moves
```

Each entry of [`move_summary`](@ref) has `name`, the current step scale of each member `τ`
(`nothing` for a [`SignStep`](@ref) entry), `rounds`, the total `proposed` and `accepted`
counts in `warmup` (adapting calls) and `sampling` (the others), and `members`, the same
counts per member as vectors.

These come from the default recorder, [`MoveCounts`](@ref). `MoveCounts(; output = path)`
also serializes `move_summary` to `path` after every call. Another recorder type implements
`Comrade.record!`, as described in the [`MoveCounts`](@ref) docstring.

[`move_state`](@ref) returns the step scales, adaptation counts, and statistics of a
`MoveSet`, and [`restore_moves!`](@ref) sets a `MoveSet` of the same entries back to them,
for example when resuming a run.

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
log-determinant `-logdet`. `propose` never sees the posterior: the `MoveSet`, or
[`mh_steps`](@ref), slices the blocks out of `x`, writes the new blocks into a copy, and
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

A `StackedMove` is an entry of a `MoveSet` like a single move. [`mh_steps`](@ref) also runs
it directly, on a latent point of a transformed posterior, and [`adapt_scales!`](@ref) adapts
its step scales from the statistics `mh_steps` returns:

```julia
using Random

rng = Random.default_rng()
tpost = transport_to(post, sp)
mh = MHMoves(tpost, walks; τ = 0.1, n = 10)
x = prior_sample(rng, tpost)
for i in 1:100
    x, stats = mh_steps(rng, tpost, mh, x)
    i <= 50 && adapt_scales!(mh, stats, (i - 1) * mh.n; target_accept = 0.45)
end
mh.τ                     # the step scale of each member
```

[`MHMoves`](@ref) holds the stack, one step scale per member `τ`, and the number of sweeps
per call `n`. A sweep steps members `1, 2, …` in turn with [`mh_step`](@ref). `stats` holds
the `logα` and `accepted` of each step, one row per member and one column per sweep. The
third argument of `adapt_scales!` is the number of sweeps adapted before. A single move runs
as a stack of one member: `MHMoves(tpost, move)`.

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

These checks do not test the acceptance step that a `MoveSet` runs. Comrade's test suite
tests its built-in moves with Geweke's (2004) joint-distribution test
(`test/Core/geweke_utils.jl`), which does.

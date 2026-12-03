# Moves along exact symmetries of instrument models with Gauss–Markov gain chains.

export PhaseSheetMove, phase_sheet_moves, FluxGainMove, flux_gain_move, ChainHyperMove, chain_hyper_moves

_is_chain_value(v) = v isa NamedTuple && haskey(v, :params) && haskey(v, :hyperparams)
_chain_params(v) = _is_chain_value(v) ? v.params : v
_with_chain_params(v, p) = _is_chain_value(v) ? (; params = p, hyperparams = v.hyperparams) : p

# Indices of each site's points within a `SiteArray`, in time order.
function _site_points(sa)
    st = sites(sa)
    ts = [t.t0 for t in times(sa)]
    return map(unique(st)) do s
        I = findall(==(s), st)
        s => I[sortperm(ts[I])]
    end
end

# The points of the chain at `path` that the model fixes (reference or initial values): those
# whose value does not move when the latent point does.
function _fixed_chain_points(view::CoordinateView, path)
    n = dimension(view.tbase)
    a = parent(_chain_params(value(view, zeros(n), path)))
    b = parent(_chain_params(value(view, randn(Random.Xoshiro(1), n), path)))
    return a .== b
end

"""
    PhaseSheetMove(path, mask)

A move that adds `2π u` to the points of the real-line Gauss–Markov phase chain at `path`
where `mask` is 1, with a [`SignStep`](@ref) `u = ±1`. The likelihood depends on a phase only
through `e^{iφ}`, so it is unchanged; the chain prior changes. The shift is a constant in
latent space, so the log-determinant is 0. Build these with [`phase_sheet_moves`](@ref).
"""
struct PhaseSheetMove{P <: Tuple, M <: AbstractVector} <: AbstractMove
    path::P
    mask::M
end

step_distribution(::PhaseSheetMove) = SignStep()
likelihood_invariant(::PhaseSheetMove) = true

function propose(m::PhaseSheetMove, view::CoordinateView, x, u)
    t, r = _locate_node(view.root, m.path, 0, m.path)
    v = _block_value(t, x[r])
    x′ = copy(x)
    x′[r] = _latent_vector(_block_latent_like(t, _offset_chain(v, (2π * u) .* m.mask), x))
    return x′, zero(eltype(x))
end

# `v` with `d` added to the values of its chain parameters.
function _offset_chain(v, d)
    p = _chain_params(v)
    return _with_chain_params(v, _with_data(p, parent(p) .+ d))
end
_with_data(p::SiteArray, d) = SiteArray(d, p.times, p.frequencies, p.sites)
_with_data(p, d) = d

"""
    phase_sheet_moves(view::CoordinateView, path) -> StackedMove

The [`PhaseSheetMove`](@ref)s of the real-line Gauss–Markov phase chain at `path`, e.g.
`(:instrument, :gp)`, as a `StackedMove` named `"phase_sheet[gp]"`: one member per site and
free point, shifting that site's path from the point up to the next point the model fixes
(reference or initial values), or to the end of the chain.

Throws if the chain has no free point or is wrapped.
"""
function phase_sheet_moves(view::CoordinateView, path::Tuple)
    params = _chain_params(value(view, zeros(dimension(view.tbase)), path))
    fx = _fixed_chain_points(view, path)
    moves = PhaseSheetMove{typeof(path), Vector{Float64}}[]
    for (s, I) in _site_points(params)
        free = [j for j in eachindex(I) if !fx[I[j]]]
        for j in free
            mask = zeros(length(params))
            mask[_shift_span(fx, I, j)] .= 1
            push!(moves, PhaseSheetMove(path, mask))
        end
        isempty(free) || _check_real_line(moves[end - length(free) + 1], view, s)
    end
    isempty(moves) && throw(ArgumentError("the phase chain $path has no free point"))
    return StackedMove(moves; name = "phase_sheet[$(path[end])]")
end

# Throws unless a 2π shift of site `s` survives the round trip through the chain's transform,
# which fails for a wrapped chain.
function _check_real_line(m::PhaseSheetMove, view::CoordinateView, s)
    x = zeros(dimension(view.tbase))
    x′, _ = propose(m, view, x, 1.0)
    shifted = parent(_chain_params(value(view, x, m.path))) .+ 2π .* m.mask
    back = parent(_chain_params(value(view, x′, m.path)))
    maximum(abs, back .- shifted) < sqrt(eps()) * (maximum(abs, shifted) + 1) || throw(
        ArgumentError(
            "a 2π shift of site $s of $(m.path[end]) does not round-trip through its " *
                "transform; the chain may be wrapped (a sheet move needs a real-line chain)"
        )
    )
    return nothing
end

# The positions of the path `I` a shift from its `j`-th point moves: up to the next fixed one.
function _shift_span(fx, I, j)
    e = findnext(k -> fx[k], I, j + 1)
    return I[j:(isnothing(e) ? lastindex(I) : e - 1)]
end

"""
    FluxGainMove(flux, gains, power)

A move that trades the scalar flux at path `flux` against the gain log-amplitudes at path
`gains` (a Gauss–Markov chain or per-site constants), with a [`NormalStep`](@ref): the step
is added to the flux's latent coordinate, changing the flux from `F` to `F′`, and
`log(F′/F) / power` is subtracted from every gain. The likelihood is unchanged when each
visibility depends on these only through `F · exp(power · g)`, e.g. `power = 2` when both
stations of a baseline share the log-amplitude `g`. The log-determinant is 0, which holds when
the gain shift is a constant in latent space: a whitened chain with fixed hyperparameters, or
Gaussian per-site constants. Build it with [`flux_gain_move`](@ref).
"""
struct FluxGainMove{F <: Tuple, G <: Tuple, T} <: AbstractMove
    flux::F
    gains::G
    power::T
end

step_distribution(::FluxGainMove) = NormalStep()
move_name(::FluxGainMove) = "flux_gain"
likelihood_invariant(::FluxGainMove) = true

function propose(m::FluxGainMove, view::CoordinateView, x, u)
    tf, rf = _locate_node(view.root, m.flux, 0, m.flux)
    i = first(rf)
    x′ = _with_coordinate(x, i, _rget(x, i) + u)
    c = log(_block_value(tf, x′[rf]) / _block_value(tf, x[rf])) / m.power
    tg, rg = _locate_node(view.root, m.gains, 0, m.gains)
    x′[rg] = _latent_vector(_block_latent_like(tg, _offset_chain(_block_value(tg, x[rg]), -c), x′))
    return x′, zero(eltype(x))
end

"""
    flux_gain_move(view::CoordinateView; flux, gains, power = 2) -> FluxGainMove

The [`FluxGainMove`](@ref) trading the flux at path `flux` against the gains at path `gains`.

Throws if `power` is not positive.
"""
function flux_gain_move(view::CoordinateView; flux::Tuple, gains::Tuple, power::Real = 2)
    power > 0 || throw(ArgumentError("power must be positive, got $power"))
    return FluxGainMove(flux, gains, float(power))
end

"""
    ChainHyperMove(path, shift, whitened, chains)

A move of one fitted hyperparameter `h` (one field of one site) of the Gauss–Markov chain term
at `path`, with a [`NormalStep`](@ref): the latent coordinate `shift` of `h` moves by the
step, and the term's whitened chain coordinates `z` (where the 0/1 vector `whitened`, over the
term's latent coordinates, is 1) are recomputed so that the chain values `g`, and with them
the likelihood, stay the same. With the chain density `log p(g | h)` summed over the term's
chain specs numbered `chains`, the
log-determinant `log p(g | h′) − log p(g | h) + (‖z′‖² − ‖z‖²)/2` makes the acceptance that
of `h` given the chain values. Build these with [`chain_hyper_moves`](@ref).
"""
struct ChainHyperMove{P <: Tuple, I, M <: AbstractVector, C <: Tuple} <: AbstractMove
    path::P
    shift::I
    whitened::M
    chains::C
end

step_distribution(::ChainHyperMove) = NormalStep()
likelihood_invariant(::ChainHyperMove) = true

_chain_logpdf(t, chains, g, hp) = sum(chain_term(t.dists.chains[i], g, hp) for i in chains)

function propose(m::ChainHyperMove, view::CoordinateView, x, u)
    t, r = _locate_node(view.root, m.path, 0, m.path)
    x′ = _with_coordinate(x, m.shift, _rget(x, m.shift) + u)
    y = x[r]
    v = _block_value(t, y)
    h′ = _block_value(t, x′[r]).hyperparams
    z′ = _block_latent_like(t, (; params = v.params, hyperparams = h′), x)
    g = parent(v.params)
    logdet = _chain_logpdf(t, m.chains, g, h′) - _chain_logpdf(t, m.chains, g, v.hyperparams) +
        (sum(m.whitened .* z′ .^ 2) - sum(m.whitened .* y .^ 2)) / 2
    x′[r] = z′
    return x′, logdet
end

# The latent coordinates of each chain spec: after the hyperparameters, one contiguous
# block per spec in spec order.
function _chain_blocks(t, chains, r)
    dims = [_chain_block_dim(t, c) for c in chains]
    sum(dims) == length(r) || error(
        "the chain specs take $(sum(dims)) latent coordinates, but the chain term has $(length(r))"
    )
    starts = cumsum(dims) .- dims
    return [r[s .+ (1:d)] for (s, d) in zip(starts, dims)]
end

_chain_block_dim(t::StdWhitenedHierarchicalTransform, c) = _std_dim(c, t.space)
_chain_block_dim(::WhitenedHierarchicalTransform, c) = _flat_dim(c)

"""
    chain_hyper_moves(view::CoordinateView, path) -> StackedMove

The [`ChainHyperMove`](@ref)s of the Gauss–Markov chain term at `path` (e.g.
`(:instrument, :lg)`) as a `StackedMove` named `"chain_hyper[lg]"`: one member per fitted
hyperparameter field and site, in the order of the term's latent coordinates.

Throws if `path` is not a chain term with fitted hyperparameters, or if a site's chain is
grouped, [`Centered`](@ref), [`AngleEmbedded`](@ref) or wrapped: the move needs whitened
coordinates and the chain density of each site.
"""
function chain_hyper_moves(view::CoordinateView, path::Tuple)
    t = node(view, path)
    hasproperty(t, :hnode) || throw(
        ArgumentError("$path is not a Gauss–Markov chain term with fitted hyperparameters")
    )
    r = coords(view, path)
    nh = _node_dimension(t.hnode)
    nh > 0 || throw(ArgumentError("the chain term $path fits no hyperparameters"))
    x0 = randn(Random.Xoshiro(1), dimension(view.tbase)) ./ 3
    h0 = value(view, x0, path).hyperparams
    sites = map(r[1:nh]) do j
        x1 = copy(x0)
        x1[j] += 0.1
        h1 = value(view, x1, path).hyperparams
        moved = [(s, f) for s in keys(h0) for f in keys(h0[s]) if h1[s][f] != h0[s][f]]
        length(moved) == 1 || error(
            "latent coordinate $j of $path moves the hyperparameters $moved; each " *
                "coordinate must move exactly one"
        )
        return first(only(moved))
    end
    chains = values(t.dists.chains)
    blocks = _chain_blocks(t, chains, r[(nh + 1):end])
    ix = Int[]
    for s in unique(sites)
        i = [i for (i, c) in pairs(chains) if c isa MarkovChainSpec && c.hpsel === Val(s)]
        isempty(i) && throw(
            ArgumentError(
                "site $s of $path has no per-site chain whose density chain_hyper_moves can " *
                    "evaluate (a grouped chain?); the move needs log p(g | h) of the site"
            )
        )
        all(k -> chains[k].param isa NonCentered && !is_wrapped(chains[k].process), i) || throw(
            ArgumentError(
                "site $s of $path is not a non-centered real-line chain; the move re-whitens " *
                    "the chain values, so it needs whitened coordinates and log p(g | h) of the site"
            )
        )
        append!(ix, i)
    end
    whitened = zeros(length(r))
    for i in ix
        whitened[blocks[i] .- (first(r) - 1)] .= 1
    end
    moves = [ChainHyperMove(path, j, whitened, Tuple(ix)) for j in r[1:nh]]
    return StackedMove(moves; name = "chain_hyper[$(path[end])]")
end

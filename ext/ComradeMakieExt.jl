module ComradeMakieExt

using Makie
using Comrade

function Comrade.residualplot(post::Comrade.AbstractVLBIPosterior, p; figure = (;), kwargs...)
    rows = residualrows(Comrade.residuals(post, p))
    fig = Figure(; size = (600, 350 * length(rows)), figure...)
    for (i, (title, r)) in enumerate(rows)
        axis = get(kwargs, :axis, (;))
        isempty(title) || (axis = merge((; title), axis))
        fieldplot(fig[i, 1], r, :uvdist, :res; merge(NamedTuple(kwargs), (; axis))...)
    end
    return fig
end

# The residual tables with their titles: the field names leading to each, for several fields.
residualrows(res::Tuple, title = "") = [(title, r) for r in res]
function residualrows(res::NamedTuple, title = "")
    return reduce(vcat, [residualrows(r, isempty(title) ? string(k) : string(title, ".", k)) for (k, r) in pairs(res)])
end

end

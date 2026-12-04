export ScanSeg, IntegSeg, TrackSeg

"""
    $(TYPEDEF)

The data segmentation scheme to use. This is used specify how often we want various
instrument hyperparameters to change. A user subtyping this expression must implement
the following functions:

 - [`timestamps`](@ref): Specifies the time region for each segmentation scheme given an array
"""
abstract type Segmentation end

abstract type TimeSegmentation <: Segmentation end

abstract type FrequencySegmentation <: Segmentation end

# Track is for quantities that remain static across an entire observation
"""
    $(TYPEDEF)

Data segmentation such that the quantity is constant over a `track`, i.e., the observation "night".
"""
struct TrackSeg <: TimeSegmentation end

# Scan is for quantities that are constant across a scan
"""
    $(TYPEDEF)

Data segmentation such that the quantity is constant over a `scan`. A scan includes the
records at its start and stop times, so a scan of one record is one segment. The array's
scans must not touch or overlap.
"""
struct ScanSeg <: TimeSegmentation end


# Integration is for quantities that change every integration time
"""
    $(TYPEDEF)

Data segmentation such that the quantity is constant over the time stamps in the data.
If the data is scan-averaged before then `IntegSeg` will be identical to `ScanSeg`.
"""
struct IntegSeg <: TimeSegmentation end

"""
    timestamps(seg::TimeSegmentation, array::AbstractArrayConfiguration)

Return the time stamps or really a vector of integration time regions for a
given segmentation scheme `seg` and array configuration `array`.
"""
function timestamps end

# A scan holds the records from its `start` to its `stop`, both included; a single-record scan
# has `start == stop`. Each segment is the scan widened by `δ` on both sides, so both ends lie
# inside the half-open `IntegrationTime` despite round-off, and no two segments overlap.
# Repeated scans (one per band in multi-frequency data) give one segment.
function timestamps(::ScanSeg, array)
    scans = sort!(unique(zip(array.scans.start, array.scans.stop)))
    start, stop = first.(scans), last.(scans)
    gaps = start[(begin + 1):end] .- stop[begin:(end - 1)]
    k = findfirst(<=(0), gaps)
    isnothing(k) || throw(
        ArgumentError(
            "the scan table has touching or overlapping scans: [$(start[k]), $(stop[k])] and " *
                "[$(start[k + 1]), $(stop[k + 1])] (hours); ScanSeg needs a gap between scans"
        )
    )
    δ = min(1 / 3600, minimum(gaps; init = Inf) / 4)
    return IntegrationTime.(array.mjd, (start .+ stop) ./ 2, stop .- start .+ 2δ)
end

# getscan(scans, t) = findfirst(i->scans.start[i]≤t<scans.stop[i], 1:length(scans))


function timestamps(::IntegSeg, array)
    ts = sort(unique(array[:Ti]))
    mjd = array.mjd

    # TODO build in the dt into the data format
    if length(ts) <= 1
        # arbritrarily set the dt to 1
        dt = 0.1 / 3600
    else
        dt = minimum(diff(ts))
    end
    return IntegrationTime.(mjd, ts, dt)
end

function timestamps(::TrackSeg, array)
    mjd = array.mjd

    tstart, tend = extrema(array[:Ti])
    tend = tend + 1
    dt = 2 * (tend - tstart)
    if iszero(dt)
        dt = 2 * 1 / 3600
    end
    # TODO build in the dt into the data format
    return (IntegrationTime(mjd, (tend - tstart) / 2 + tstart, dt),)
end


struct SpectralWindow <: FrequencySegmentation end


function freqchannels(::SpectralWindow, array)
    Fr = sort(unique(array[:Fr]))
    if length(Fr) > 1
        # nudge the highest channel so its half-open upper edge includes the max frequency
        Fr[end] = nextfloat(Fr[end])
    end
    return FrequencyChannel.(Fr, array.bandwidth, 1:length(Fr))
end

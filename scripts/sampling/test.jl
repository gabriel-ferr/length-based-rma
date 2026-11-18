# --------------------------------------------------------------------------------
#       This script generates NUM_INITIAL_CONDITIONS time-series for each system
#   using DEFAULT_TIMESERIES_LENGTH points per time-series.
#   Here, we generate:
#   - Gaussian white noise (GWN)
#   - Hénon map
#   - Lorenz system
#   - Harmonic oscillator
#
#   The threshold is ε = THRESHOLD_RANGE_SAMPLING[j] * dmax, where dmax is the
#   maximum distance between two points of the series.
# --------------------------------------------------------------------------------
using DrWatson
@quickactivate "Length based RMA"
include(projectdir("settings.jl"))
# --------------------------------------------------------------------------------
using BSON
using Distributions
using DynamicalSystemsBase
using PredefinedDynamicalSystems
using ProgressMeter
using RecurrenceAnalysis
using RecurrenceMicrostatesAnalysis
# --------------------------------------------------------------------------------
include(srcdir("measures.jl"))
include(srcdir("rmt.jl"))
# --------------------------------------------------------------------------------
function harmonic_oscilator!(du, u, p, _)
    ω = p
    x, v = u
    du[1] = v
    du[2] = -(ω^2) * x
end
# --------------------------------------------------------------------------------
#   results[ic, threshold, sampling ratio, system, measure, (1: RP, 2: RMA), ℓmin]
#   The RP reference does not depend on the sampling ratio: it is stored at index 1.
results = fill(NaN, NUM_INITIAL_CONDITIONS, length(THRESHOLD_RANGE_SAMPLING), length(SAMPLING_RATIO_RANGE), 4, 3, 2, 2)
# --------------------------------------------------------------------------------
@showprogress for i ∈ 1:NUM_INITIAL_CONDITIONS
    gwn = StateSpaceSet(rand(Normal(0, 1), DEFAULT_TIMESERIES_LENGTH))

    henon = nothing
    while true
        sys = PredefinedDynamicalSystems.henon(rand(Uniform(0, 1), 2); a = henon_params[1], b = henon_params[2])
        henon, _ = trajectory(sys, DEFAULT_TIMESERIES_LENGTH; Ttr = TRANSIENT_TIME)
        henon = henon[1:DEFAULT_TIMESERIES_LENGTH]
        all(isfinite, Iterators.flatten(henon)) && break
    end

    sys = PredefinedDynamicalSystems.lorenz(rand(Uniform(0, 1), 3); σ = lorenz_params[1], β = lorenz_params[2], ρ = lorenz_params[3])
    lorenz, _ = trajectory(sys, DEFAULT_TIMESERIES_LENGTH * 0.2 + 1; Ttr = TRANSIENT_TIME * 0.2, Δt = 0.2)
    lorenz = lorenz[1:DEFAULT_TIMESERIES_LENGTH]

    sys = CoupledODEs(harmonic_oscilator!, rand(2), ho_params)
    ho, _ = trajectory(sys, DEFAULT_TIMESERIES_LENGTH * 0.01 + 1; Ttr = TRANSIENT_TIME * 0.01, Δt = 0.01)
    ho = ho[1:DEFAULT_TIMESERIES_LENGTH]

    input = [gwn, henon, lorenz, ho]

    # -----
    #   Maximum pairwise distance, without building the distance matrix.
    dmax = [recurrence_threshold(RecurrenceThresholdScaled(1.0, maximum), x) for x in input]
    # -----

    for j ∈ eachindex(THRESHOLD_RANGE_SAMPLING)
        for s ∈ eachindex(input)
            ε = dmax[s] * THRESHOLD_RANGE_SAMPLING[j]
            rp = RecurrenceMatrix(input[s], ε)
            # -----
            results[i, j, 1, s, 1, 1, 1] = dl_average(rp.data; lmin = 1, theiler=0)
            results[i, j, 1, s, 1, 1, 2] = dl_average(rp.data; lmin = 2, theiler=0)

            results[i, j, 1, s, 2, 1, 1] = trappingtime(rp; lmin = 1, theiler=0)
            results[i, j, 1, s, 2, 1, 2] = trappingtime(rp; lmin = 2, theiler=0)

            results[i, j, 1, s, 3, 1, 1] = mean_recurrence_time_v2(rp; wmin = 1)
            results[i, j, 1, s, 3, 1, 2] = mean_recurrence_time_v2(rp; wmin = 2)
            # -----
            for n ∈ eachindex(SAMPLING_RATIO_RANGE)
                ratio = SAMPLING_RATIO_RANGE[n]
                results[i, j, n, s, 1, 2, 1] = complexity(RecurrenceAverageDiagonal(1, ε; ratio = ratio), input[s])
                results[i, j, n, s, 1, 2, 2] = complexity(RecurrenceAverageDiagonal(2, ε; ratio = ratio), input[s])

                results[i, j, n, s, 2, 2, 1] = complexity(RecurrenceTrappingTime(1, ε; ratio = ratio), input[s])
                results[i, j, n, s, 2, 2, 2] = complexity(RecurrenceTrappingTime(2, ε; ratio = ratio), input[s])

                results[i, j, n, s, 3, 2, 1] = complexity(RecurrenceMeanTime(1, ε; ratio = ratio), input[s])
                results[i, j, n, s, 3, 2, 2] = complexity(RecurrenceMeanTime(2, ε; ratio = ratio), input[s])
            end
            # -----
        end
    end
end
# --------------------------------------------------------------------------------
BSON.@save datadir("results_sampling.bson") results

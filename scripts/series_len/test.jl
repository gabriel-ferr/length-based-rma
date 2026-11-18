# --------------------------------------------------------------------------------
#       This script generates NUM_INITIAL_CONDITIONS time-series for each system
#   using TIMESERIES_LENGTH_RANGE[j] points per time-series.
#   Here, we generate:
#   - Gaussian white noise (GWN)
#   - Hénon map
#   - Lorenz system
#   - Harmonic oscillator
#
#   The threshold ε is set from a fixed recurrence rate (FIXED_RECURRENCE_RATE) with
#   `recurrence_threshold(GlobalRecurrenceRate(rr), x)`, so that changing the series
#   length does not change the RR (with ε = fraction of the maximum distance, the RR
#   of the GWN grows with the length, because its extreme values grow).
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
results = Array{Float64, 5}(undef, NUM_INITIAL_CONDITIONS, length(TIMESERIES_LENGTH_RANGE), 4, 3, 2)
thresholds = Array{Float64, 3}(undef, NUM_INITIAL_CONDITIONS, length(TIMESERIES_LENGTH_RANGE), 4)
rr_rp = Array{Float64, 3}(undef, NUM_INITIAL_CONDITIONS, length(TIMESERIES_LENGTH_RANGE), 4)
# --------------------------------------------------------------------------------
@showprogress for i ∈ 1:NUM_INITIAL_CONDITIONS
    for j ∈ eachindex(TIMESERIES_LENGTH_RANGE)
        len = TIMESERIES_LENGTH_RANGE[j]

        gwn = StateSpaceSet(rand(Normal(0, 1), len))

        henon = nothing
        while true
            sys = PredefinedDynamicalSystems.henon(rand(Uniform(0, 1), 2); a = henon_params[1], b = henon_params[2])
            henon, _ = trajectory(sys, len; Ttr = TRANSIENT_TIME)
            henon = henon[1:len]
            all(isfinite, Iterators.flatten(henon)) && break
        end

        sys = PredefinedDynamicalSystems.lorenz(rand(Uniform(0, 1), 3); σ = lorenz_params[1], β = lorenz_params[2], ρ = lorenz_params[3])
        lorenz, _ = trajectory(sys, len * 0.2 + 1; Ttr = TRANSIENT_TIME * 0.2, Δt = 0.2)
        lorenz = lorenz[1:len]

        sys = CoupledODEs(harmonic_oscilator!, rand(2), ho_params)
        ho, _ = trajectory(sys, len * 0.01 + 1; Ttr = TRANSIENT_TIME * 0.01, Δt = 0.01)
        ho = ho[1:len]

        input = [gwn, henon, lorenz, ho]
        # --------------------------------------------------------------------------------
        for s ∈ eachindex(input)
            ε = recurrence_threshold(GlobalRecurrenceRate(FIXED_RECURRENCE_RATE), input[s])
            thresholds[i, j, s] = ε

            rp = RecurrenceMatrix(input[s], ε)
            rr_rp[i, j, s] = recurrencerate(rp; theiler = 0)
            # -----
            results[i, j, s, 1, 1] = dl_average(rp.data; lmin = 2, theiler=0)
            results[i, j, s, 2, 1] = trappingtime(rp; lmin = 2, theiler=0)
            results[i, j, s, 3, 1] = mean_recurrence_time_v2(rp; wmin = 2)
            # -----
            results[i, j, s, 1, 2] = complexity(RecurrenceAverageDiagonal(2, ε), input[s])
            results[i, j, s, 2, 2] = complexity(RecurrenceTrappingTime(2, ε), input[s])
            results[i, j, s, 3, 2] = complexity(RecurrenceMeanTime(2, ε), input[s])
        end
        # --------------------------------------------------------------------------------
    end
end
# --------------------------------------------------------------------------------
BSON.@save datadir("results_series_len.bson") results thresholds rr_rp

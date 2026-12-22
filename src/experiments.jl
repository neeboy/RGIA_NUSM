# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

"""Create a stable random continuous MIMO system; inputs = q, outputs = p."""
function random_mimo_config(; inputs::Integer=4, outputs::Integer=5,
                            order::Integer=4, tend::Real=100.0, seed::Integer=123,
                            input_type::Symbol=:ms,
                            downsampling_type::Symbol=:random)
    q, p, n = Int(inputs), Int(outputs), Int(order)
    q > 0 && p > 0 && n > 0 || throw(ArgumentError("dimensions must be positive"))
    rng = MersenneTwister(seed)
    Araw = randn(rng, n, n)
    shift = maximum(real.(eigvals(Araw))) + 0.6
    A = Araw - shift .* Matrix{Float64}(I, n, n)
    B = 1.2 .* randn(rng, n, q)
    C = randn(rng, p, n)
    for i in 1:p
        C[i, :] ./= norm(C[i, :])
    end
    D = 0.05 .* randn(rng, p, q)
    ost = p == 1 ? [3] : round.(Int, range(3, 8; length=p))
    config = SystemConfig(A=A, B=B, C=C, D=D, n0=n, p=p, q=q,
                          tend=Float64(tend), seed=Int(seed), input_type=input_type,
                          downsampling_type=downsampling_type,
                          ist_factors=ones(Int, q), ost_factors=ost)
    validate_config(config)
    return config
end

"""Run the same four experiments as script_RGIA_NUSM.m on shared data."""
function run_experiment(config::SystemConfig=default_config();
                        data::Union{Nothing, NUSMData}=nothing,
                        sequence::Union{Nothing, NUSMSequence}=nothing,
                        verbose::Bool=true)
    validate_config(config)
    actual_data = data
    if actual_data === nothing
        verbose && println("Generating reproducible input, noise and sampling masks (seed=$(config.seed))…")
        actual_data, _ = generate_model_data(config)
    end
    actual_sequence = sequence === nothing ? make_nusm_sequence(actual_data) : sequence
    specifications = [
        ("1_partial_kf", :partial, true),
        ("2_partial_no_kf", :partial, false),
        ("3_full_kf", :full, true),
        ("4_full_no_kf", :full, false),
    ]
    results = IdentificationResult[]
    metrics = NamedTuple[]
    for (label, mode, kalman) in specifications
        verbose && println("Running $label on $(length(actual_sequence.indices)) sequence points…")
        result = identify(actual_data, config, actual_sequence;
                          mode=mode, kalman=kalman, label=label, verbose=verbose)
        push!(results, result)
        push!(metrics, evaluate(result, actual_data, actual_sequence, config))
        verbose && @printf("  parameter MAE %.6g, output RMSE %.6g, %.3f s\n",
                           metrics[end].parameter_mae, metrics[end].output_rmse,
                           result.elapsed_seconds)
    end
    return ExperimentResult(config, actual_data, actual_sequence,
                            results, metrics, now())
end

function write_csv(path::AbstractString, header, rows::Vector{<:AbstractVector})
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

"""Save a self-contained Julia snapshot and portable CSV result tables."""
function save_experiment(experiment::ExperimentResult, directory::AbstractString)
    mkpath(directory)
    serialize(joinpath(directory, "experiment.jls"), experiment)
    open(joinpath(directory, "run_manifest.txt"), "w") do io
        println(io, "created_at=", experiment.created_at)
        println(io, "julia_version=", VERSION)
        println(io, "seed=", experiment.config.seed)
        println(io, "n0=", experiment.config.n0)
        println(io, "p=", experiment.config.p)
        println(io, "q=", experiment.config.q)
        println(io, "fast_ts=", experiment.config.fast_ts)
        println(io, "tend=", experiment.config.tend)
        println(io, "input_type=", experiment.config.input_type)
        println(io, "downsampling_type=", experiment.config.downsampling_type)
        println(io, "process_noise_variance=", experiment.config.process_noise)
        println(io, "output_noise_variance=", experiment.config.output_noise)
        println(io, "sequence_points=", length(experiment.sequence.indices))
        println(io, "observed_values=", count(experiment.data.output_downsample))
    end
    for (name, matrix) in (("A", experiment.config.A), ("B", experiment.config.B),
                           ("C", experiment.config.C), ("D", experiment.config.D))
        rows = [collect(matrix[i, :]) for i in 1:size(matrix, 1)]
        write_csv(joinpath(directory, "$(name).csv"),
                  ["col$j" for j in 1:size(matrix, 2)], rows)
    end
    metric_fields = keys(experiment.metrics[1])
    metric_rows = Vector{Vector{String}}()
    for metric in experiment.metrics
        push!(metric_rows, [string(getproperty(metric, field)) for field in metric_fields])
    end
    write_csv(joinpath(directory, "metrics.csv"), string.(metric_fields), metric_rows)
    for (result, metric) in zip(experiment.results, experiment.metrics)
        open(joinpath(directory, "$(result.label)_summary.txt"), "w") do io
            for field in metric_fields
                println(io, field, "=", getproperty(metric, field))
            end
        end
        parameter_header = vcat(["time"], ["theta_$j" for j in 1:size(result.theta_history, 2)])
        parameter_rows = [vcat(experiment.sequence.time[k], result.theta_history[k, :])
                          for k in 1:size(result.theta_history, 1)]
        write_csv(joinpath(directory, "$(result.label)_theta.csv"),
                  parameter_header, parameter_rows)
        accepted_rows = [vcat(experiment.sequence.time[k], result.accepted_theta_history[k, :])
                         for k in 1:size(result.accepted_theta_history, 1)]
        write_csv(joinpath(directory, "$(result.label)_accepted_theta.csv"),
                  parameter_header, accepted_rows)
    end
    return abspath(directory)
end

load_experiment(path::AbstractString) = deserialize(joinpath(path, "experiment.jls"))

#!/usr/bin/env julia
# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

using LinearAlgebra
using Printf
using RGIANUSM

function main(args)
    inputs, outputs, order = 4, 5, 4
    tend, seed = 100.0, 123
    output = nothing
    figures = true
    index = 1
    while index <= length(args)
        arg = args[index]
        if arg == "--help"
            println("Usage: julia --project=. scripts/run_random_mimo.jl [--inputs 4] [--outputs 5] [--order 4] [--tend 100] [--seed 123] [--output DIR] [--no-figures]")
            return
        elseif arg == "--no-figures"
            figures = false
        elseif arg in ("--inputs", "--outputs", "--order", "--tend", "--seed", "--output")
            index < length(args) || error("$arg requires a value")
            value = args[index+1]
            index += 1
            if arg == "--inputs"
                inputs = parse(Int, value)
            elseif arg == "--outputs"
                outputs = parse(Int, value)
            elseif arg == "--order"
                order = parse(Int, value)
            elseif arg == "--tend"
                tend = parse(Float64, value)
            elseif arg == "--seed"
                seed = parse(Int, value)
            elseif arg == "--output"
                output = value
            end
        else
            error("unknown argument: $arg")
        end
        index += 1
    end
    output === nothing && (output = "results/random_mimo_$(inputs)x$(outputs)_seed$(seed)")
    config = random_mimo_config(; inputs=inputs, outputs=outputs, order=order,
                               tend=tend, seed=seed)
    println("Random MIMO: $(config.q) inputs × $(config.p) outputs, state order $(config.n0), Tend=$(config.tend) s, seed=$(config.seed)")
    println("True A poles: ", round.(eigvals(config.A); digits=4))
    experiment = run_experiment(config)
    directory = save_experiment(experiment, output)

    # Save a response-only figure in addition to the four identification figure sets.
    true_model = StateSpace(config.A, config.B, config.C, config.D)
    truth = simulate(true_model, experiment.data.fast_input, experiment.data.time)
    panels = []
    for channel in 1:config.p
        push!(panels, (x=experiment.data.time, label="Output $channel",
            series=[("noise-free", "#2166ac", truth.output[:, channel]),
                    ("measured", "#b2182b", experiment.data.fast_output[:, channel], true)]))
    end
    RGIANUSM.write_svg(joinpath(directory, "true_mimo_response.svg"),
                       "True random MIMO response ($(config.q) inputs × $(config.p) outputs)", panels)

    if figures
        save_all_figures(experiment, joinpath(directory, "figures"))
    end
    open(joinpath(directory, "true_eigenvalues.csv"), "w") do io
        println(io, "eigenvalue,real,imag")
        for value in eigvals(config.A)
            @printf(io, "%g%+gim,%.12g,%.12g\n", real(value), imag(value), real(value), imag(value))
        end
    end
    println("\nMetrics:")
    println("label                  parameter_MAE   output_RMSE   state_RMSE   seconds")
    for metric in experiment.metrics
        @printf("%-22s %13.6g %13.6g %12.6g %9.3f\n", metric.label,
                metric.parameter_mae, metric.output_rmse,
                metric.state_prediction_rmse, metric.elapsed_seconds)
    end
    println("\nSaved random MIMO results to: ", abspath(directory))
end

main(ARGS)

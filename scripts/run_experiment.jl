#!/usr/bin/env julia
# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

using Dates
using Printf
using RGIANUSM

function usage()
    println("""
Usage: julia --project=. scripts/run_experiment.jl [options]

Options:
  --tend SECONDS          Simulation end time; default: 2000 (20000 fast intervals)
  --quick                 Use 100 seconds (1000 fast intervals)
  --seed INTEGER          Julia random seed; default: 0
  --output DIRECTORY      Result directory; default: results/run_<timestamp>
  --figures               Save 20 portable SVG figures
  --input TYPE            ms, sin, pr, st, rp or rd; default: ms
  --downsampling TYPE     random, async or sync; default: random
  --quiet                 Suppress progress logs
  --help                  Show this help

Example:
  julia --project=. scripts/run_experiment.jl --quick --figures --output results/quick
""")
end

function main(args)
    tend = 2000.0
    seed = 0
    output = joinpath("results", "run_" * Dates.format(now(), "yyyymmdd_HHMMSS"))
    figures = false
    verbose = true
    input_type = :ms
    downsampling_type = :random
    index = 1
    while index <= length(args)
        arg = args[index]
        if arg == "--help"
            usage()
            return
        elseif arg == "--quick"
            tend = 100.0
        elseif arg == "--figures"
            figures = true
        elseif arg == "--quiet"
            verbose = false
        elseif arg in ("--tend", "--seed", "--output", "--input", "--downsampling")
            index < length(args) || error("$arg requires a value")
            value = args[index+1]
            index += 1
            if arg == "--tend"
                tend = parse(Float64, value)
            elseif arg == "--seed"
                seed = parse(Int, value)
            elseif arg == "--output"
                output = value
            elseif arg == "--input"
                input_type = Symbol(value)
            elseif arg == "--downsampling"
                downsampling_type = Symbol(value)
            end
        else
            error("unknown argument: $arg; use --help")
        end
        index += 1
    end
    config = default_config(; tend=tend, seed=seed, input_type=input_type,
                            downsampling_type=downsampling_type)
    experiment = run_experiment(config; verbose=verbose)
    directory = save_experiment(experiment, output)
    if figures
        save_all_figures(experiment, joinpath(directory, "figures"))
    end
    println("\nMetrics:")
    println("label                  parameter_MAE   output_RMSE   state_RMSE   seconds")
    for metric in experiment.metrics
        @printf("%-22s %13.6g %13.6g %12.6g %9.3f\n", metric.label,
                metric.parameter_mae, metric.output_rmse,
                metric.state_prediction_rmse, metric.elapsed_seconds)
    end
    println("\nSaved results to: ", abspath(directory))
end

main(ARGS)

# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

using Test
using LinearAlgebra
using Random
using Statistics
using RGIANUSM

@testset "RGIANUSM migration" begin
    @testset "parameter layout and initialization" begin
        A = [1.0 2 3; 4 5 6; 7 8 9]
        B = [0.1 0.2 0.3; 0.4 0.5 0.6; 0.7 0.8 0.9]
        theta = theta_from_matrices(A, B)
        Areconstructed, Breconstructed = matrices_from_theta(theta, 3, 3)
        @test Areconstructed == A
        @test Breconstructed == B
        initial, model = initial_identification_model(3, 3)
        @test length(initial) == 18
        @test diag(model.A) == [-0.5, -0.5, -0.5]
        @test all(model.C .== I(3))
        @test all(iszero, model.D)
    end

    @testset "FOH discretization and simulation" begin
        scalar = discretize_foh(zeros(1, 1), ones(1, 1), 0.5)
        @test scalar.F ≈ ones(1, 1)
        @test scalar.G0 ≈ fill(0.25, 1, 1)
        @test scalar.G1 ≈ fill(0.25, 1, 1)
        @test scalar.F * [2.0] + scalar.G0 * [1.0] + scalar.G1 * [3.0] ≈ [3.0]
        model = StateSpace([-1.0 0; 0 -2.0], zeros(2, 1), I(2), zeros(2, 1))
        trajectory = simulate(model, zeros(4, 1), [0.0, 0.1, 0.2, 0.3]; x0=[2.0, -1.0])
        @test trajectory.X[:, 1] ≈ 2 .* exp.(-[0.0, 0.1, 0.2, 0.3]) atol=1e-12
        @test trajectory.output == trajectory.X
        @test_throws ArgumentError simulate(model, zeros(3, 1), [0.0, 0.1, 0.3])
    end

    @testset "data generation and input families" begin
        config = default_config(tend=0.2, input_type=:st)
        config.process_noise = 0.0
        config.output_noise = 0.0
        io = generate_io_data(config, MersenneTwister(7); x0=[1.0, -2.0, 0.5])
        @test size(io.input) == (3, 3)
        @test io.output[1, :] == zeros(3)
        @test io.X[1, :] == [1.0, -2.0, 0.5]
        reference = simulate(StateSpace(config.A, config.B, config.C, config.D),
                             io.input, io.time; x0=[1.0, -2.0, 0.5])
        @test io.X ≈ reference.X atol=1e-12
        @test io.output[2:end, :] ≈ reference.output[2:end, :] atol=1e-12
        for type in (:ms, :sin, :pr, :st, :rp, :rd)
            cfg = default_config(tend=0.5, input_type=type)
            first = generate_input(cfg, MersenneTwister(42))
            second = generate_input(cfg, MersenneTwister(42))
            @test size(first) == (6, 3)
            @test first == second
            @test all(isfinite, first)
        end
        prs = generate_input(default_config(tend=0.5, input_type=:pr), MersenneTwister(1))
        @test all(value -> value == -1 || value == 1, prs)
    end

    @testset "sampling modes, statistics and alignment" begin
        sync = default_config(tend=0.9, input_type=:st, downsampling_type=:sync)
        sync.process_noise = sync.output_noise = 0.0
        sync_data, _ = generate_model_data(sync; x0=zeros(3))
        @test all(sync_data.output_downsample[:, 1] .== (mod.(1:10, 3) .== 1))
        @test sync_data.output_downsample == repeat(sync_data.output_downsample[:, 1], 1, 3)
        sequence = make_nusm_sequence(sync_data)
        @test sequence.indices == [1, 4, 7, 10]
        @test sequence.u == sync_data.fast_input

        async = default_config(tend=0.9, input_type=:st, downsampling_type=:async)
        async.process_noise = async.output_noise = 0.0
        async_data, _ = generate_model_data(async; x0=zeros(3))
        @test vec(sum(async_data.output_downsample; dims=2)) == ones(10)
        @test findall(async_data.output_downsample[:, 1]) == [1, 4, 7, 10]
        @test findall(async_data.output_downsample[:, 2]) == [2, 5, 8]
        @test findall(async_data.output_downsample[:, 3]) == [3, 6, 9]

        random = default_config(tend=1000.0, input_type=:st, downsampling_type=:random)
        random.process_noise = random.output_noise = 0.0
        random_data1, _ = generate_model_data(random; rng=MersenneTwister(9), x0=zeros(3))
        random_data2, _ = generate_model_data(random; rng=MersenneTwister(9), x0=zeros(3))
        @test random_data1.output_downsample == random_data2.output_downsample
        rates = vec(mean(random_data1.output_downsample; dims=1))
        @test rates ≈ [1/3, 1/5, 1/8] atol=0.015

        io = IOData(collect(0.0:0.1:0.3), ones(4, 3), zeros(4, 3), zeros(4, 3))
        zero_data = downsample(io, sync, MersenneTwister(1))
        zero_sequence = make_nusm_sequence(zero_data)
        @test zero_sequence.y[2, :] == zeros(3)
        @test all(zero_data.output_downsample[4, :])
    end

    @testset "analytic sensitivities versus central differences" begin
        config = default_config(tend=0.3)
        theta = theta_from_matrices(config.A, config.B)
        A, B = matrices_from_theta(theta, 3, 3)
        C = Matrix{Float64}(I, 3, 3)
        u = [0.2 0.0 -0.1; 0.4 0.3 0.2; -0.1 0.5 0.4; 0.3 -0.2 0.1]
        x0 = [0.2, -0.1, 0.3]
        z0 = zeros(3 * 19)
        z0[1:3] = x0
        function endpoint(parameters)
            Ai, Bi = matrices_from_theta(parameters, 3, 3)
            disc = sensitivity_discretization(Ai, Bi, 3, 3, 0.1)
            propagated = propagate_sensitivities(disc, z0, x0, u, 1, 4, C)
            return C * propagated.x
        end
        disc = sensitivity_discretization(A, B, 3, 3, 0.1)
        base = propagate_sensitivities(disc, z0, x0, u, 1, 4, C)
        numerical = zeros(18, 3)
        step = 1e-5
        for j in 1:18
            plus, minus = copy(theta), copy(theta)
            plus[j] += step
            minus[j] -= step
            numerical[j, :] = (endpoint(plus) - endpoint(minus)) / (2step)
        end
        @test base.Psi ≈ numerical atol=2e-6 rtol=2e-6
        @test maximum(abs, base.Psi - numerical) < 2e-6
    end

    @testset "general MIMO dimensions and sensitivity layout" begin
        n, p, q = 2, 3, 2
        A = [-0.7 0.2; 0.1 -0.9]
        B = [0.4 -0.2; 0.3 0.5]
        C = [0.8 0.1; -0.2 0.7; 0.3 -0.4]
        theta = theta_from_matrices(A, B)
        @test length(theta) == n * (n + q)
        Arebuilt, Brebuilt = matrices_from_theta(theta, p, q, n)
        @test Arebuilt == A
        @test Brebuilt == B
        u = [0.2 0.1; -0.1 0.3; 0.4 -0.2]
        x0 = [0.1, -0.2]
        z0 = zeros(n * (1 + length(theta)))
        z0[1:n] = x0
        function mimo_endpoint(parameters)
            Ai, Bi = matrices_from_theta(parameters, p, q, n)
            disc = sensitivity_discretization(Ai, Bi, p, q, 0.1)
            return C * propagate_sensitivities(disc, z0, x0, u, 1, 3, C).x
        end
        disc = sensitivity_discretization(A, B, p, q, 0.1)
        base = propagate_sensitivities(disc, z0, x0, u, 1, 3, C)
        fd = zeros(length(theta), p)
        for j in eachindex(theta)
            plus, minus = copy(theta), copy(theta)
            plus[j] += 1e-5
            minus[j] -= 1e-5
            fd[j, :] = (mimo_endpoint(plus) - mimo_endpoint(minus)) / 2e-5
        end
        @test maximum(abs, base.Psi - fd) < 1e-7

        mimo_config = random_mimo_config(; inputs=4, outputs=5, order=4, tend=2.0, seed=7)
        @test size(mimo_config.A) == (4, 4)
        @test size(mimo_config.B) == (4, 4)
        @test size(mimo_config.C) == (5, 4)
        @test size(mimo_config.D) == (5, 4)
        @test maximum(real, eigvals(mimo_config.A)) <= -0.6
        mimo_data, _ = generate_model_data(mimo_config)
        mimo_sequence = make_nusm_sequence(mimo_data)
        result = identify(mimo_data, mimo_config, mimo_sequence; mode=:partial, kalman=true)
        @test size(result.model.A) == (4, 4)
        @test size(result.model.B) == (4, 4)
        @test size(result.model.C) == (5, 4)
        @test size(result.theta_history, 2) == 32
        @test all(isfinite, result.theta_history)
        @test evaluate(result, mimo_data, mimo_sequence, mimo_config).model_consistency == 0.0
    end

    @testset "stability fallback and returned model consistency" begin
        theta, initial = initial_identification_model(3, 3)
        stable_theta = copy(theta)
        stable_theta[10:18] = theta_from_matrices(initial.A, 2 .* initial.B)[10:18]
        A, B, fallback = RGIANUSM.accept_candidate_model(stable_theta, initial.A, initial.B, 3, 3)
        @test !fallback
        @test B ≈ 2 .* initial.B
        unstable_theta = copy(theta)
        unstable_theta[1:9] .= 0
        Aold, Bold, fallback = RGIANUSM.accept_candidate_model(unstable_theta, A, B, 3, 3)
        @test fallback
        @test Aold == A
        @test Bold == B
        @test maximum(real, eigvals(Aold)) <= -0.1
    end

    full_config = default_config(tend=2.0, input_type=:st)
    full_config.ost_factors = [1, 1, 1]
    full_data, _ = generate_model_data(full_config)
    full_sequence = make_nusm_sequence(full_data)

    @testset "partial and full modes agree under complete observations" begin
        for kalman in (false, true)
            partial = identify(full_data, full_config, full_sequence; mode=:partial,
                               kalman=kalman, rho=0.001, forgetting_rate=0.005)
            full = identify(full_data, full_config, full_sequence; mode=:full,
                            kalman=kalman, rho=0.001, forgetting_rate=0.005)
            @test partial.theta_history ≈ full.theta_history atol=1e-10 rtol=1e-10
            @test partial.x_predictions ≈ full.x_predictions atol=1e-10 rtol=1e-10
            @test partial.x_corrected ≈ full.x_corrected atol=1e-10 rtol=1e-10
            @test partial.P ≈ full.P atol=1e-10 rtol=1e-10
        end
    end

    experiment = run_experiment(default_config(tend=2.0, seed=12); verbose=false)

    @testset "four-group integration and numerical diagnostics" begin
        @test length(experiment.results) == 4
        @test length(experiment.metrics) == 4
        @test count(experiment.data.output_downsample) > 0
        for (result, metric) in zip(experiment.results, experiment.metrics)
            @test size(result.theta_history, 2) == 18
            @test all(isfinite, result.theta_history)
            @test all(isfinite, result.x_predictions)
            @test result.P ≈ transpose(result.P) atol=1e-12
            @test result.Px ≈ transpose(result.Px) atol=1e-12
            @test result.max_symmetry_error <= 1e-12
            @test metric.model_consistency == 0.0
            @test isfinite(metric.output_rmse)
            @test isfinite(metric.parameter_mae)
            @test metric.observed_values == count(experiment.data.output_downsample)
            if !result.kalman
                @test all(iszero, result.x_corrected)
            end
        end
        repeated_data, _ = generate_model_data(default_config(tend=2.0, seed=12))
        @test repeated_data.fast_input == experiment.data.fast_input
        @test repeated_data.fast_output == experiment.data.fast_output
        @test repeated_data.output_downsample == experiment.data.output_downsample
        repeated_sequence = make_nusm_sequence(repeated_data)
        repeated = identify(repeated_data, experiment.config, repeated_sequence;
                            mode=:partial, kalman=true)
        @test repeated.theta_history == experiment.results[1].theta_history
    end

    @testset "RMSE definition and missing-value invariance" begin
        mask = [true, true, false]
        @test RGIANUSM.rmse([3.0, 4.0]) == sqrt(12.5)
        @test RGIANUSM.masked_rmse([3.0, 4.0, 999.0], mask) == sqrt(12.5)
        @test RGIANUSM.masked_rmse([3.0, 4.0, -1e100], mask) == sqrt(12.5)
        @test isnan(RGIANUSM.masked_rmse(zeros(2), falses(2)))
    end

    @testset "result persistence and portable figures" begin
        mktempdir() do directory
            single = joinpath(directory, "single.svg")
            RGIANUSM.write_svg(single, "single", [(x=[0.0, 1.0], label="only",
                series=[("line", "#000000", [0.0, 1.0], false)])])
            single_svg = read(single, String)
            @test occursin("height=\"680\"", single_svg)
            @test occursin("viewBox=\"0 0 1100 680\"", single_svg)
            @test occursin("<path", single_svg)
            saved = save_experiment(experiment, directory)
            @test isfile(joinpath(saved, "experiment.jls"))
            @test isfile(joinpath(saved, "metrics.csv"))
            @test length(readlines(joinpath(saved, "metrics.csv"))) == 5
            loaded = load_experiment(saved)
            @test loaded.config.seed == 12
            @test length(loaded.results) == 4
            @test loaded.results[1].theta_history == experiment.results[1].theta_history
            figures = save_all_figures(experiment, joinpath(saved, "figures"))
            @test length(figures) == 20
            @test all(isfile, figures)
            @test all(path -> occursin("<svg", read(path, String)), figures)
        end
    end
end

@testset "MITNC-1.0 license headers" begin
    root = dirname(@__DIR__)
    @test occursin("license = \"LicenseRef-MITNC-1.0\"", read(joinpath(root, "Project.toml"), String))
    jl_files = vcat(sort(readdir(joinpath(root, "src"); join=true)),
                    sort(readdir(joinpath(root, "scripts"); join=true)),
                    [joinpath(root, "test", "runtests.jl")])
    for path in jl_files
        endswith(path, ".jl") || continue
        lines = readlines(path)
        start = startswith(first(lines), "#!") ? 2 : 1
        block = join(lines[start:start+2], "\n")
        @test block == "# Copyright (c) 2006-2026 Boyi Ni\n# SPDX-License-Identifier: LicenseRef-MITNC-1.0\n# See LICENSE for the full license terms."
    end
end

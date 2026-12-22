# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

"""
Exact zero-order discretization of the augmented system needed for first-order-hold
(FOH) input interpolation. For each interval,

    x[k+1] = F*x[k] + G0*u[k] + G1*u[k+1].

This matches the linear input interpolation used by MATLAB `lsim` by default.
"""
function discretize_foh(A::AbstractMatrix, B::AbstractMatrix, h::Real)
    n, q = size(B)
    size(A) == (n, n) || throw(DimensionMismatch("A and B have incompatible dimensions"))
    h > 0 || throw(ArgumentError("the sampling interval must be positive"))
    augmented = zeros(n + 2q, n + 2q)
    augmented[1:n, 1:n] = A
    augmented[1:n, n+1:n+q] = B
    augmented[n+1:n+q, n+q+1:n+2q] = I(q)
    E = exp(augmented * h)
    F = E[1:n, 1:n]
    G1 = E[1:n, n+q+1:n+2q] / h
    G0 = E[1:n, n+1:n+q] - G1
    return (F=F, G0=G0, G1=G1)
end

"""Simulate a continuous model on a uniform grid with FOH input interpolation."""
function simulate(model::StateSpace, input::AbstractMatrix, time::AbstractVector;
                  x0::AbstractVector = zeros(size(model.A, 1)))
    n = size(model.A, 1)
    N = length(time)
    size(input) == (N, size(model.B, 2)) ||
        throw(DimensionMismatch("input must have size N × q"))
    length(x0) == n || throw(DimensionMismatch("x0 has the wrong length"))
    N >= 1 || throw(ArgumentError("at least one time point is required"))
    X = zeros(N, n)
    Y = zeros(N, size(model.C, 1))
    X[1, :] = x0
    Y[1, :] = model.C * x0 + model.D * input[1, :]
    N == 1 && return (output=Y, X=X)
    steps = diff(time)
    h = steps[1]
    h > 0 || throw(ArgumentError("time must be strictly increasing"))
    all(isapprox.(steps, h; atol=1e-10, rtol=1e-8)) ||
        throw(ArgumentError("simulate expects a uniform time grid"))
    F, G0, G1 = discretize_foh(model.A, model.B, h)
    for k in 1:N-1
        X[k+1, :] = F * X[k, :] + G0 * input[k, :] + G1 * input[k+1, :]
        Y[k+1, :] = model.C * X[k+1, :] + model.D * input[k+1, :]
    end
    return (output=Y, X=X)
end

"""Generate fast-grid input, state and noisy output trajectories."""
function generate_io_data(config::SystemConfig, rng::AbstractRNG;
                          input0::Union{Nothing, AbstractMatrix}=nothing,
                          x0::Union{Nothing, AbstractVector}=nothing)
    validate_config(config)
    steps = round(Int, config.tend / config.fast_ts)
    time = collect(range(0.0; step=config.fast_ts, length=steps+1))
    N = length(time)
    raw_input = input0 === nothing ? generate_input(config, rng) : Matrix{Float64}(input0)
    size(raw_input) == (N, config.q) || throw(DimensionMismatch("input0 has the wrong size"))
    input = 2.0 .* raw_input
    initial = x0 === nothing ? sqrt(config.process_noise) .* randn(rng, config.n0) : Vector{Float64}(x0)
    length(initial) == config.n0 || throw(DimensionMismatch("x0 has the wrong length"))
    model = StateSpace(config.A, config.B, config.C, config.D)
    F, G0, G1 = discretize_foh(config.A, config.B, config.fast_ts)
    X = zeros(N, config.n0)
    output = zeros(N, config.p)
    X[1, :] = initial
    # Preserve the MATLAB experiment: the first output row is an initialization
    # placeholder; recursive updates start at the second sequence point.
    for k in 1:N-1
        noise_free = F * X[k, :] + G0 * input[k, :] + G1 * input[k+1, :]
        X[k+1, :] = noise_free + sqrt(config.process_noise) .* randn(rng, config.n0)
        output[k+1, :] = config.C * noise_free + config.D * input[k+1, :] +
                         sqrt(config.output_noise) .* randn(rng, config.p)
    end
    return IOData(time, input, output, X)
end

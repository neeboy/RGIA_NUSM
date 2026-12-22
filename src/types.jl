# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

"""Continuous-time state-space model x' = Ax + Bu, y = Cx + Du."""
struct StateSpace
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}

    function StateSpace(A::AbstractMatrix, B::AbstractMatrix,
                        C::AbstractMatrix, D::AbstractMatrix)
        a, b, c, d = map(x -> Matrix{Float64}(x), (A, B, C, D))
        n, q = size(b)
        size(a) == (n, n) || throw(DimensionMismatch("A and B have incompatible state dimensions"))
        size(c, 2) == n || throw(DimensionMismatch("C has the wrong state dimension"))
        size(d) == (size(c, 1), q) || throw(DimensionMismatch("D has incompatible dimensions"))
        new(a, b, c, d)
    end
end

Base.size(model::StateSpace) = (size(model.C, 1), size(model.B, 2))
Base.size(model::StateSpace, dim::Integer) = size(model)[dim]
LinearAlgebra.eigvals(model::StateSpace) = eigvals(model.A)

"""Configuration for the reference NUSM identification experiment."""
Base.@kwdef mutable struct SystemConfig
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    n0::Int
    p::Int
    q::Int
    fast_ts::Float64 = 0.1
    tend::Float64 = 2000.0
    pev::Int = 50
    input_type::Symbol = :ms
    process_noise::Float64 = 0.05^2
    output_noise::Float64 = 0.05^2
    downsampling_type::Symbol = :random
    ist_factors::Vector{Int} = [1, 1, 1]
    ost_factors::Vector{Int} = [3, 5, 8]
    seed::Int = 0
end

function default_config(; tend::Real = 2000.0, seed::Integer = 0,
                        downsampling_type::Symbol = :random,
                        input_type::Symbol = :ms)
    A = [-0.3 -0.4 0.0;
          0.1 -0.7 -0.4;
          0.2 -0.3 -1.2]
    B = [1.0 0.2 0.0;
         0.0 0.7 1.0;
         0.5 0.4 0.3]
    config = SystemConfig(A=A, B=B, C=Matrix{Float64}(I, 3, 3),
                          D=zeros(3, 3), n0=3, p=3, q=3,
                          tend=Float64(tend), seed=Int(seed),
                          downsampling_type=downsampling_type,
                          input_type=input_type)
    validate_config(config)
    return config
end

function validate_config(config::SystemConfig)
    n, p, q = config.n0, config.p, config.q
    size(config.A) == (n, n) || throw(DimensionMismatch("A must be n0 × n0"))
    size(config.B) == (n, q) || throw(DimensionMismatch("B must be n0 × q"))
    size(config.C) == (p, n) || throw(DimensionMismatch("C must be p × n0"))
    size(config.D) == (p, q) || throw(DimensionMismatch("D must be p × q"))
    config.fast_ts > 0 || throw(ArgumentError("fast_ts must be positive"))
    config.tend >= config.fast_ts || throw(ArgumentError("tend must contain at least one fast interval"))
    isapprox(config.tend / config.fast_ts, round(config.tend / config.fast_ts); atol=1e-10) ||
        throw(ArgumentError("tend must be an integer multiple of fast_ts"))
    config.pev > 0 || throw(ArgumentError("pev must be positive"))
    all(>=(0), (config.process_noise, config.output_noise)) ||
        throw(ArgumentError("noise variances must be nonnegative"))
    length(config.ist_factors) == q || throw(DimensionMismatch("one IST factor is required per input"))
    length(config.ost_factors) == p || throw(DimensionMismatch("one OST factor is required per output"))
    all(>=(1), config.ist_factors) || throw(ArgumentError("IST factors must be at least one"))
    all(>=(1), config.ost_factors) || throw(ArgumentError("OST factors must be at least one"))
    config.downsampling_type in (:random, :async, :sync) ||
        throw(ArgumentError("downsampling_type must be :random, :async or :sync"))
    config.input_type in (:ms, :sin, :pr, :st, :rp, :rd) ||
        throw(ArgumentError("unsupported input type"))
    return config
end

struct SampledChannel
    time::Vector{Float64}
    value::Vector{Float64}
end

struct IOData
    time::Vector{Float64}
    input::Matrix{Float64}
    output::Matrix{Float64}
    X::Matrix{Float64}
end

struct NUSMData
    fast_ts::Float64
    time::Vector{Float64}
    fast_input::Matrix{Float64}
    fast_output::Matrix{Float64}
    X::Matrix{Float64}
    inputs::Vector{SampledChannel}
    outputs::Vector{SampledChannel}
    input_downsample::BitMatrix
    output_downsample::BitMatrix
    downsampling_type::Symbol
    ist_factors::Vector{Int}
    ost_factors::Vector{Int}
end

struct NUSMSequence
    indices::Vector{Int}
    time::Vector{Float64}
    y::Matrix{Float64}
    u::Matrix{Float64}
end

struct IdentificationResult
    label::String
    mode::Symbol
    kalman::Bool
    theta_history::Matrix{Float64}
    accepted_theta_history::Matrix{Float64}
    model::StateSpace
    x_predictions::Matrix{Float64}
    x_corrected::Matrix{Float64}
    stability_fallbacks::BitVector
    P::Matrix{Float64}
    Px::Matrix{Float64}
    Sigma_y::Matrix{Float64}
    auxiliary_state::Vector{Float64}
    max_symmetry_error::Float64
    elapsed_seconds::Float64
end

struct ExperimentResult
    config::SystemConfig
    data::NUSMData
    sequence::NUSMSequence
    results::Vector{IdentificationResult}
    metrics::Vector{NamedTuple}
    created_at::DateTime
end

state_estimates(result::IdentificationResult) = result.kalman ? result.x_corrected : result.x_predictions

"""Row-major [A; B] parameter layout used by the original MATLAB code."""
theta_from_matrices(A::AbstractMatrix, B::AbstractMatrix) =
    vcat(vec(transpose(A)), vec(transpose(B)))

function matrices_from_theta(theta::AbstractVector, p::Integer, q::Integer, n::Integer=p)
    length(theta) == n * (n + q) || throw(DimensionMismatch("invalid parameter vector length"))
    A = Matrix(transpose(reshape(theta[1:n*n], n, n)))
    B = Matrix(transpose(reshape(theta[n*n+1:end], q, n)))
    return A, B
end

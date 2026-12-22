# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

function sampled_channel(time::Vector{Float64}, values::AbstractVector,
                         mask::AbstractVector{Bool})
    return SampledChannel(time[mask], Vector{Float64}(values[mask]))
end

"""Apply input and output sampling masks while retaining full fast-grid data."""
function downsample(io::IOData, config::SystemConfig, rng::AbstractRNG)
    N = length(io.time)
    size(io.input) == (N, config.q) || throw(DimensionMismatch("invalid input trajectory"))
    size(io.output) == (N, config.p) || throw(DimensionMismatch("invalid output trajectory"))
    input_mask = falses(N, config.q)
    output_mask = falses(N, config.p)
    inputs = SampledChannel[]
    outputs = SampledChannel[]
    for channel in 1:config.q
        factor = config.ist_factors[channel]
        mask = factor <= 1 ? trues(N) : rand(rng, N) .< 1 / factor
        input_mask[:, channel] = mask
        push!(inputs, sampled_channel(io.time, io.input[:, channel], mask))
    end
    for channel in 1:config.p
        if config.downsampling_type == :random
            factor = config.ost_factors[channel]
            mask = factor <= 1 ? trues(N) : rand(rng, N) .< 1 / factor
        elseif config.downsampling_type == :async
            mask = mod.(1:N, config.p) .== mod(channel, config.p)
        elseif config.downsampling_type == :sync
            mask = mod.(1:N, config.p) .== 1
        else
            throw(ArgumentError("unsupported downsampling type"))
        end
        output_mask[:, channel] = mask
        push!(outputs, sampled_channel(io.time, io.output[:, channel], mask))
    end
    return NUSMData(config.fast_ts, io.time, io.input, io.output, io.X,
                    inputs, outputs, input_mask, output_mask,
                    config.downsampling_type, copy(config.ist_factors),
                    copy(config.ost_factors))
end

"""Generate reference data and its non-uniformly sampled representation."""
function generate_model_data(config::SystemConfig;
                             rng::AbstractRNG=MersenneTwister(config.seed),
                             input0=nothing, x0=nothing)
    io = generate_io_data(config, rng; input0=input0, x0=x0)
    return downsample(io, config, rng), io
end

"""Merge output observation instants and retain every fast-grid input sample."""
function make_nusm_sequence(data::NUSMData)
    N, p = size(data.output_downsample)
    q = size(data.fast_input, 2)
    all(==(1), data.ist_factors) ||
        throw(ArgumentError("recursive identification currently requires complete fast inputs (IST = 1)"))
    all(length(channel.time) == N for channel in data.inputs) ||
        throw(ArgumentError("all input channels must share the complete fast grid"))
    indices = [1]
    for channel in 1:p
        append!(indices, findall(data.output_downsample[:, channel]))
    end
    unique!(sort!(indices))
    tseq = data.time[indices]
    y = zeros(length(indices), p)
    for k in eachindex(indices), channel in 1:p
        if data.output_downsample[indices[k], channel]
            y[k, channel] = data.fast_output[indices[k], channel]
        end
    end
    size(data.fast_input) == (N, q) || throw(DimensionMismatch("invalid fast input"))
    return NUSMSequence(indices, tseq, y, copy(data.fast_input))
end

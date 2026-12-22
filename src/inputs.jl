# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

"""Create an M-series from a primitive-polynomial coefficient vector."""
function make_m_sequence(coefficients::AbstractVector{<:Integer}, rng::AbstractRNG)
    bit = coefficients[1]
    cycle = 2^bit - 1
    seed = rand(rng, 0:1, bit)
    all(iszero, seed) && (seed[1] = 1)
    sequence = zeros(Int, cycle)
    feedback = length(coefficients) - 1
    for k in 1:cycle
        value = xor(seed[coefficients[1]], seed[coefficients[2]])
        for j in 3:feedback
            value = xor(seed[coefficients[j]], value)
        end
        sequence[k] = value
        for j in bit:-1:2
            seed[j] = seed[j-1]
        end
        seed[1] = value
    end
    return Float64.(ifelse.(iszero.(sequence), -1, sequence))
end

function pseudo_random_sequence(bits::Integer, rng::AbstractRNG)
    taps = Dict(3 => [3, 1, 0], 4 => [4, 1, 0], 5 => [5, 2, 0],
                6 => [6, 1, 0], 7 => [7, 1, 0],
                8 => [8, 7, 2, 1, 0], 9 => [9, 4, 0], 10 => [10, 3, 0])
    return haskey(taps, bits) ? make_m_sequence(taps[bits], rng) :
           Float64.(rand(rng, 0:1, 2^bits-1) .* 2 .- 1)
end

function multisine_input(config::SystemConfig, rng::AbstractRNG, time::AbstractVector)
    omega = abs.(eigvals(config.A))
    longomega = 5 .* repeat(omega; inner=config.pev)
    count = length(longomega)
    input = zeros(length(time), config.q)
    for channel in 1:config.q
        frequency_scale = 3 .* rand(rng, 1, count)
        phases = 2π .* rand(rng, 1, count)
        weights = rand(rng, count)
        input[:, channel] = (sin.((time * transpose(longomega)) .* frequency_scale .+ phases) * weights) ./ config.q
    end
    return input
end

"""Generate one of ms/sin/pr/st/rp/rd input families from the MATLAB project."""
function generate_input(config::SystemConfig, rng::AbstractRNG)
    steps = round(Int, config.tend / config.fast_ts)
    time = collect(range(0.0; step=config.fast_ts, length=steps+1))
    N, q = length(time), config.q
    if config.input_type == :ms
        return multisine_input(config, rng, time)
    elseif config.input_type == :sin
        return hcat((sin.(channel .* π .* time) for channel in 1:q)...)
    elseif config.input_type == :pr
        ratio = 50
        base_count = cld(N, ratio)
        input = zeros(N, q)
        for channel in 1:q
            sequence = pseudo_random_sequence(10, rng)
            base = repeat(sequence; outer=cld(base_count, length(sequence)))[1:base_count]
            for j in 1:base_count
                rows = ((j-1)*ratio+1):min(j*ratio, N)
                input[rows, channel] .= base[j]
            end
        end
        return input
    elseif config.input_type == :st
        return ones(N, q)
    elseif config.input_type == :rp
        return repeat(collect(0.0:N-1), 1, q)
    elseif config.input_type == :rd
        return randn(rng, N, q)
    end
    throw(ArgumentError("unsupported input type $(config.input_type)"))
end

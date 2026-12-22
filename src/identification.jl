# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

assure_symmetry(A::AbstractMatrix) = (A + transpose(A)) / 2

"""Initialize a model with n states, p outputs and q inputs; C and D are fixed."""
function initial_identification_model(p::Integer, q::Integer, n::Integer=p;
                                      C=nothing, D=nothing)
    A = fill(0.003, n, n)
    A[diagind(A)] .= -0.5
    B = fill(0.003, n, q)
    default_C = zeros(p, n)
    for i in 1:min(p, n)
        default_C[i, i] = 1.0
    end
    Chat = C === nothing ? default_C : Matrix{Float64}(C)
    Dhat = D === nothing ? zeros(p, q) : Matrix{Float64}(D)
    return theta_from_matrices(A, B), StateSpace(A, B, Chat, Dhat)
end

"""
Build the exact FOH transition for a shared-state sensitivity system.
The auxiliary vector is [x; vec(S)], where S[:, j] = ∂x/∂θ[j].
"""
function sensitivity_discretization(A::AbstractMatrix, B::AbstractMatrix,
                                    p::Integer, q::Integer, h::Real)
    n = size(A, 1)
    L = n * (n + q)
    nz = n * (1 + L)
    Abig = zeros(nz, nz)
    Bbig = zeros(nz, q)
    Abig[1:n, 1:n] = A
    Bbig[1:n, :] = B
    for j in 1:L
        rows = (n + (j-1)*n + 1):(n + j*n)
        Abig[rows, rows] = A
        if j <= n*n
            parameter_row = div(j - 1, n) + 1
            parameter_col = mod(j - 1, n) + 1
            Abig[n + (j-1)*n + parameter_row, parameter_col] = 1.0
        else
            bindex = j - n*n
            parameter_row = div(bindex - 1, q) + 1
            parameter_col = mod(bindex - 1, q) + 1
            Bbig[n + (j-1)*n + parameter_row, parameter_col] = 1.0
        end
    end
    auxiliary = discretize_foh(Abig, Bbig, h)
    main = discretize_foh(A, B, h)
    return (auxiliary=auxiliary, main=main, n=n, parameters=L)
end

"""Propagate the main state and all parameter sensitivities across fast intervals."""
function propagate_sensitivities(discretization, z0::AbstractVector, x0::AbstractVector,
                                 u::AbstractMatrix, first::Integer, last::Integer,
                                 C::AbstractMatrix)
    n, L = discretization.n, discretization.parameters
    length(z0) == n * (1 + L) || throw(DimensionMismatch("invalid auxiliary state length"))
    z = Vector{Float64}(z0)
    x = Vector{Float64}(x0)
    Fa, G0a, G1a = discretization.auxiliary
    F, G0, G1 = discretization.main
    first < last || throw(ArgumentError("at least one fast interval is required"))
    for k in first:last-1
        z = Fa * z + G0a * u[k, :] + G1a * u[k+1, :]
        x = F * x + G0 * u[k, :] + G1 * u[k+1, :]
    end
    S = reshape(z[n+1:end], n, L)
    Psi = transpose(S) * transpose(C)
    return (x=x, auxiliary=z, Psi=Psi)
end

function accept_candidate_model(theta::AbstractVector, previous_A::AbstractMatrix,
                                previous_B::AbstractMatrix, p::Integer, q::Integer;
                                stability_threshold::Real=-0.1)
    candidate_A, candidate_B = matrices_from_theta(theta, p, q, size(previous_A, 1))
    if maximum(real.(eigvals(candidate_A))) <= stability_threshold
        return candidate_A, candidate_B, false
    end
    return copy(previous_A), copy(previous_B), true
end

function identification_rates(mode::Symbol, rho, forgetting_rate)
    if mode == :partial
        return (rho === nothing ? 0.0005 : Float64(rho),
                forgetting_rate === nothing ? 0.002 : Float64(forgetting_rate))
    elseif mode == :full
        return (rho === nothing ? 0.001 : Float64(rho),
                forgetting_rate === nothing ? 0.005 : Float64(forgetting_rate))
    end
    throw(ArgumentError("mode must be :partial or :full"))
end

"""
Run recursive identification. `mode = :partial` uses only observed output rows;
`mode = :full` retains all rows and inserts zero innovations for missing outputs.
"""
function identify(data::NUSMData, config::SystemConfig, sequence::NUSMSequence;
                  mode::Symbol=:partial, kalman::Bool=true,
                  rho=nothing, forgetting_rate=nothing,
                  label::String="", verbose::Bool=false)
    started = time_ns()
    validate_config(config)
    n, p, q = config.n0, config.p, config.q
    rho_value, forgetting = identification_rates(mode, rho, forgetting_rate)
    0 < rho_value < 1 || throw(ArgumentError("rho must lie in (0, 1)"))
    0 < forgetting < 1 || throw(ArgumentError("forgetting_rate must lie in (0, 1)"))
    mu = 1 - forgetting
    theta, initial_model = initial_identification_model(p, q, n; C=config.C, D=config.D)
    L = length(theta)
    M = length(sequence.indices)
    size(sequence.y) == (M, p) || throw(DimensionMismatch("invalid output sequence"))
    size(sequence.u, 2) == q || throw(DimensionMismatch("invalid input sequence"))
    Ahat, Bhat = copy(initial_model.A), copy(initial_model.B)
    Chat, Dhat = initial_model.C, initial_model.D
    Sigma_y = 0.01 .* Matrix{Float64}(I, p, p)
    Sigma_x = 0.05 .* Matrix{Float64}(I, n, n)
    P = 0.01 .* Matrix{Float64}(I, L, L)
    Px = 0.01 .* Matrix{Float64}(I, n, n)
    theta_history = zeros(M, L)
    accepted_history = zeros(M, L)
    x_predictions = zeros(M, n)
    x_corrected = zeros(M, n)
    fallbacks = falses(M)
    theta_history[1, :] = theta
    accepted_history[1, :] = theta
    auxiliary = zeros(n * (1 + L))
    max_symmetry_error = 0.0
    window_cost = 0.0
    window_samples = 0

    for k in 2:M
        Ahat, Bhat, fallbacks[k] = accept_candidate_model(theta, Ahat, Bhat, p, q)
        accepted_history[k, :] = theta_from_matrices(Ahat, Bhat)
        first, last = sequence.indices[k-1], sequence.indices[k]
        observed = findall(data.output_downsample[last, :])
        isempty(observed) && error("sequence point $k has no observed output")
        x0 = kalman ? x_corrected[k-1, :] : x_predictions[k-1, :]
        discretization = sensitivity_discretization(Ahat, Bhat, p, q, data.fast_ts)
        propagated = propagate_sensitivities(discretization, auxiliary, x0,
                                             sequence.u, first, last, Chat)
        auxiliary = propagated.auxiliary
        x_predictions[k, :] = propagated.x
        y_prediction = Chat * propagated.x + Dhat * sequence.u[last, :]
        innovation_observed = sequence.y[k, observed] - y_prediction[observed]
        innovation = zeros(p)
        innovation[observed] = innovation_observed
        window_cost += dot(innovation_observed, innovation_observed)
        window_samples += length(observed)

        if mode == :partial
            Psi = propagated.Psi[:, observed]
            innovation_update = innovation_observed
            R = assure_symmetry((1-rho_value) .* Sigma_y[observed, observed] +
                                rho_value .* (innovation_observed * transpose(innovation_observed)))
            Sigma_y[observed, observed] = R
            H = Chat[observed, :]
        else
            Psi = propagated.Psi
            innovation_update = innovation
            R = assure_symmetry((1-rho_value) .* Sigma_y +
                                rho_value .* (innovation * transpose(innovation)))
            Sigma_y = R
            H = Chat
        end
        S = transpose(Psi) * P * Psi + mu .* R
        invS = assure_symmetry(pinv(S))
        K = P * Psi * invS
        P = assure_symmetry(P - K * S * transpose(K)) ./ mu
        theta = theta + K * innovation_update
        theta_history[k, :] = theta

        if kalman
            delta = sequence.time[k] - sequence.time[k-1]
            transition = exp(Ahat * delta)
            Px_prediction = assure_symmetry(transition * Px * transpose(transition) + Sigma_x)
            Sx = assure_symmetry(H * Px_prediction * transpose(H) + R)
            gain = Px_prediction * transpose(H) * pinv(Sx)
            Px = assure_symmetry(Px_prediction - gain * Sx * transpose(gain))
            x_corrected[k, :] = x_predictions[k, :] + gain * innovation_update
        end
        max_symmetry_error = max(max_symmetry_error,
                                 maximum(abs, P - transpose(P)),
                                 maximum(abs, Px - transpose(Px)),
                                 maximum(abs, Sigma_y - transpose(Sigma_y)))
        all(isfinite, theta) || error("non-finite parameters at sequence point $k")
        all(isfinite, P) || error("non-finite parameter covariance at sequence point $k")
        if verbose && (k % 1000 == 0 || k == M)
            @printf("%s: %d/%d points, window output RMSE %.6g\n",
                    isempty(label) ? string(mode) : label, k, M,
                    sqrt(window_cost / max(window_samples, 1)))
            window_cost = 0.0
            window_samples = 0
        end
    end
    # Return the same accepted A/B pair used by prediction, rather than mixing
    # the last candidate B with an older A as the MATLAB loop did.
    model = StateSpace(Ahat, Bhat, Chat, Dhat)
    elapsed = (time_ns() - started) / 1e9
    actual_label = isempty(label) ? "$(mode)_kf_$(kalman)" : label
    return IdentificationResult(actual_label, mode, kalman, theta_history,
                                accepted_history, model, x_predictions, x_corrected,
                                fallbacks, P, Px, Sigma_y, auxiliary,
                                max_symmetry_error, elapsed)
end

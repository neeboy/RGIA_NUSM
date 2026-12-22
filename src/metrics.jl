# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

rmse(residual::AbstractArray) = sqrt(sum(abs2, residual) / length(residual))

function masked_rmse(residual::AbstractArray, mask::AbstractArray{Bool})
    count(mask) > 0 || return NaN
    return sqrt(sum(abs2, residual[mask]) / count(mask))
end

"""Evaluate one identification result with standard RMSE (not sqrt of a norm)."""
function evaluate(result::IdentificationResult, data::NUSMData,
                  sequence::NUSMSequence, config::SystemConfig)
    simulation = simulate(result.model, data.fast_input, data.time)
    mask = data.output_downsample
    observed_count = count(mask)
    output_residual = data.fast_output - simulation.output
    output_rmse = masked_rmse(output_residual, mask)
    iterative_residual = data.X[sequence.indices, :] - state_estimates(result)
    free_residual = data.X[sequence.indices, :] - simulation.X[sequence.indices, :]
    truth = theta_from_matrices(config.A, config.B)
    accepted_A, accepted_B = matrices_from_theta(result.accepted_theta_history[end, :], config.p, config.q, config.n0)
    model_consistency = max(maximum(abs, result.model.A - accepted_A),
                            maximum(abs, result.model.B - accepted_B))
    true_poles = sort(eigvals(config.A); by=x -> (real(x), imag(x)))
    estimated_poles = sort(eigvals(result.model.A); by=x -> (real(x), imag(x)))
    pole_error = maximum(abs, true_poles - estimated_poles)
    return (label=result.label, mode=result.mode, kalman=result.kalman,
            parameter_mae=mean(abs, result.theta_history[end, :] - truth),
            accepted_parameter_mae=mean(abs, result.accepted_theta_history[end, :] - truth),
            output_rmse=output_rmse,
            state_prediction_rmse=rmse(iterative_residual),
            free_simulation_state_rmse=rmse(free_residual),
            max_pole_real=maximum(real, eigvals(result.model.A)),
            max_pole_error=pole_error,
            model_consistency=model_consistency,
            stability_fallbacks=count(result.stability_fallbacks),
            max_symmetry_error=result.max_symmetry_error,
            observed_values=observed_count,
            sequence_points=length(sequence.indices),
            elapsed_seconds=result.elapsed_seconds)
end

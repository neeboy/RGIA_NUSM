# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

module RGIANUSM

using Dates
using LinearAlgebra
using Printf
using Random
using Serialization
using Statistics

include("types.jl")
include("simulation.jl")
include("inputs.jl")
include("sampling.jl")
include("identification.jl")
include("metrics.jl")
include("plotting.jl")
include("experiments.jl")

export StateSpace, SystemConfig, IOData, SampledChannel, NUSMData, NUSMSequence
export IdentificationResult, ExperimentResult
export default_config, random_mimo_config, validate_config, theta_from_matrices, matrices_from_theta
export discretize_foh, simulate, generate_input, make_m_sequence, pseudo_random_sequence
export generate_io_data, downsample, generate_model_data, make_nusm_sequence
export initial_identification_model, sensitivity_discretization, propagate_sensitivities
export identify, run_experiment, evaluate, save_experiment, load_experiment
export save_all_figures

end # module RGIANUSM

# Copyright (c) 2006-2026 Boyi Ni
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
# See LICENSE for the full license terms.

const SVG_COLORS = ["#2166ac", "#b2182b", "#1b7837", "#762a83", "#e08214",
                    "#4393c3", "#d6604d", "#5aae61", "#9970ab", "#fdb863"]

escape_xml(text) = replace(string(text), '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")

function sampled_indices(N::Int, limit::Int=2000)
    N <= limit && return collect(1:N)
    return unique(round.(Int, range(1, N; length=limit)))
end

"""Small dependency-free SVG writer for portable research figures."""
function write_svg(path::AbstractString, title::AbstractString, panels)
    single_panel = length(panels) == 1
    width = 1100
    panel_height = single_panel ? 560 : 270
    left, right, top = 85, 25, 65
    height = single_panel ? 680 : top + panel_height * length(panels) + 20
    open(path, "w") do io
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect x=\"0\" y=\"0\" width=\"$width\" height=\"$height\" fill=\"#ffffff\"/>")
        println(io, "<style>text{font-family:Arial,sans-serif;fill:#222}.title{font-size:22px;font-weight:600}.axis{font-size:12px}.panel{font-size:15px;font-weight:600}</style>")
        println(io, "<text x=\"$(width/2)\" y=\"32\" text-anchor=\"middle\" class=\"title\">$(escape_xml(title))</text>")
        for (panel_index, panel) in enumerate(panels)
            x = Vector{Float64}(panel.x)
            isempty(x) && continue
            offset = top + (panel_index-1)*panel_height
            plot_bottom = single_panel ? height - 60 : offset + panel_height - 50
            plot_top = offset + (single_panel ? 60 : 40)
            plot_width = width - left - right
            plot_height = plot_bottom - plot_top
            xmin, xmax = extrema(x)
            xmax == xmin && (xmax = xmin + 1)
            finite_values = Float64[]
            for series in panel.series
                append!(finite_values, filter(isfinite, series[3]))
            end
            isempty(finite_values) && continue
            ymin, ymax = extrema(finite_values)
            padding = max(0.05*(ymax-ymin), 1e-8)
            ymin -= padding
            ymax += padding
            sx(value) = left + (value-xmin)/(xmax-xmin)*plot_width
            sy(value) = plot_bottom - (value-ymin)/(ymax-ymin)*plot_height
            println(io, "<text x=\"$left\" y=\"$(offset+15)\" class=\"panel\">$(escape_xml(panel.label))</text>")
            println(io, "<line x1=\"$left\" y1=\"$plot_top\" x2=\"$left\" y2=\"$plot_bottom\" stroke=\"#555\"/>")
            println(io, "<line x1=\"$left\" y1=\"$plot_bottom\" x2=\"$(width-right)\" y2=\"$plot_bottom\" stroke=\"#555\"/>")
            @printf(io, "<text x=\"%d\" y=\"%d\" text-anchor=\"end\" class=\"axis\">%.4g</text>\n", left-8, plot_top+4, ymax)
            @printf(io, "<text x=\"%d\" y=\"%d\" text-anchor=\"end\" class=\"axis\">%.4g</text>\n", left-8, plot_bottom, ymin)
            @printf(io, "<text x=\"%d\" y=\"%d\" class=\"axis\">%.4g</text>\n", left, plot_bottom+18, xmin)
            @printf(io, "<text x=\"%d\" y=\"%d\" text-anchor=\"end\" class=\"axis\">%.4g</text>\n", width-right, plot_bottom+18, xmax)
            for (series_index, series) in enumerate(panel.series)
                label, color, values = series[1], series[2], Vector{Float64}(series[3])
                dashed = length(series) >= 4 && series[4]
                length(values) == length(x) || throw(DimensionMismatch("plot x/y lengths differ"))
                indices = sampled_indices(length(x))
                chunks = String[]
                current = String[]
                for index in indices
                    if isfinite(values[index]) && isfinite(x[index])
                        push!(current, @sprintf("%.2f,%.2f", sx(x[index]), sy(values[index])))
                    elseif !isempty(current)
                        push!(chunks, join(current, ' '))
                        empty!(current)
                    end
                end
                !isempty(current) && push!(chunks, join(current, ' '))
                dash = dashed ? " stroke-dasharray=\"7,5\"" : ""
                for points in chunks
                    path_data = "M" * join(split(points), 'L')
                    println(io, "<path d=\"$path_data\" fill=\"none\" stroke=\"$color\" stroke-width=\"1.25\"$dash/>")
                end
                if panel_index == 1 && series_index <= 4
                    lx = left + 230 + (series_index-1)*210
                    println(io, "<line x1=\"$lx\" y1=\"$(offset+12)\" x2=\"$(lx+20)\" y2=\"$(offset+12)\" stroke=\"$color\" stroke-width=\"2\"$dash/>")
                    println(io, "<text x=\"$(lx+25)\" y=\"$(offset+16)\" class=\"axis\">$(escape_xml(label))</text>")
                end
            end
        end
        println(io, "</svg>")
    end
    return path
end

"""Save five non-overwriting SVG figures for each of the four experiments."""
function save_all_figures(experiment::ExperimentResult, directory::AbstractString)
    mkpath(directory)
    data, sequence, config = experiment.data, experiment.sequence, experiment.config
    truth = theta_from_matrices(config.A, config.B)
    paths = String[]
    for result in experiment.results
        simulation = simulate(result.model, data.fast_input, data.time)
        estimated_states = state_estimates(result)
        theta_series = [("θ$j", SVG_COLORS[mod1(j, length(SVG_COLORS))],
                         result.theta_history[:, j], false) for j in 1:length(truth)]
        append!(theta_series, [("true θ$j", "#777777", fill(truth[j], length(sequence.time)), true)
                               for j in 1:length(truth)])
        path = joinpath(directory, "$(result.label)_theta.svg")
        write_svg(path, "Recursive parameters — $(result.label)", [(x=sequence.time, label="Parameters", series=theta_series)])
        push!(paths, path)

        output_panels = []
        for channel in 1:config.p
            observed = findall(data.output_downsample[:, channel])
            x = data.time[observed]
            measured = data.fast_output[observed, channel]
            predicted = simulation.output[observed, channel]
            push!(output_panels, (x=x, label="Output $channel",
                series=[("measurement", "#b2182b", measured),
                        ("simulation", "#2166ac", predicted),
                        ("error", "#222222", measured-predicted)]))
        end
        path = joinpath(directory, "$(result.label)_output.svg")
        write_svg(path, "Final model output — $(result.label)", output_panels)
        push!(paths, path)

        iterative_panels = []
        free_panels = []
        for channel in 1:config.n0
            actual = data.X[sequence.indices, channel]
            iterated = estimated_states[:, channel]
            free = simulation.X[sequence.indices, channel]
            push!(iterative_panels, (x=sequence.time, label="State $channel",
                series=[("truth", "#b2182b", actual), ("estimate", "#2166ac", iterated),
                        ("error", "#222222", actual-iterated)]))
            push!(free_panels, (x=sequence.time, label="State $channel",
                series=[("truth", "#b2182b", actual), ("simulation", "#2166ac", free),
                        ("error", "#222222", actual-free)]))
        end
        path = joinpath(directory, "$(result.label)_iterative_state.svg")
        write_svg(path, "Recursive state estimates — $(result.label)", iterative_panels)
        push!(paths, path)
        path = joinpath(directory, "$(result.label)_free_state.svg")
        write_svg(path, "Final model states — $(result.label)", free_panels)
        push!(paths, path)

        poles = zeros(ComplexF64, length(sequence.indices), config.n0)
        for k in eachindex(sequence.indices)
            A, _ = matrices_from_theta(result.theta_history[k, :], config.p, config.q, config.n0)
            poles[k, :] = eigvals(A)
        end
        pole_series = [("estimated $j", SVG_COLORS[mod1(j, length(SVG_COLORS))], real.(poles[:, j]), false) for j in 1:config.n0]
        append!(pole_series, [("true $j", "#777777", fill(real(eigvals(config.A)[j]), length(sequence.time)), true)
                              for j in 1:config.n0])
        path = joinpath(directory, "$(result.label)_poles.svg")
        write_svg(path, "Real parts of identified poles — $(result.label)",
                  [(x=sequence.time, label="Pole real parts", series=pole_series)])
        push!(paths, path)
    end
    return paths
end

import RKM: AdaptiveTimeStep, adaptive_code_label, get_linestyle
import LinearAlgebra: norm
import Statistics: mean
import Plots: plot, plot!
import Setfield: @set

function efficiency_curve(y0::Vector{T}, y_exact::Function, dy_dt!::Function;
             precision::Type{T2}, dict::OrderedDict{<:AdaptiveTimeStep, <:Vector},
             epsilon_vect::Vector{Float64}, t0::T, tf::Float64, dt0::Float64,
             p::Vector{Float64}, xlims = (1e2, 1e5),
             ylims = (1e-20, 1e0)) where {T <: AbstractFloat, T2 <: AbstractFloat}
    plt = plot()

    for adaptive in keys(dict)
        for method in dict[adaptive]
            FE = Vector{Float64}()
            mean_err = Vector{Float64}()
            p_norm = adaptive.p_norm

            # TODO: sort out how to do efficiency for fixed time step
            for epsilon in epsilon_vect
                adaptive = @set adaptive.epsilon = epsilon
                adaptive = @set adaptive.alpha = epsilon
                adaptive = @set adaptive.delta = epsilon

                options = SolverOptions(; adaptive, method, precision)

                # dt0 = epsilon
                # options = SolverOptions(; adaptive = Fixed(), method, precision)

                sol = evolve_ode(y0, t0, tf, dt0, dy_dt!, options, p)

                t, y = get_solution(sol)

                # TODO: redo this for better memory efficiency
                y_ex = zeros(BigFloat, size(y)...)
                err = zeros(BigFloat, length(t))

                # TODO: how to skip passing dimensions?
                for i in eachindex(t)
                    i == 1 ? continue : nothing # skip initial condition
                    y_ex[i,:] = y_exact(t[i]; N = sol.dimensions[1])
                    err[i] = norm(y[i,:] .- y_ex[i,:], p_norm)
                end

                append!(FE, sol.FE)
                append!(mean_err, mean(err))

                sol.FE[1] < xlims[2] || break
                if !isnan(mean(err))
                    mean(err) > ylims[1] || break
                end
            end
            code_name = method.code_name*adaptive_code_label(adaptive)
            linestyle = get_linestyle(adaptive)
            norm_label = isinf(p_norm) ? "∞" : "$(Int(p_norm))"

            # TODO: separate legends for SDRK, ERK
            plot!(FE, mean_err;
                  size = (900, 600), linewidth = 2, linestyle, label = code_name,
                  legend = :outertopright, legendtitlefontsize = 12, legendfontsize = 12,
                  xlabel = "Function evaluations", ylabel = "Mean L$norm_label error",
                  yguidefontsize = 14, ytickfontsize = 12, yaxis = :log, ylims,
                  xguidefontsize = 14, xtickfontsize = 12, xaxis = :log, xlims,
                )
        end
    end
    plt
end
# TODO update docstring
"""
    evolve_ode!(sol::Solution{T1}, y0::Vector{T}, t0::T, tf::Float64,
                dt0::Float64, dy_dt!::Function, options::SolverOptions{T1},
                p::Vector{Float64} = Float64[];
                abstract_params = nothing) where {T <: AbstractFloat,
                                                  T1 <: AbstractFloat}

Required parameters: `sol`, `y0`, `t0`, tf`, `dt0`, `dy_dt!`, `options`
"""
function evolve_ode!(sol::Solution{T1}, y0::Vector{T}, t0::T, tf::Float64,
                     dt0::Float64, dy_dt!::Function, options::SolverOptions{T1},
                     p::Vector{Float64} = Float64[];
                     abstract_params = nothing) where {T <: AbstractFloat,
                                                       T1 <: AbstractFloat}
    config_bytes = @allocated begin
        clear_solution!(sol)

        # get solver options
        adaptive = options.adaptive
        method = options.method
        timer = options.timer
        state_jacobian = options.state_jacobian
        root_finder = options.root_finder
        eigenmax = options.eigenmax
        sensitivity = options.sensitivity
        interpolator = options.interpolator
        save_solution = options.save_solution
        save_time_derivative = options.save_time_derivative
        show_progress = options.show_progress
        time_subroutine = options.time_subroutine
        precision = options.precision

        reset_timer!(timer)

        dimensions = size(y0, 1)
        coefficients = length(p)
        sol.dimensions .= dimensions
        sol.coefficients .= coefficients

        # initial conditions
        y = y0 .|> precision

        t0 = rationalize(t0) |> precision
        tf = rationalize(tf) |> precision
        dt0 = rationalize(dt0) |> precision

        t  = [t0]
        dt = [dt0, dt0]

        # change parameter type
        p = p .|> precision

        # reconstruction
        method = reconstruct_method(method, precision)

        order = method.order
        adaptive = reconstruct_adaptive(adaptive, order)

        # configure cache
        update_cache = build_cache(method, precision, y, dt, state_jacobian, adaptive,
                                   dimensions, coefficients, sensitivity, eigenmax)

        y = update_cache.y
        y_tmp = update_cache.y_tmp
        f = update_cache.f
        f_tmp = update_cache.f_tmp
        J = update_cache.J

        # TODO: magnus cache doesnt have this yet
        if !(sensitivity isa NoSensitivity)
            S = update_cache.S
            S_tmp = update_cache.S_tmp
        end

        # create ODE wrappers
        ode_wrap_y! = ODEWrapperState([t0], p, abstract_params,
                                      dy_dt!, time_subroutine)
        ode_wrap_p! = ODEWrapperParam([t0], y_tmp, abstract_params, dy_dt!)

        iteration = method.iteration
        if iteration isa Implicit || !(sensitivity isa NoSensitivity)
            state_jacobian = reconstruct_jacobian(state_jacobian, ode_wrap_y!,
                                                  f_tmp, y, time_subroutine)
        end
        if iteration isa Implicit && !(method isa MagnusAugmented)
            res = update_cache.res
            root_finder = reconstruct_root_finder(root_finder, res, J, time_subroutine)
        end
        sensitivity = reconstruct_sensitivity(sensitivity, ode_wrap_p!, f_tmp,
                                              p, time_subroutine)

        # for progress bar
        checkpoints = collect(LinRange(t0, tf, 101))[2:end]
        progress = Progress(100; desc = "  Progress: ", showspeed = true, color = :gray)

        # time to store solution
        save_time = [0.0]

        # evaluate ODE at initial time and store in f/f_tmp
        ode_wrap_y!(f, t[1], y)
        @.. f_tmp = f

        # evaluate Jacobian at initial time and store in J (Magnus only)
        if method isa Magnus
            set_wrapper!(ode_wrap_y!, t[1])
            evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y, f)
        end

        # initialize eigenvalue/eigenvector
        @.. y_tmp = y
        if iteration isa Implicit && !(eigenmax isa NoEigenMax)
            # TODO: magnus cache probably won't have these
            lambda_LR = update_cache.lambda_LR
            x0 = update_cache.x0
            compute_max_eigenvalue!(eigenmax, lambda_LR, x0, J, state_jacobian,
                                    ode_wrap_y!, y_tmp, f_tmp)
        end
    end

    # sizehint solution
    if save_solution
        stages = method.stages
        sizehint_solution!(adaptive, interpolator, sol, t0, tf, dt0, sensitivity,
                           save_time_derivative, stages, iteration, eigenmax)
    end

    config = RKMConfig(ode_wrap_y!, update_cache, state_jacobian, root_finder,
                       eigenmax, sensitivity, ode_wrap_p!, interpolator)

    loop_stats = @timed begin
        # save initial condition
        if save_solution
            push!(sol.t, t[1])
            append!(sol.y, y)
            if save_time_derivative || interpolator isa CubicHermite
                append!(sol.f, f)
            end
            if !(sensitivity isa NoSensitivity)
                append!(sol.S, S)
            end
            if iteration isa Implicit && !(eigenmax isa NoEigenMax)
                append!(sol.lambda_LR, lambda_LR)
            end
        end
        # time evolution loop
        while true
            if show_progress
                set_current_system_time!(timer)
                monitor_progress(progress, checkpoints, t, timer, dt)
            end
            if stop_solver(t, dt, tf, timer, show_progress)
                break
            end
            adjust_final_time_steps!(t, dt, tf)

            evolve_one_time_step!(method, adaptive, t, dt, config)
            t[1] += dt[1]
            timer.total_steps[1] += 1

            # note: missing dy evaluation at final time (not critical but awkward)
            if save_solution
                output_solution!(sol, save_time, update_cache, t, options, timer)
                # TODO: move to output_solution (9/16/25 was not able to...)
                if iteration isa Implicit && !(eigenmax isa NoEigenMax)
                    append!(sol.lambda_LR, lambda_LR)
                end
            end
            # get updated values from tmp caches
            @.. y = y_tmp
            @.. f = f_tmp
            # TODO: magnus cache doesnt have this yet
            if !(sensitivity isa NoSensitivity)
                @.. S = S_tmp
            end
        end
    end

    compute_runtimes!(sol.runtimes, config, loop_stats, save_time)
    compute_stats!(sol, save_solution, adaptive, timer, config, loop_stats, config_bytes)

    return nothing
end

"""
    evolve_ode(y0::Vector{T}, t0::T, tf::Float64, dt0::Float64,
               dy_dt!::Function, options::SolverOptions{T1},
               p::Vector{Float64} = Float64[];
               abstract_params = nothing) where {T <: AbstractFloat,
                                                 T1 <: AbstractFloat}

Required parameters: `y0`, `t0`, `tf`, `dt0`, `dy_dt!`, `options`
"""
function evolve_ode(y0::Vector{T}, t0::T, tf::Float64, dt0::Float64,
                    dy_dt!::Function, options::SolverOptions{T1},
                    p::Vector{Float64} = Float64[];
                    abstract_params = nothing) where {T <: AbstractFloat,
                                                      T1 <: AbstractFloat}
    sol = Solution(options)
    evolve_ode!(sol, y0, t0, tf, dt0, dy_dt!, options, p; abstract_params)
    return sol
end

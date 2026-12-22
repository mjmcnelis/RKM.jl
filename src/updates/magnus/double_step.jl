
function evolve_one_time_step!(method::M, adaptive::Doubling,
                               t::Vector{T}, dt::Vector{T},
                               config::RKMConfig) where {M <: Magnus,
                                                         T <: AbstractFloat}
    # TODO: reuse step doubling routine for both RK and Magnus
    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian

    epsilon = adaptive.epsilon
    alpha = adaptive.alpha
    delta = adaptive.delta
    p_norm = adaptive.p_norm
    max_attempts = adaptive.max_attempts
    total_attempts = adaptive.total_attempts
    pid = adaptive.pid
    limiter = adaptive.limiter
    initialized_controller = adaptive.initialized_controller

    dt_min = limiter.dt_min
    dt_max = limiter.dt_max

    y = update_cache.y
    y_tmp = update_cache.y_tmp
    f_tmp = update_cache.f_tmp
    J = update_cache.J
    y1 = update_cache.y1
    y2 = update_cache.y2

    order = method.order[1]                             # order of scheme

    dt[1] = dt[2]                                       # initialize time step
    rescale = T(1.0)                                    # default time step rescaling

    attempts = 1
    while true                                          # start step doubling routine
        dt[1] = min(dt_max, max(dt_min, dt[1]*rescale)) # increase dt for next attempt

        double_step!(method, t, dt, config)

        res = y1
        @.. res = (y2 - y1) / (2.0^order - 1.0)         # estimate local truncation error

        @.. y2 += res                                   # Richardson extrapolation

        # note: have modified norm function for DoubleFloat
        e_norm = norm(res, p_norm)                      # compute norms
        y_norm = norm(y2, p_norm)
        Δy = y1
        @.. Δy = y2 - y
        Δy_norm = norm(Δy, p_norm)

        tol = max(epsilon*y_norm, alpha, delta*Δy_norm) # compute tolerance

        if !initialized_controller[1]                   # initialize controller variables
            initialize_controller!(update_cache, e_norm, tol, dt[1])
        end

        if iszero(e_norm)                               # compute scaling factor for dt
            rescale = T(limiter.high)
        else
            rescale = rescale_time_step(pid, update_cache, tol, e_norm)
            rescale = limit_time_step(limiter, rescale)
            # TODO: need to track rescale in the controller
            #       both for accepted and rejected step
        end

        dt[2] = min(dt_max, max(dt_min, dt[1]*rescale)) # projected dt for next iteration

        if e_norm <= tol                                # compare error to tolerance
            set_previous_control_vars!(update_cache, e_norm, tol, dt[1])
            break
        end
        attempts <= max_attempts || (println("step doubling exceeded $max_attempts attempts");
                                     set_previous_control_vars!(update_cache, e_norm, tol, dt[1]);
                                     break)
        attempts += 1
    end
    total_attempts[1] += attempts
    initialized_controller[1] = true

    @.. y_tmp = y2                                      # get iteration

    # evaluate ODE and Jacobian at next time step (store in f_tmp, J)
    ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
    set_wrapper!(ode_wrap_y!, t[1] + dt[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y_tmp, f_tmp)

    return nothing
end

function double_step!(method::M, t::Vector{T},
                      dt::Vector{T}, config::RKMConfig) where {M <: Magnus,
                                                               T <: AbstractFloat}
    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian

    y = update_cache.y
    y_tmp = update_cache.y_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    y1 = update_cache.y1
    y2 = update_cache.y2
    J = update_cache.J

    # TODO: downside to doing full step first? double check

    # predictor for full step = linear tangent
    # @.. y_tmp = y + dt[1]*f

    # predictor for full step = quadratic tangent
    # TODO: allocate y_dual (maybe change y to dual)
    y_dual = Dual.(y, f)
    t_dual = Dual(t[1], 1.0)
    f_dual = Dual.(f, 1.0)
    ode_wrap_y!(f_dual, t_dual, y_dual)
    dfdt = partials.(f_dual, 1)
    @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt

    # compute b = f - J*y (store in f)
    mul!(f, J, y, -1.0, 1.0)

    # update full time step
    magnus_step!(method, t, dt, config)
    @.. y1 = y_tmp

    t_start = t[1]
    dt_start = dt[1]

    # predictor for first half-step = cubic Hermite interpolation
    ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
    @.. y_tmp = (y + y_tmp)/2.0 + dt[1]/8.0*(f - f_tmp)
    # note: cancel out J*y term (from b calculation)
    mul!(y_tmp, J, y, dt[1]/8.0, 1.0)

    # update two half time steps
    dt[1] /= 2.0

    # first half step
    magnus_step!(method, t, dt, config)
    @.. y2 = y_tmp

    # second half step
    # note: swap y, y2 values before/after second magnus_step!
    t[1] += dt[1]
    @.. y_tmp = y2
    @.. y2 = y
    @.. y = y_tmp

    # reinitialize ODE/Jacobian for 2nd half-step
    ode_wrap_y!(f, t[1], y)
    set_wrapper!(ode_wrap_y!, t[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y, f)

    # predictor for second half-step = full step
    @.. y_tmp = y1

    # compute b = f - J*y (store in f)
    mul!(f, J, y, -1.0, 1.0)

    magnus_step!(method, t, dt, config)
    @.. y = y2
    @.. y2 = y_tmp

    # undo changes to t, dt after double step finished
    t[1] = t_start
    dt[1] = dt_start

    return nothing
end

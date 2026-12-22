
function evolve_one_time_step!(method::M, adaptive::Fixed,
                               t::Vector{T}, dt::Vector{T},
                               config::RKMConfig) where {M <: Magnus, T <: AbstractFloat}

    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian

    y = update_cache.y
    y_tmp = update_cache.y_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    J = update_cache.J

    # predictor = linear tangent
    # @.. y_tmp = y + dt[1]*f

    # predictor = quadratic tangent
    # TODO: allocate y_dual (maybe change y to dual)
    y_dual = Dual.(y, f)
    t_dual = Dual(t[1], 1.0)
    f_dual = Dual.(f, 1.0)
    ode_wrap_y!(f_dual, t_dual, y_dual)
    dfdt = partials.(f_dual, 1)
    @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt

    # compute b = f - J*y (store in f)
    mul!(f, J, y, -1.0, 1.0)

    magnus_step!(method, t, dt, config)

    # evaluate ODE and Jacobian at next time step (store in f_tmp, J)
    ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
    set_wrapper!(ode_wrap_y!, t[1] + dt[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y_tmp, f_tmp)

    return nothing
end
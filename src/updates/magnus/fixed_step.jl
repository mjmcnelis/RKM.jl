
function evolve_one_time_step!(method::M, adaptive::Fixed,
                               t::Vector{T}, dt::Vector{T},
                               config::RKMConfig) where {M <: Magnus, T <: AbstractFloat}

    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian

    y_tmp = update_cache.y_tmp
    f_tmp = update_cache.f_tmp
    J = update_cache.J

    # note: can't precompute b = f - J*y here b/c predictor uses y,f
    # TODO: does this cause issues w/ step doubling? probably yes

    magnus_step!(method, t, dt, config)

    # evaluate ODE and Jacobian at next time step (store in f_tmp, J)
    ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
    set_wrapper!(ode_wrap_y!, t[1] + dt[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y_tmp, f_tmp)

    return nothing
end
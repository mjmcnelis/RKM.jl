
function evolve_one_time_step!(method::M, adaptive::Fixed,
                               t::Vector{T}, dt::Vector{T},
                               config::RKMConfig) where {M <: Magnus, T <: AbstractFloat}

    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian

    y = update_cache.y
    dydt_tmp = update_cache.dydt_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    J = update_cache.J

    # compute Jacobian (ODE should be precomputed)
    set_wrapper!(ode_wrap_y!, t[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y, f)

    magnus_step!(method, t, dt, config)

    # set slope to last iteration (then set to f in next time step)
    # TODO: what if it fails to converge?
    @.. f_tmp = dydt_tmp

    return nothing
end
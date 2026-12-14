
function magnus_step!(method::MagnusAugmented,
                      t::Vector{T}, dt::Vector{T},
                      config::RKMConfig) where T <: AbstractFloat

    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian
    root_finder = config.root_finder

    max_iterations = root_finder.max_iterations
    epsilon = root_finder.epsilon
    convergence_failures = root_finder.convergence_failures
    p_norm = root_finder.p_norm

    y = update_cache.y
    y_tmp = update_cache.y_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    J = update_cache.J
    J_tmp = update_cache.J_tmp
    gamma = update_cache.gamma
    linear_map = update_cache.linear_map
    phi_actions = update_cache.phi_actions
    krylovdim = update_cache.krylovdim
    krylov_subspace = update_cache.krylov_subspace
    phi_cache = update_cache.phi_cache
    res = update_cache.res

    # aliases for routine (don't use here until predictor bug fixed)
    # b = f

    # TODO: allocate y_dual (maybe change y to dual)
    y_dual = Dual.(y, f)
    t_dual = Dual(t[1], 1.0)
    f_dual = Dual.(f, 1.0)
    ode_wrap_y!(f_dual, t_dual, y_dual)
    dfdt = partials.(f_dual, 1)

    @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt

    # precompute b = f - J*y (stored in f)
    # TODO: replacement messes up predictor (above) in step doubling
    # b = f
    # mul!(b, J, y, -1.0, 1.0)
    b = f - J*y

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    for n in 1:max_iterations
        @.. res = y_tmp

        # TODO: see if finite jacobian is helping w/ robustness
        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - J_tmp*y_tmp (stored in f_tmp)
        b_tmp = f_tmp
        mul!(b_tmp, J_tmp, y_tmp, -1.0, 1.0)

        # gamma = (b + b_tmp)*dt/2 - (J*b_tmp - J_tmp*b)*dt^2/12
        @.. gamma = b
        @.. gamma += b_tmp
        @.. gamma *= 0.5*dt[1]
        mul!(gamma, J, b_tmp, -dt[1]^2/12.0, 1.0)
        mul!(gamma, J_tmp, b, dt[1]^2/12.0, 1.0)

        # compute y_mag = y + phi1(Omega0)*(gamma + Omega0*y)
        # note: reused f_tmp for intermediate vector
        Omega_y = f_tmp
        mul!(Omega_y, linear_map, y)
        @.. gamma += Omega_y

        arnoldi!(krylov_subspace, linear_map, gamma; m = krylovdim)
        k = 1
        phiv!(phi_actions, one(T), krylov_subspace, k;
              cache = phi_cache)# expmethod = ExpMethodGeneric(),)
        phi1v = view(phi_actions, :, k+1)
        @.. y_tmp = y + phi1v

        # # TODO: is there a better stopping criteria?
        @.. res -= y_tmp
        e_norm = norm(res, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if e_norm <= tol
            root_finder.iteration_bins[n] += 1
            break
        elseif n == max_iterations
            println("failed to converge after $n iterations")
            convergence_failures[1] += 1
            @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt
            break
        end
    end

    return nothing
end

function magnus_step!(method::MagnusGenerator,
                      t::Vector{T}, dt::Vector{T},
                      config::RKMConfig) where T <: AbstractFloat

    time_symmetric = method.time_symmetric

    ode_wrap_y! = config.ode_wrap_y!
    update_cache = config.update_cache
    state_jacobian = config.state_jacobian
    root_finder = config.root_finder

    max_iterations = root_finder.max_iterations
    epsilon = root_finder.epsilon
    convergence_failures = root_finder.convergence_failures
    p_norm = root_finder.p_norm

    y = update_cache.y
    y_tmp = update_cache.y_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    J = update_cache.J
    J_tmp = update_cache.J_tmp
    linear_map = update_cache.linear_map
    exp_action = update_cache.exp_action
    krylovdim = update_cache.krylovdim
    krylov_subspace = update_cache.krylov_subspace
    exp_cache = update_cache.exp_cache
    res = update_cache.res

    # TODO: allocate y_dual (maybe change y to dual)
    y_dual = Dual.(y, f)
    t_dual = Dual(t[1], 1.0)
    f_dual = Dual.(f, 1.0)
    ode_wrap_y!(f_dual, t_dual, y_dual)
    dfdt = partials.(f_dual, 1)

    @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt

    # reuse f?
    b = f - J*y

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    # TODO: add model option in MagnusGenerator
    expmethod = ExpMethodHigham2005Base()
    # expmethod = ExpMethodGeneric()

    for n in 1:max_iterations
        @.. res = y_tmp

        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - J_tmp*y_tmp (stored in f_tmp)
        b_tmp = f_tmp
        mul!(b_tmp, J_tmp, y_tmp, -1.0, 1.0)

        detJ = det(J)
        detJ_tmp = det(J_tmp)

        if iszero(detJ) || iszero(detJ_tmp)
            # fall back to numerical quadrature (trapezoid rule)
            # compute y_tmp = exp(-z0)*y + 0.5*dt[1]*(exp(-z0)*b + b_tmp)

            # TODO: reuse linear_cache.u (from root_finder or here?)
            u = -0.5*dt[1]*b_tmp

            # note: make sure to use b_tmp before overwriting f_tmp = b_tmp
            @.. f_tmp = y + 0.5*dt[1]*b
        else
            # compute y_tmp = exp(-z0)*y - 0.5*(I - exp(-z0))*(J_tmp\b_tmp + J\b)
            # or      y_tmp = exp(-z0)*y - (I - exp(-z0))*(J_tmp\b_tmp)
            if time_symmetric
                # TODO: replace w/ linear_cache.u, only solve J\b once
                u = 0.5*(J_tmp\b_tmp + J\b)
            else
                u = J_tmp\b_tmp
            end
            # note: don't use y_tmp b/c used by linear_map
            @.. f_tmp = y + u
        end
        arnoldi!(krylov_subspace, linear_map, f_tmp; m = krylovdim)
        expv!(exp_action, one(T), krylov_subspace; cache = exp_cache, expmethod)
        @.. y_tmp = exp_action - u

        # # TODO: is there a better stopping criteria?
        @.. res -= y_tmp
        e_norm = norm(res, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if e_norm <= tol
            root_finder.iteration_bins[n] += 1
            break
        elseif n == max_iterations
            println("failed to converge after $n iterations")
            convergence_failures[1] += 1
            @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt
            break
        end
    end

    return nothing
end

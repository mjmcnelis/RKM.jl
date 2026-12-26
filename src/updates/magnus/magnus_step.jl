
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

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    # aliases
    k = 1
    eta = view(phi_actions, :, k)
    phi1v = view(phi_actions, :, k+1)
    b = f

    for n in 1:max_iterations
        # TODO: see if finite jacobian is helping w/ robustness
        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - J_tmp*y_tmp (stored in f_tmp)
        b_tmp = f_tmp
        mul!(b_tmp, J_tmp, y_tmp, -1.0, 1.0)

        # compute gamma <- gamma + Omega*y where
        # gamma = (b + b_tmp)*dt/2 - (J*b_tmp - J_tmp*b)*dt^2/12
        mul!(gamma, linear_map, y)
        @.. gamma += (b + b_tmp)* dt[1]/2.0
        mul!(gamma, J, b_tmp, -dt[1]^2/12.0, 1.0)
        mul!(gamma, J_tmp, b, dt[1]^2/12.0, 1.0)

        # compute y_mag = y + phi1(Omega)*(gamma + Omega*y)
        arnoldi!(krylov_subspace, linear_map, gamma)#; m = krylovdim)

        # TODO: allocates once at initial time step
        phiv!(phi_actions, one(T), krylov_subspace, k;
              cache = phi_cache)# expmethod = ExpMethodGeneric(),)

        # iterate solution
        @.. eta = y + phi1v - y_tmp
        @.. y_tmp += eta

        # TODO: is there a better stopping criteria?
        eta_norm = norm(eta, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if eta_norm <= tol
            root_finder.iteration_bins[n] += 1
            break
        elseif n == max_iterations
            println("failed to converge after $n iterations")
            convergence_failures[1] += 1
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
    # res = update_cache.res

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    # TODO: add model option in MagnusGenerator
    expmethod = ExpMethodHigham2005Base()
    # expmethod = ExpMethodGeneric()

    # aliases
    b = f
    # u = res
    eta = exp_action

    for n in 1:max_iterations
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

        arnoldi!(krylov_subspace, linear_map, f_tmp)#; m = krylovdim)
        # expv!(exp_action, one(T), krylov_subspace; cache = exp_cache, expmethod)
        expv_tmp!(exp_action, one(T), krylov_subspace; cache = exp_cache, expmethod)

        # iterate solution
        @.. eta -= u + y_tmp
        @.. y_tmp += eta

        # TODO: is there a better stopping criteria?
        eta_norm = norm(eta, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if eta_norm <= tol
            root_finder.iteration_bins[n] += 1
            break
        elseif n == max_iterations
            println("failed to converge after $n iterations")
            convergence_failures[1] += 1
            break
        end
    end

    return nothing
end

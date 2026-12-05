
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
    Omega0 = update_cache.Omega0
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

    # TMP
    # Gy = copy(y_tmp)
    # krylovdim = 10      # later store in Magnus method (not the cache)
    # Ks = KrylovSubspace{eltype(y_tmp)}(length(gamma), krylovdim)
    # cache = ExpvCache{eltype(y_tmp)}(krylovdim)

    for n in 1:max_iterations+1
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

        if n == max_iterations + 1
            println("failed to converge after $(n-1) iterations")
            convergence_failures[1] += 1
            @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt
            break
        end

        # trapezoid is easiest thing to do now
        # Omega0 = (J + J_tmp)*dt/2 - (J*J_tmp - J_tmp*J)*dt^2/12
        @.. Omega0 = J
        @.. Omega0 += J_tmp
        @.. Omega0 *= 0.5*dt[1]
        mul!(Omega0, J, J_tmp, -dt[1]^2/12.0, 1.0)
        mul!(Omega0, J_tmp, J, dt[1]^2/12.0, 1.0)

        # compute y_mag = y + phi1(Omega0)*(gamma + Omega0*y)
        mul!(gamma, Omega0, y, 1.0, 1.0)
        _, G1 = phi(Omega0, 1; expmethod = ExpMethodGeneric(),)
        mul!(y_tmp, G1, gamma)
        @.. y_tmp += y

        # krylovdim = 10
        # Gy = expv(-1.0, z0, gamma; m = krylovdim)
        # @.. y_tmp -= Gy

        # arnoldi!(Ks, z0, gamma; m = krylovdim)
        # expv!(Gy, -1.0, Ks; cache = cache)
        # @.. y_tmp -= Gy

        # # TODO: is there a better stopping criteria?
        @.. res -= y_tmp
        e_norm = norm(res, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if e_norm <= tol
            root_finder.iteration_bins[n] += 1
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
    z0 = update_cache.z0
    res = update_cache.res

    ode_wrap_y!(f, t[1], y)
    set_wrapper!(ode_wrap_y!, t[1])
    evaluate_jacobian!(state_jacobian, J, ode_wrap_y!, y, f)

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

    for n in 1:max_iterations+1
        @.. res = y_tmp

        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - J_tmp*y_tmp (stored in f_tmp)
        b_tmp = f_tmp
        mul!(b_tmp, J_tmp, y_tmp, -1.0, 1.0)

        if n == max_iterations + 1
            println("failed to converge after $(n-1) iterations")
            convergence_failures[1] += 1
            @.. y_tmp = y + dt[1]*f + 0.5*dt[1]^2*dfdt
            break
        end

        # trapezoid is easiest thing to do now
        # z0 = -(J + J_tmp)*dt/2 + (J*J_tmp - J_tmp*J)*dt^2/12
        @.. z0 = J
        @.. z0 += J_tmp
        @.. z0 *= -0.5*dt[1]
        mul!(z0, J, J_tmp, dt[1]^2/12.0, 1.0)
        mul!(z0, J_tmp, J, -dt[1]^2/12.0, 1.0)

        detJ = det(J)
        detJ_tmp = det(J_tmp)

        if iszero(detJ) || iszero(detJ_tmp)
            # fall back to numerical quadrature (trapezoid rule)
            y_mag = exp(-z0)*y + 0.5*dt[1]*(exp(-z0)*b + b_tmp)
        else
            if time_symmetric
                y_mag = exp(-z0)*y - 0.5*(I - exp(-z0))*(J_tmp\b_tmp + J\b)
            else
                y_mag = exp(-z0)*y - (I - exp(-z0))*(J_tmp\b_tmp)
            end
        end

        @.. y_tmp = y_mag

        # # TODO: is there a better stopping criteria?
        @.. res -= y_tmp
        e_norm = norm(res, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        if e_norm <= tol
            root_finder.iteration_bins[n] += 1
            break
        end
    end

    return nothing
end

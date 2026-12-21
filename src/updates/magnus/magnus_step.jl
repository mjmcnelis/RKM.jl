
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
    dydt_tmp = update_cache.dydt_tmp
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

    # trial trajectory starts as linear extrapolation
    @.. y_tmp = y + dt[1]*f
    @.. dydt_tmp = f

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    for n in 1:max_iterations
        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - dydt_tmp (stored in f_tmp)
        b_tmp = f_tmp
        @.. b_tmp -= dydt_tmp

        # gamma = b_tmp*dt/2 - J*b_tmp*dt^2/12
        @.. gamma = 0.5*dt[1]*b_tmp
        mul!(gamma, J, b_tmp, -dt[1]^2/12.0, 1.0)

        # compute eta = phi1(Omega0) * gamma
        arnoldi!(krylov_subspace, linear_map, gamma; m = krylovdim)
        k = 1
        phiv!(phi_actions, one(T), krylov_subspace, k;
              cache = phi_cache)# expmethod = ExpMethodGeneric(),)
        eta_tmp = view(phi_actions, :, k+1)

        # compute eta-ODE: detadt = J*eta + b (reuse b_tmp or f_tmp)
        detadt_tmp = b_tmp
        mul!(detadt_tmp, J_tmp, eta_tmp, 1.0, 1.0)

        # iterate state and slope
        @.. y_tmp += eta_tmp
        @.. dydt_tmp += detadt_tmp

        # TODO: is there a better stopping criteria?
        eta_norm = norm(eta_tmp, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        detadt_norm = norm(detadt_tmp, p_norm)
        dydt_norm = norm(dydt_tmp, p_norm)
        tol_prime = epsilon * (1.0 + dydt_norm)

        if eta_norm <= tol && detadt_norm < tol_prime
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
    dydt_tmp = update_cache.dydt_tmp
    f = update_cache.f
    f_tmp = update_cache.f_tmp
    J = update_cache.J
    J_tmp = update_cache.J_tmp
    linear_map = update_cache.linear_map
    exp_action = update_cache.exp_action
    krylovdim = update_cache.krylovdim
    krylov_subspace = update_cache.krylov_subspace
    exp_cache = update_cache.exp_cache

    # trial trajectory starts as linear extrapolation
    @.. y_tmp = y + dt[1]*f
    @.. dydt_tmp = f

    set_wrapper!(ode_wrap_y!, t[1] + dt[1])

    # TODO: add model option in MagnusGenerator
    expmethod = ExpMethodHigham2005Base()
    # expmethod = ExpMethodGeneric()

    for n in 1:max_iterations
        ode_wrap_y!(f_tmp, t[1] + dt[1], y_tmp)
        evaluate_jacobian!(state_jacobian, J_tmp, ode_wrap_y!, y_tmp, f_tmp)

        # note: compute b_tmp = f_tmp - J_tmp*y_tmp (stored in f_tmp)
        b_tmp = f_tmp
        @.. b_tmp -= dydt_tmp

        detJ = det(J)
        detJ_tmp = det(J_tmp)

        if iszero(detJ) || iszero(detJ_tmp)
            # fall back to numerical quadrature (trapezoid rule)
            # compute y_tmp = exp(-z0)*y + 0.5*dt[1]*(exp(-z0)*b + b_tmp)

            # TODO: reuse linear_cache.u (from root_finder or here?)
            u = -0.5*dt[1]*b_tmp
        else
            # compute eta_tmp = - 0.5*(I - exp(-z0))*J_tmp\b_tmp
            # or      eta_tmp = - (I - exp(-z0))*(J_tmp\b_tmp)
            # TODO: replace w/ linear_cache.u
            u = J_tmp\b_tmp
            if time_symmetric
                @.. u *= 0.5
            end
        end
        arnoldi!(krylov_subspace, linear_map, u; m = krylovdim)
        expv!(exp_action, one(T), krylov_subspace; cache = exp_cache, expmethod)

        # nsubsteps = 6
        # ds = one(T) / nsubsteps
        # copyto!(exp_action, f_tmp)
        # for i in 1:nsubsteps
        #     arnoldi!(krylov_subspace, linear_map, exp_action; m = krylovdim)
        #     expv!(exp_action, ds, krylov_subspace; cache = exp_cache, expmethod)
        # end

        eta_tmp = exp_action
        @.. eta_tmp -= u

        # compute eta-ODE: detadt = J*eta + b (reuse b_tmp or f_tmp)
        detadt_tmp = b_tmp
        mul!(detadt_tmp, J_tmp, eta_tmp, 1.0, 1.0)

        # iterate state and slope
        @.. y_tmp += eta_tmp
        @.. dydt_tmp += detadt_tmp

        # TODO: is there a better stopping criteria?
        eta_norm = norm(eta_tmp, p_norm)
        y_norm = norm(y_tmp, p_norm)
        tol = epsilon * (1.0 + y_norm)

        detadt_norm = norm(detadt_tmp, p_norm)
        dydt_norm = norm(dydt_tmp, p_norm)
        tol_prime = epsilon * (1.0 + dydt_norm)

        if eta_norm <= tol && detadt_norm < tol_prime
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

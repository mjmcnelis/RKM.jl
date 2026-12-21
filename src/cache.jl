abstract type UpdateCache end

# TODO: maybe make separate one for multistep?
struct RungeKuttaCache{T} <: UpdateCache where T <: AbstractFloat
    dy::Matrix{T}
    dy_LM::Matrix{T}
    y::Vector{T}
    y_tmp::Vector{T}
    f_tmp::Vector{T}
    f::Vector{T}
    J::Union{Matrix{T}, SparseMatrixCSC{T,Int64}}
    y1::Vector{T}
    y2::Vector{T}
    res::Vector{T}
    S::Matrix{T}
    S_tmp::Matrix{T}
    dS::Array{T,3}
    lambda_LR::Vector{ComplexF64}
    x0::Vector{ComplexF64}
    e_prev::Vector{T}
    tol_prev::Vector{T}
    dt_prev::Vector{T}
end

# TODO: could multi-dispatch Magnus to construct a different cache
function build_cache(method::RungeKutta, precision::Type{T}, y::Vector{T},
                     dt::Vector{T}, state_jacobian::JacobianMethod,
                     adaptive::AdaptiveTimeStep,
                     dimensions::Int64, coefficients::Int64,
                     sensitivity::SensitivityMethod,
                     eigenmax::EigenMaxMethod) where T <: AbstractFloat

    iteration = method.iteration
    stages = method.stages

    no_sensitivity = sensitivity isa NoSensitivity

    ny = dimensions                                             # state
    np = no_sensitivity ? 0 : coefficients                      # parameters
    nJ = (iteration isa Explicit && no_sensitivity) ? 0 : ny    # Jacobian
    nm = adaptive isa Fixed ? 0 : ny                            # primary/embedded
    ne = iteration isa Explicit && adaptive isa Fixed ? 0 : ny  # residual error (res)
    nl = eigenmax isa NoEigenMax ? 0 : 1                        # eigenvalue

    if method isa LinearMultistep
        start_method = method.start_method
        dy = zeros(precision, ny, start_method.stages)
        dy_LM = zeros(precision, ny, stages)
    else
        dy = zeros(precision, ny, stages)
        dy_LM = Array{precision}(undef, 0, 0)
    end

    y_tmp = zeros(precision, ny)
    f_tmp = zeros(precision, ny)
    f = zeros(precision, ny)

    if hasproperty(state_jacobian, :sparsity) && size(state_jacobian.sparsity) == (ny, ny)
        J = state_jacobian.sparsity .|> precision
    else
        J = zeros(precision, nJ, nJ)
    end

    y1 = zeros(precision, nm)
    y2 = zeros(precision, nm)
    res = zeros(precision, ne)

    S = zeros(precision, ny, np)
    S_tmp = zeros(precision, ny, np)
    dS = zeros(precision, ny, np, stages)

    lambda_LR = zeros(ComplexF64, nl)

    if eigenmax isa KrylovEigenMax
        random_imaginary = eigenmax.random_imaginary
        if random_imaginary
            x0 = rand(ComplexF64, ny)
        else
            x0 = ComplexF64.(rand(ny))
        end
    else
        x0 = ComplexF64[]
    end

    # for time step controller
    e_prev = ones(precision, 2)
    tol_prev = ones(precision, 2)
    dt_prev  = ones(precision, 3)

    return RungeKuttaCache(dy, dy_LM, y, y_tmp, f_tmp, f, J, y1, y2, res, S,
                           S_tmp, dS, lambda_LR, x0, e_prev, tol_prev, dt_prev)
end

"""
    magnus_operator(A_1, A_2, dt, x_tmp)

Constructs a linear operator for `y = Omega*x`, where `Omega` is the Magnus matrix.

Required parameters: `A_1`, `A_2`, `dt`, `x_tmp`

Note:
- Currently, a second-order approximation is used to compute the matrix-vector product.
"""
function magnus_operator(A_1, A_2, dt, x_tmp)
    T = eltype(x_tmp)
    N = length(x_tmp)

    # y = (dt/2*(A_1 + A_2) - dt^2/12*[A_1, A_2])*x
    function Omegax!(y, x)
        # first compute (dt/2*I + dt^2/12*A_2)*A_1*x
        mul!(x_tmp, A_1, x)
        @.. y = dt[1]/2.0 * x_tmp
        mul!(y, A_2, x_tmp, dt[1]^2/12.0, 1.0)

        # then add (dt/2*I - dt^2/12*A_1)*A_2*x
        mul!(x_tmp, A_2, x)
        @.. y += dt[1]/2.0 * x_tmp
        mul!(y, A_1, x_tmp, -dt[1]^2/12.0, 1.0)

        return nothing
    end

    linear_map = LinearMap{T}(Omegax!, N; ismutating = true)
    return linear_map
end
struct MagnusAugmentedCache{T, KS, PC} <: UpdateCache where {T <: AbstractFloat,
                                                             KS <: KrylovSubspace,
                                                             PC <: PhivCache}
    y::Vector{T}
    y_tmp::Vector{T}
    dydt_tmp::Vector{T}
    f::Vector{T}
    f_tmp::Vector{T}
    J::Union{Matrix{T}, SparseMatrixCSC{T,Int64}}
    J_tmp::Union{Matrix{T}, SparseMatrixCSC{T,Int64}}
    gamma::Vector{T}
    # TODO: why does linear_map::LM increase allocations in solution output?
    linear_map::LinearMap{T}
    phi_actions::Matrix{T}
    krylovdim::Int64
    krylov_subspace::KS
    phi_cache::PC
    y1::Vector{T}
    y2::Vector{T}
    res::Vector{T}
    e_prev::Vector{T}
    tol_prev::Vector{T}
    dt_prev::Vector{T}
end

function build_cache(method::MagnusAugmented, precision::Type{T}, y::Vector{T},
                     dt::Vector{T}, state_jacobian::JacobianMethod,
                     adaptive::AdaptiveTimeStep, args...) where T <: AbstractFloat

    ny = length(y)
    nJ = ny
    nm = adaptive isa Fixed ? 0 : ny
    ne = ny

    y_tmp = zeros(precision, ny)
    dydt_tmp = zeros(precision, ny)
    f_tmp = zeros(precision, ny)
    f = zeros(precision, ny)

    if hasproperty(state_jacobian, :sparsity) && size(state_jacobian.sparsity) == (ny, ny)
        J = state_jacobian.sparsity .|> precision
    else
        J = zeros(precision, nJ, nJ)
    end
    J_tmp = copy(J)

    # specific to augmented Magnus
    gamma = zeros(precision, ny)

    # cache for in-place phi actions
    phi_actions = zeros(precision, ny, 2)

    # linear operator for y = Omega*x
    # note: uses y_tmp as intermediate cache (be careful)
    linear_map = magnus_operator(J, J_tmp, dt, view(phi_actions, :, 1))

    # TODO: pass to Magnus method?
    krylovdim = min(30, ny)
    # @show "Hi MagnusAugmented" krylovdim

    krylov_subspace = KrylovSubspace{T,T}(ny, krylovdim)
    phi_cache = PhivCache(phi_actions, krylovdim, 1)

    # for adaptive time stepping and convergence checks
    y1 = zeros(precision, nm)
    y2 = zeros(precision, nm)
    res = zeros(precision, ne)

    # for time step controller
    e_prev = ones(precision, 2)
    tol_prev = ones(precision, 2)
    dt_prev  = ones(precision, 3)

    cache = MagnusAugmentedCache(y, y_tmp, dydt_tmp, f, f_tmp, J, J_tmp, gamma, linear_map,
                                 phi_actions, krylovdim, krylov_subspace, phi_cache,
                                 y1, y2, res, e_prev, tol_prev, dt_prev)
    return cache
end

struct MagnusGeneratorCache{T, KS, EC} <: UpdateCache where {T <: AbstractFloat,
                                                             KS <: KrylovSubspace,
                                                             EC <: ExpvCache}
    # TODO: use dual type if need time derivatives for generator method
    y::Vector{T}
    y_tmp::Vector{T}
    dydt_tmp::Vector{T}
    f::Vector{T}
    f_tmp::Vector{T}
    J::Union{Matrix{T}, SparseMatrixCSC{T,Int64}}
    J_tmp::Union{Matrix{T}, SparseMatrixCSC{T,Int64}}
    linear_map::LinearMap{T}
    exp_action::Vector{T}
    krylovdim::Int64
    krylov_subspace::KS
    exp_cache::EC
    y1::Vector{T}
    y2::Vector{T}
    res::Vector{T}
    e_prev::Vector{T}
    tol_prev::Vector{T}
    dt_prev::Vector{T}
end

function build_cache(method::MagnusGenerator, precision::Type{T}, y::Vector{T},
                     dt::Vector{T}, state_jacobian::JacobianMethod,
                     adaptive::AdaptiveTimeStep, args...) where T <: AbstractFloat

    ny = length(y)
    nJ = ny
    nm = adaptive isa Fixed ? 0 : ny
    ne = ny

    y_tmp = zeros(precision, ny)
    dydt_tmp = zeros(precision, ny)
    f_tmp = zeros(precision, ny)
    f = zeros(precision, ny)

    if hasproperty(state_jacobian, :sparsity) && size(state_jacobian.sparsity) == (ny, ny)
        J = state_jacobian.sparsity .|> precision
    else
        J = zeros(precision, nJ, nJ)
    end
    J_tmp = copy(J)

    # cache for in-place exponential action
    exp_action = zeros(precision, ny)

    # linear operator for y = Omega*x (contains intermediate cache)
    linear_map = magnus_operator(J, J_tmp, dt, zeros(precision, ny))

    # TODO: pass to Magnus method?
    krylovdim = min(30, ny)
    # @show "Hey MagnusGenerator" krylovdim

    krylov_subspace = KrylovSubspace{T,T}(ny, krylovdim)
    exp_cache = ExpvCache{T}(krylovdim)

    y1 = zeros(precision, nm)
    y2 = zeros(precision, nm)
    res = zeros(precision, ne)

    # for time step controller
    e_prev = ones(precision, 2)
    tol_prev = ones(precision, 2)
    dt_prev  = ones(precision, 3)

    cache = MagnusGeneratorCache(y, y_tmp, dydt_tmp, f, f_tmp, J, J_tmp, linear_map,
                                 exp_action, krylovdim, krylov_subspace, exp_cache,
                                 y1, y2, res, e_prev, tol_prev, dt_prev)
    return cache

    # or I need to update jacobian_method to use y ~ dual vector (time derivative)
    # jacobian will likely need AD for generator method
end
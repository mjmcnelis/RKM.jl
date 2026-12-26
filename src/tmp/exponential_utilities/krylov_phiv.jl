
function expv_tmp!(w, t, Ks; cache, expmethod)
    beta = Ks.beta
    m = Ks.m
    if iszero(beta)
        @.. w = 0.0
    elseif isone(m)
        c = exp(t * Ks.H[1, 1])
        V = Ks.V
        for i in eachindex(w)
            w[i] = beta * (V[i, 1] * c)
        end
    else
        expv!(w, t, Ks; cache, expmethod)
    end
    return nothing
end
"""A periodic potential with an energy lower bound for rejection sampling."""
struct PeriodicPotential{F,G}
    name::String
    potential::F
    derivative::G
    period::Float64
    lower_bound::Float64
    function PeriodicPotential(name, potential::F, derivative::G, period, lower_bound=0.0) where {F,G}
        isfinite(period) && period > 0 || throw(ArgumentError("period must be positive and finite"))
        isfinite(lower_bound) || throw(ArgumentError("lower bound must be finite"))
        new{F,G}(name, potential, derivative, Float64(period), Float64(lower_bound))
    end
end

wrap_position(x, L=2π) = -L/2 <= x < L/2 ? x : mod(x + L/2, L) - L/2
energy(p::PeriodicPotential, x) = p.potential(wrap_position(x, p.period))
gradient(p::PeriodicPotential, x) = p.derivative(wrap_position(x, p.period))

cosine_potential() = PeriodicPotential("cosine", x -> (1-cos(x))/2, x -> sin(x)/2, 2π)
doublewell_potential() = PeriodicPotential("doublewell", x -> (x*x-1)^2, x -> 4*x*(x*x-1), 2π)
free_potential() = PeriodicPotential("free", x -> 0.0, x -> 0.0, 2π)

function check_beta(beta)
    isfinite(beta) && beta > 0 || throw(ArgumentError("beta must be positive and finite"))
end

function check_dt(dt)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be positive and finite"))
end

function logmeanexp(v)
    m = maximum(v)
    return m + log(mean(exp.(v .- m)))
end

"""Periodic midpoint quadrature of the normalized Gibbs density."""
function gibbs_density(p::PeriodicPotential, beta; ngrid=2048)
    check_beta(beta)
    ngrid > 1 || throw(ArgumentError("ngrid must exceed one"))
    h = p.period/ngrid
    x = collect(range(-p.period/2+h/2; step=h, length=ngrid))
    logw = -beta .* energy.(Ref(p), x)
    w = exp.(logw .- maximum(logw))
    return (x=x, density=w ./ (h*sum(w)))
end

"""Exact 1D continuum diffusivity (Lifson–Jackson) and complementary Green–Kubo coefficient."""
function theoretical_coefficients(p::PeriodicPotential, beta; ngrid=16384)
    check_beta(beta)
    ngrid > 1 || throw(ArgumentError("ngrid must exceed one"))
    h = p.period/ngrid
    x = range(-p.period/2+h/2; step=h, length=ngrid)
    v = beta .* energy.(Ref(p), x)
    D = exp(-logmeanexp(v) - logmeanexp(-v))/beta
    return (D=D, rho=1/beta-D)
end

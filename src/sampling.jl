"""Independent Gibbs samples using uniform-proposal rejection sampling."""
function gibbs_sample(p::PeriodicPotential, beta, n::Integer;
                      rng=Random.default_rng(), max_draws=100_000_000)
    check_beta(beta)
    n > 0 || throw(ArgumentError("n must be positive"))
    x = Vector{Float64}(undef, n)
    i = 1
    draws = 0
    while i <= n
        draws += 1
        draws <= max_draws || error("Rejection sampling exceeded max_draws")
        proposal = p.period*(rand(rng)-0.5)
        v = energy(p, proposal)
        v >= p.lower_bound-1e-12 || error("Invalid potential lower bound")
        if log(rand(rng)) <= -beta*(v-p.lower_bound)
            x[i] = proposal
            i += 1
        end
    end
    return x
end

@inline function em_step(p, x, dt, beta, noise, rng)
    delta = -dt*gradient(p,x) + noise*randn(rng)
    return wrap_position(x+delta,p.period), true
end

@inline function rwm_step(p, x, beta, proposal_std, rng)
    y = wrap_position(x + proposal_std*randn(rng), p.period)
    accept = log(rand(rng)) < -beta*(energy(p,y)-energy(p,x))
    return accept ? y : x, accept
end

@inline function mala_step(p, x, dt, beta, noise, rng)
    gx = gradient(p,x)
    delta = -dt*gx + noise*randn(rng)
    y = wrap_position(x+delta, p.period)
    gy = gradient(p,y)
    # Pair the lifted forward increment delta with reverse increment -delta.
    # This preserves detailed balance on the torus, including boundary crossings.
    logratio = -beta*(energy(p,y)-energy(p,x)) -
               beta/(4dt)*((-delta+dt*gy)^2-(delta+dt*gx)^2)
    accept = log(rand(rng)) < logratio
    return accept ? y : x, accept
end

"""
Evolve independent particles using :em, :rwm or :mala.
Return wrapped snapshots and an overall Metropolis acceptance rate.
Only :em represents physical Langevin time; the other schemes sample equilibrium.
"""
function evolve(method::Symbol, p::PeriodicPotential, initial::AbstractVector;
                beta=1.0, dt=0.005, steps::Integer=2000,
                save_steps=[0, steps], proposal_std=sqrt(2dt/beta),
                rng=Random.default_rng())
    check_beta(beta); check_dt(dt)
    method in (:em,:rwm,:mala) || throw(ArgumentError("unknown method"))
    !isempty(initial) || throw(ArgumentError("empty initial ensemble"))
    steps >= 0 || throw(ArgumentError("steps must be nonnegative"))
    isfinite(proposal_std) && proposal_std > 0 || throw(ArgumentError("invalid proposal_std"))
    targets = sort!(unique(Int.(collect(save_steps))))
    all(s -> 0 <= s <= steps, targets) || throw(ArgumentError("invalid save steps"))
    x = wrap_position.(Float64.(initial),p.period)
    snapshots = Dict{Int,Vector{Float64}}()
    0 in targets && (snapshots[0] = copy(x))
    accepted = 0
    noise = sqrt(2dt/beta)
    for k in 1:steps
        @inbounds for i in eachindex(x)
            xn, ok = if method === :em
                em_step(p,x[i],dt,beta,noise,rng)
            elseif method === :rwm
                rwm_step(p,x[i],beta,proposal_std,rng)
            else
                mala_step(p,x[i],dt,beta,noise,rng)
            end
            x[i] = xn
            accepted += ok
        end
        k in targets && (snapshots[k] = copy(x))
    end
    rate = method === :em || steps == 0 ? nothing : accepted/(length(x)*steps)
    return (snapshots=snapshots, acceptance_rate=rate)
end

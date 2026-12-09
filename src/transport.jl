"""
Estimate finite-time Einstein diffusion and truncated Green–Kubo transport.

The force is evaluated periodically, while displacement accumulates on the
unwrapped real line. Initial positions are independently sampled from Gibbs.
Standard errors describe Monte Carlo uncertainty, not time-discretization bias.
"""
function transport_coefficients(p::PeriodicPotential; beta=1.0, dt=0.005,
                                n_paths::Integer=20_000, steps::Integer=4000,
                                save_every::Integer=100, rng=Random.default_rng())
    check_beta(beta); check_dt(dt)
    n_paths >= 2 || throw(ArgumentError("need at least two paths"))
    steps > 0 && save_every > 0 || throw(ArgumentError("steps and save_every must be positive"))
    q = gibbs_sample(p,beta,n_paths; rng)
    force0 = -gradient.(Ref(p),q)
    force_prev = copy(force0)
    displacement = zeros(n_paths)
    integrated = zeros(n_paths)
    noise = sqrt(2dt/beta)
    result = NamedTuple[]
    for k in 1:steps
        @inbounds for i in eachindex(q)
            delta = dt*force_prev[i] + noise*randn(rng)
            displacement[i] += delta
            q[i] = wrap_position(q[i]+delta,p.period)
            force = -gradient(p,q[i])
            integrated[i] += beta*force0[i]*(force_prev[i]+force)*dt/2
            force_prev[i] = force
        end
        if k % save_every == 0 || k == steps
            t = k*dt
            d = displacement.^2 ./ (2t)
            D = mean(d)
            rho = mean(integrated)
            push!(result, (t=t, D=D, rho=rho, se_D=std(d)/sqrt(n_paths),
                se_rho=std(integrated)/sqrt(n_paths),
                D_plus_rho=D+rho, se_sum=std(d .+ integrated)/sqrt(n_paths)))
        end
    end
    return result
end

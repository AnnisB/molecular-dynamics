using MolecularDynamics, Random

# Run from the repository root: julia --project=. scripts/run_experiments.jl
# Optional argument "full" uses the report's finer timestep and larger ensemble.
# The full setting is computationally expensive.
full = "full" in ARGS
out = joinpath(@__DIR__, "..", "results")
mkpath(out)
beta = 1.0
dt = full ? 1e-4 : 0.005
n = full ? 100_000 : 15_000
n_transport = full ? 100_000 : 30_000
rng = MersenneTwister(2024)
for p in (cosine_potential(), doublewell_potential())
    println("Running ", p.name, " (dt=", dt, ")")
    initial = p.period .* (rand(rng,n) .- 0.5)
    eq_initial = gibbs_sample(p,beta,n; rng)
    grid = gibbs_density(p,beta; ngrid=1024)
    reference = theoretical_coefficients(p,beta)
    open(joinpath(out,p.name*"_reference.csv"),"w") do io
        println(io,"x,potential,gibbs")
        for (x,d) in zip(grid.x,grid.density)
            println(io,join((x,energy(p,x),d),","))
        end
    end
    times = (0.0,5.0,10.0)
    saves = round.(Int,collect(times)./dt)
    open(joinpath(out,p.name*"_equilibrium.csv"),"w") do io
        println(io,"method,initial,t,x,density")
        # Fixed bins keep output small even for the full ensemble.
        nbins = 64
        h = p.period/nbins
        for (label,positions) in (("uniform",initial),("gibbs",eq_initial))
            for method in (:em,:rwm,:mala)
                run = evolve(method,p,positions; beta,dt,steps=last(saves),save_steps=saves,rng)
                println("  ",label," ",method,": acceptance = ",run.acceptance_rate)
                for k in saves
                    counts = zeros(Int,nbins)
                    for x in run.snapshots[k]
                        j = clamp(floor(Int,(x+p.period/2)/h)+1,1,nbins)
                        counts[j] += 1
                    end
                    for j in 1:nbins
                        x = -p.period/2+(j-0.5)*h
                        println(io,join((method,label,k*dt,x,counts[j]/(n*h)),","))
                    end
                end
            end
        end
    end
    rows = transport_coefficients(p; beta,dt,n_paths=n_transport,
        steps=round(Int,20/dt),save_every=round(Int,0.25/dt),rng)
    open(joinpath(out,p.name*"_transport.csv"),"w") do io
        println(io,"t,D,rho,se_D,se_rho,D_plus_rho,se_sum,D_theory,rho_theory")
        for r in rows
            println(io,join((values(r)...,reference.D,reference.rho),","))
        end
    end
    println("  theory: ",reference,"; final estimates: ",last(rows))
end

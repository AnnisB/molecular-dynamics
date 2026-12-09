using MolecularDynamics, Random, Statistics, Test

@testset "Periodic potentials and quadrature" begin
    @test wrap_position(π) ≈ -π
    @test wrap_position(0.7+4π) ≈ 0.7
    for p in (cosine_potential(),doublewell_potential(),free_potential())
        @test energy(p,0.4) ≈ energy(p,0.4+2π)
        @test gradient(p,0.4) ≈ (energy(p,0.400001)-energy(p,0.399999))/2e-6 atol=1e-7
        ref = gibbs_density(p,1.0)
        @test sum(ref.density)*p.period/length(ref.x) ≈ 1
        th = theoretical_coefficients(p,1.0)
        @test 0 <= th.D <= 1+1e-12
        @test th.D+th.rho ≈ 1
    end
    @test theoretical_coefficients(free_potential(),2.0).D ≈ 0.5
    @test theoretical_coefficients(cosine_potential(),1.0).D ≈ 0.884175737 atol=1e-6
end

@testset "Sampling and invariance" begin
    p = cosine_potential()
    rng = MersenneTwister(14)
    x = gibbs_sample(p,1.0,6000; rng)
    ref = gibbs_density(p,1.0)
    target = sum(cos.(ref.x).*ref.density)*p.period/length(ref.x)
    @test abs(mean(cos.(x))-target) < 0.035
    for method in (:em,:rwm,:mala)
        r = evolve(method,p,x; dt=0.01,steps=300,save_steps=[0,300],rng)
        @test r.snapshots[0] == x
        @test all(v -> -π <= v < π,r.snapshots[300])
        @test abs(mean(cos.(r.snapshots[300]))-target) < 0.05
        if method !== :em
            @test 0 < r.acceptance_rate <= 1
        end
    end
end

@testset "Transport" begin
    r = last(transport_coefficients(free_potential(); beta=2.0, dt=0.02,
          n_paths=8000,steps=1000,save_every=500,rng=MersenneTwister(83)))
    @test r.rho == 0
    @test abs(r.D-0.5) < 0.03
    @test r.D_plus_rho == r.D
    r2 = transport_coefficients(cosine_potential(); dt=0.01,n_paths=8000,
          steps=1000,save_every=250,rng=MersenneTwister(11))
    @test length(r2) == 4
    @test r2[end].t == 10.0
    @test abs(r2[end].D-theoretical_coefficients(cosine_potential(),1.0).D) < 0.08
    @test abs(r2[end].D_plus_rho-1) < 0.12
end

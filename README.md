# Molecular Dynamics & Transport Coefficients

Numerical study of overdamped Langevin dynamics, equilibrium sampling and transport coefficients in one-dimensional periodic potentials.

**École des Ponts | Applied Mathematics | Julia**

## Overview

Motion in a periodic energy landscape is modeled by the overdamped Langevin equation:

$$
dq_t=-V'(q_t)\,dt+\sqrt{\frac{2}{\beta}}\,dW_t
$$

Its invariant probability density is the Gibbs distribution:

$$
\pi_\beta(q)=\frac{e^{-\beta V(q)}}{\int_{-\pi}^{\pi}e^{-\beta V(x)}\,dx}.
$$

Two energy landscapes are studied: a quartic double well, $V_1(q)=(q^2-1)^2$, and a cosine potential, $V_2(q)=(1-\cos q)/2$, periodically extended over $[-\pi,\pi)$.

## Numerical methods

| Method | Purpose |
|---|---|
| Euler–Maruyama | Discretization of the physical stochastic dynamics |
| Random-walk Metropolis–Hastings | Sampling the invariant distribution |
| Metropolis-adjusted Langevin algorithm (MALA) | Gradient-informed equilibrium sampling |
| Rejection sampling | Independent Gibbs-distributed initial conditions |

Euler–Maruyama and MALA use the Langevin proposal

$$
y=q-\Delta t\,V'(q)+\sqrt{2\Delta t/\beta}\,\xi,
\qquad \xi\sim\mathcal{N}(0,1).
$$

MALA applies a Hastings correction to this proposal, accounting for periodic boundary crossings. Random-walk Metropolis instead uses a symmetric Gaussian proposal.

![Convergence to equilibrium](assets/equilibrium.png)

![Stationarity of the Gibbs distribution](assets/stationarity.png)

## Transport coefficients

With $R(q)=-V'(q)$ and equilibrium initialization, the Green–Kubo and Einstein estimators are

$$
\rho(T)=\beta\int_0^T\mathbb{E}[R(q_t)R(q_0)]\,dt,
\qquad
D(T)=\frac{\mathbb{E}[(Q_T-Q_0)^2]}{2T},
$$

where $Q_t$ is the **unwrapped position**. Their long-time limits satisfy

$$
D+\rho=\frac{1}{\beta}.
$$

The reference diffusivity is computed using the one-dimensional Lifson–Jackson formula, with period $L=2\pi$:

$$
D=\frac{L^2}{\beta\left(\int_0^L e^{\beta V(x)}dx\right)\left(\int_0^L e^{-\beta V(x)}dx\right)}.
$$

![Transport coefficients and theoretical references](assets/transport.png)

![Comparison of Monte Carlo uncertainty](assets/uncertainty.png)

**Numerical results at $T=20$** ($\beta=1$, 30,000 independent trajectories):

| Potential | Einstein $D(T)$ | Green–Kubo $\rho(T)$ | Sum | Theoretical $D$ |
|---|---:|---:|---:|---:|
| Cosine | 0.8881 | 0.1170 | 1.0051 | 0.8842 |
| Quartic double well | 0.0413 | 1.0098 | 1.0511 | $7.54\times10^{-32}$ |

For the cosine potential, the estimated diffusivity is within 0.44% of the theoretical prediction. For the quartic potential, the finite-time estimate reflects predominantly bounded motion inside a period; it is not an accurate estimate of its extremely small asymptotic diffusivity.

The plotted intervals describe Monte Carlo uncertainty, not discretization or finite-time bias. Physical transport is estimated using Euler–Maruyama rather than Metropolis trajectories. The periodic quartic extension has a derivative discontinuity at the boundary and a high energy barrier, making asymptotic diffusion difficult to resolve by direct simulation.

## Reproduce the experiments

Julia 1.10 or later (standard library only):

```bash
julia --project=. test/runtests.jl
julia --project=. scripts/run_experiments.jl
```

The example uses a fixed random seed, $\beta=1$, a timestep of 0.005, 15,000 particles for equilibrium experiments and 30,000 trajectories for transport. The optional `full` argument uses the report's finer timestep (0.0001) and 100,000 trajectories; this is substantially more expensive.

The experiment script writes CSV files to `results/`. Regenerate the figures (optional, using Python and Matplotlib):

```bash
python -m pip install -r scripts/requirements.txt
python scripts/plot_results.py
```

## Repository structure

```text
src/          # Potentials, sampling algorithms and transport estimators
scripts/      # Reproducible experiments and figure generation
test/         # Numerical and statistical verification
assets/       # Experiment figures
Project.toml  # Julia project configuration
```

## Project background

Reconstructed implementation based on the 2024 group project *Introduction à la dynamique moléculaire : Calcul des coefficients de transport dans les systèmes de particules* by Romane Baril, Annis Boumahdi, Jules Evrols and Mathis Flouquet. The original source code is unavailable; figures and numerical results in this repository are from new simulations.

**References**

- G. Stoltz, *An Introduction to Computational Statistical Physics*.
- T. Lelièvre and G. Stoltz, *Partial differential equations and stochastic methods in molecular dynamics*.
- G. A. Pavliotis and A. Vogiannou, [Diffusive transport in periodic potentials: underdamped dynamics](https://www.ma.imperial.ac.uk/~pavl/pavl_vog.pdf), Eq. (5).

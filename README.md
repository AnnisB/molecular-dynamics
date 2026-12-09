# Molecular Dynamics & Transport Coefficients

Numerical study of stochastic particle dynamics, equilibrium distributions and transport coefficients in periodic potentials.

**École des Ponts | Applied Mathematics | Julia**

## Overview

This project investigates the numerical simulation of overdamped Langevin dynamics and the estimation of transport coefficients using Monte Carlo methods.

The particle dynamics are governed by the stochastic differential equation:

$$
dq_t=-V'(q_t)\,dt+\sqrt{\frac{2}{\beta}}\,dW_t
$$

The associated invariant Gibbs distribution is:

$$
\pi_\beta(q)=\frac{e^{-\beta V(q)}}{Z_\beta}
$$

Two periodic potentials are considered:

$$
V_1(q)=(q^2-1)^2
$$

$$
V_2(q)=\frac{1-\cos(q)}{2}
$$

## Numerical Methods

| Method | Objective |
|---|---|
| Euler-Maruyama | Numerical integration of stochastic dynamics |
| Metropolis-Hastings | Markov chain Monte Carlo sampling |
| MALA | Gradient-based Monte Carlo sampling |
| Rejection sampling | Independent sampling from the Gibbs distribution |

### Euler-Maruyama

The stochastic dynamics are discretized using:

$$
q_{n+1}=q_n-\Delta t V'(q_n)
+\sqrt{\frac{2\Delta t}{\beta}}\xi_n,
\qquad \xi_n\sim\mathcal{N}(0,1)
$$

| Simple potential | Double-well potential |
|:---:|:---:|
| ![](assets/euler_simple.png) | ![](assets/euler_double_well.png) |

### Metropolis-Adjusted Langevin Algorithm

MALA combines gradient-based Langevin proposals with a Metropolis-Hastings acceptance correction to preserve the target distribution.

<p align="center">
  <img src="assets/mala_convergence.png" width="85%" alt="MALA convergence"/>
</p>

### Stationarity of the Invariant Distribution

| Euler-Maruyama | MALA |
|:---:|:---:|
| ![](assets/euler_stationarity.png) | ![](assets/mala_stationarity.png) |

## Transport Coefficients

Transport coefficients are estimated from independent particle trajectories initialized at equilibrium.

### Green-Kubo and Einstein Formulas

The Green-Kubo estimator is based on the force autocorrelation function:

$$
\rho(T)=\beta\int_0^T
\mathbb{E}[R(q_t)R(q_0)]\,dt
$$

where $R(q)=-V'(q)$.

The Einstein estimator uses the mean squared unwrapped displacement:

$$
D(T)=\frac{\mathbb{E}[(Q_T-Q_0)^2]}{2T}
$$

| Green-Kubo coefficient | Einstein diffusion coefficient |
|:---:|:---:|
| ![](assets/green_kubo.png) | ![](assets/einstein_diffusion.png) |

### Theoretical Validation

The asymptotic coefficients satisfy the complementary identity:

$$
D+\rho=\frac{1}{\beta}
$$

The theoretical diffusion coefficient is obtained using the Lifson-Jackson formula:

$$
D=\frac{L^2}{
\beta
\left(\int_0^L e^{\beta V(x)}dx\right)
\left(\int_0^L e^{-\beta V(x)}dx\right)}
$$

### Reproduced Numerical Results

Results from 30,000 independent trajectories at $T=20$ and $\beta=1$:

| Potential | Einstein | Green-Kubo | Sum | Theoretical diffusion |
|---|---:|---:|---:|---:|
| Cosine | 0.8881 | 0.1170 | 1.0051 | 0.8842 |
| Double well | 0.0413 | 1.0098 | 1.0511 | $\approx 0$ |

The estimated diffusion coefficient for the cosine potential differs from the theoretical prediction by only **0.44%**.

For the double-well potential, the high periodic energy barrier makes asymptotic diffusion difficult to estimate over finite simulation times.

### Statistical Precision

<p align="center">
  <img src="assets/variance_comparison.png" width="85%" alt="Comparison of estimator variability"/>
</p>

The experiments highlight the growing statistical uncertainty of the Green-Kubo estimator compared with the Einstein estimator.

## Repository Structure

    molecular-dynamics/
    ├── src/           # Potentials and numerical methods
    ├── scripts/       # Simulations and visualization
    ├── test/          # Numerical and statistical tests
    ├── assets/        # Scientific figures
    ├── Project.toml
    └── README.md

## Reproducibility

Requires Julia 1.10 or later.

Run the numerical tests:

    julia --project=. test/runtests.jl

Run the simulations:

    julia --project=. scripts/run_experiments.jl

Generate updated figures:

    python -m pip install -r scripts/requirements.txt
    python scripts/plot_results.py

## Project Background

Academic group project conducted at École des Ponts in 2024.

**Contributors:** Romane Baril, Annis Boumahdi, Jules Evrols and Mathis Flouquet.

The original report figures are presented alongside numerical results from a reconstructed implementation.

## References

- G. Stoltz, *An Introduction to Computational Statistical Physics*.
- T. Lelièvre and G. Stoltz, *Partial Differential Equations and Stochastic Methods in Molecular Dynamics*.
- G. A. Pavliotis and A. Vogiannou, *Diffusive Transport in Periodic Potentials: Underdamped Dynamics*.

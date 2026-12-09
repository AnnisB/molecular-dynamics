# Molecular Dynamics & Transport Coefficients

Numerical simulation of stochastic particle dynamics, equilibrium distributions and transport coefficients in periodic potentials.

**École des Ponts | Applied Mathematics | Scientific Computing | Julia**

## Overview

This project explores stochastic dynamics and Monte Carlo methods for estimating transport coefficients in particle systems.

The overdamped Langevin dynamics are governed by:

$$
dq_t=-V'(q_t)\,dt+\sqrt{\frac{2}{\beta}}\,dW_t
$$

The associated invariant Gibbs distribution is:

$$
\pi_\beta(q)=\frac{e^{-\beta V(q)}}{Z_\beta}
$$

Two potentials, periodically extended over $[-\pi,\pi)$, are investigated:

| Quartic double-well potential | Cosine potential |
|:---:|:---:|
| $V_1(q)=(q^2-1)^2$ | $V_2(q)=\frac{1-\cos(q)}{2}$ |

## Numerical Methods

| Method | Objective |
|---|---|
| Euler-Maruyama | Numerical integration of stochastic dynamics |
| Metropolis-Hastings | Markov chain Monte Carlo sampling |
| MALA | Gradient-informed equilibrium sampling |
| Rejection sampling | Independent sampling from the Gibbs distribution |

### Euler-Maruyama

The stochastic differential equation is discretized as:

$$
q_{n+1}=q_n-\Delta t V'(q_n)
+\sqrt{\frac{2\Delta t}{\beta}}\xi_n,
\qquad \xi_n\sim\mathcal{N}(0,1)
$$

| Cosine potential | Double-well potential |
|:---:|:---:|
| ![](assets/euler_simple.png) | ![](assets/euler_double_well.png) |

*Convergence from a uniform initial distribution towards the invariant Gibbs distribution.*

### Metropolis-Adjusted Langevin Algorithm (MALA)

MALA combines gradient-based Langevin proposals with a Metropolis-Hastings acceptance correction to preserve the target distribution.

<p align="center">
  <img src="assets/mala_convergence.png" width="85%" alt="MALA convergence"/>
</p>

<p align="center">
  <i>Evolution of the particle distribution from uniform initialization at successive iteration counts.</i>
</p>

### Stationarity of the Invariant Distribution

| Euler-Maruyama | MALA |
|:---:|:---:|
| ![](assets/euler_stationarity.png) | ![](assets/mala_stationarity.png) |

*Evolution from Gibbs-distributed initial conditions to assess numerical preservation of the invariant distribution.*

## Transport Coefficients

Transport coefficients are estimated through Monte Carlo simulations of independent Langevin trajectories initialized at equilibrium.

### Green-Kubo Formula

The transport coefficient is estimated through the force autocorrelation function:

$$
\rho(T)=\beta\int_0^T
\mathbb{E}[R(q_t)R(q_0)]\,dt
$$

where $R(q)=-V'(q)$.

<p align="center">
  <img src="assets/green_kubo.png" width="95%" alt="Green-Kubo transport coefficient"/>
</p>

<p align="center">
  <i>Evolution of the Green-Kubo estimator for the double-well potential (left) and cosine potential (right).</i>
</p>

### Einstein Formula

The diffusion coefficient is estimated using the mean squared unwrapped displacement:

$$
D(T)=\frac{\mathbb{E}[(Q_T-Q_0)^2]}{2T}
$$

<p align="center">
  <img src="assets/einstein_diffusion.png" width="95%" alt="Einstein diffusion coefficient"/>
</p>

<p align="center">
  <i>Evolution of the Einstein estimator for the double-well potential (left) and cosine potential (right).</i>
</p>

### Theoretical Validation

The asymptotic transport coefficients satisfy:

$$
D+\rho=\frac{1}{\beta}
$$

The reference diffusion coefficient for a periodic potential of period $L$ is computed using the Lifson-Jackson formula:

$$
D=\frac{L^2}{
\beta
\left(\int_0^L e^{\beta V(x)}dx\right)
\left(\int_0^L e^{-\beta V(x)}dx\right)}
$$

### Reproduced Numerical Results

New simulations using 30,000 independent trajectories,
$\beta=1$, $\Delta t=0.005$ and $T=20$:

| Potential | Einstein | Green-Kubo | Sum | Theoretical diffusion |
|---|---:|---:|---:|---:|
| Cosine | 0.8881 | 0.1170 | 1.0051 | 0.8842 |
| Double well | 0.0413 | 1.0098 | 1.0511 | $\approx 0$ |

For the cosine potential, the estimated diffusion coefficient differs from the theoretical prediction by only **0.44%**.

For the double-well potential, the high periodic energy barrier makes asymptotic diffusion difficult to resolve over finite simulation times.

### Statistical Precision

<p align="center">
  <img src="assets/variance_comparison.png" width="85%" alt="Comparison of estimator variability"/>
</p>

<p align="center">
  <i>Comparison of the statistical variability of the Green-Kubo and Einstein estimators over time.</i>
</p>

The experiments highlight the increasing statistical uncertainty of the Green-Kubo estimator compared with the Einstein estimator.

## Repository Structure

```text
molecular-dynamics/
├── src/           # Potentials and numerical methods
├── scripts/       # Simulations and visualization
├── test/          # Numerical and statistical tests
├── assets/        # Scientific figures
├── Project.toml
└── README.md
```

## Reproducibility

Requires Julia 1.10 or later.

Run the numerical tests:

```bash
julia --project=. test/runtests.jl
```

Run the simulations:

```bash
julia --project=. scripts/run_experiments.jl
```

Generate the numerical figures:

```bash
python -m pip install -r scripts/requirements.txt
python scripts/plot_results.py
```

## Project Background

Academic group project conducted at École des Ponts in 2024.

**Contributors:** Romane Baril, Annis Boumahdi, Jules Evrols and Mathis Flouquet.

The figures presented in the methodology and statistical analysis sections originate from the original project report. The source code and reproduced numerical results are based on a subsequent reconstruction of the numerical experiments.

## References

- G. Stoltz, *An Introduction to Computational Statistical Physics*.
- T. Lelièvre and G. Stoltz, *Partial Differential Equations and Stochastic Methods in Molecular Dynamics*.
- G. A. Pavliotis and A. Vogiannou, *Diffusive Transport in Periodic Potentials: Underdamped Dynamics*.

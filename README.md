# Radial Schrödinger Equation Solver & Atomic Orbital Simulation

A numerical simulation implemented in **GNU Octave / MATLAB** that solves the 1D time-independent radial Schrödinger equation using the **Finite Difference Method (FDM)** and visualizes 2D cross-sections of atomic orbital probability densities ($|\psi|^2$).

## Overview

This project discretizes the radial Hamiltonian operator on a uniform spatial grid to transform the differential eigenvalue problem into a matrix diagonalization problem. Based on a user-defined atomic number ($Z$), the script automatically determines the valence electron's quantum numbers ($n, l$), computes the corresponding radial eigenfunction, and renders the 2D probability distribution.

## Mathematical & Numerical Formulation

In atomic units ($\hbar = m_e = e = 1$), the radial Schrödinger equation for the reduced radial wave function $u(r) = r R(r)$ is given by:

$$-\frac{1}{2} \frac{d^2 u(r)}{dr^2} + V_{\text{eff}}(r) u(r) = E u(r)$$

where the effective potential $V_{\text{eff}}(r)$ combines the Coulomb attraction and the centrifugal barrier:

$$V_{\text{eff}}(r) = -\frac{Z}{r} + \frac{l(l+1)}{2r^2}$$

### Discretization (Finite Difference Method)
Using a second-order central finite difference approximation on a grid of $N$ points with step size $\Delta r$, the kinetic energy operator $\hat{T}$ is represented as a tridiagonal matrix:

$$T_{i,j} = -\frac{1}{2 \Delta r^2} \begin{cases} -2 & \text{if } i = j \\ 1 & \text{if } |i - j| = 1 \\ 0 & \text{otherwise} \end{cases}$$

The resulting sparse/tridiagonal Hamiltonian matrix $H = T + \text{diag}(V_{\text{eff}})$ is diagonalized via `eig(H)` to extract the energy eigenvalues and normalized radial eigenstates.

## Features

- **Automated Electron Configuration:** Assigns the active valence orbital (`1s`, `2s`, `2p`, `3s`) dynamically based on the input atomic number $Z$.
- **Numerical Normalization:** Normalizes the extracted eigenfunctions using trapezoidal numerical integration (`trapz`).
- **2D Orbital Projection:** Combines the interpolated radial wave function with angular harmonics ($\cos\theta$ for $l=1$ $p$-orbitals) to plot the 2D spatial probability density $|\psi(r, \theta)|^2$.

## Sample Outputs

| $Z = 1$ ($1s$ Orbital) | $Z = 3$ ($2s$ Orbital) | $Z = 5$ ($2p$ Orbital) |
| :---: | :---: | :---: |
| ![1s Orbital](images/orbital_1s.png) | ![2s Orbital](images/orbital_2s.png) | ![2p Orbital](images/orbital_2p.png) |

## Physical Assumptions & Limitations

- **Hydrogenic Approximation:** For multi-electron atoms ($Z > 1$), this model solves the single-particle Schrödinger equation with bare nuclear charge $Z$, neglecting electron-electron repulsion and screening effects (e.g., Hartree-Fock self-consistent fields).
- **Boundary Conditions:** Dirichlet boundary conditions ($u(0) = u(r_{\max}) = 0$) are enforced by truncating the grid at $r_{\max} = 30\text{ a.u.}$

## Usage

1. Clone the repository:
   ```bash
   git clone [https://github.com/TofigHaydarov/radial-schrodinger-solver.git](https://github.com/TofigHaydarov/radial-schrodinger-solver.git)
   cd radial-schrodinger-solver

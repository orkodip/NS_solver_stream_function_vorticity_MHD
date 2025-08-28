# NS_solver_stream_function_vorticity_MHD
This repository contain the codes (written in C++) for stream function vorticity formulation with pseudo-transient relaxation for computation of incompressible single phase flow and conjugate heat transfer in two-dimensional Cartesian coordinates. The energy equation is coupled with the momentum equation (mixed convection phenomenon). Finite Difference Method is used to discretize the governing equations.

The code is designed to solve the magneto-hydrodynamic mixed convection in a lid driven cavity sustained by conjugate heat transfer.

# Reference
Mookherjee, O. and Pramanik, S., 2019. Integrated Fluxes in Magneto-Hydrodynamic Mixed Convection in a Cavity Sustained by Conjugate Heat Transfer. Journal of Heat Transfer, 141(11), p.112501.

# Software requirements
This solver needs:

- gcc

# How to install the required packages (on a Linux system)

To install gcc (compiler for C++ code)

```bash
sudo apt install build-essential
```

# How to compile and run the code

To compile the code

```bash
g++ conj.cpp -o output
```
To run this code

```bash
./output
```

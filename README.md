# Fast polynomial filtering using orthogonal polynomials

Reference implementation of the algorithms described in:

Andrea Gallo Rosso,
"Fast and accurate noise removal by curve fitting using orthogonal polynomials"

## Description

This repository contains a reference C++ implementation of the algorithms
presented in the paper:

Andrea Gallo Rosso,
_Fast and accurate noise removal by curve fitting using orthogonal polynomials_.

The code implements a fast and numerically stable method for performing
local polynomial regression using **discrete orthogonal (Chebyshev) polynomials**.

The implementation computes the matrices used to perform:

- polynomial smoothing
- polynomial differentiation

> **Important**
> The implementation assumes equally spaced input samples, as required
> by the formulation of the discrete orthogonal polynomials.

In the notation of the paper, these correspond to the matrices:

- **Aₙ** – the polynomial fitting matrix of degree n
- **Bₙ** – the corresponding differentiation matrix

These matrices allow the filtered signal and its derivative to be obtained
via matrix–vector multiplication.

## Code structure

The main components of the code are:

### High-level interface

- `getFittedFi`  
  Computes the filtered (smoothed) data by applying the polynomial
  fitting procedure described in the paper. This corresponds to the
  action of the matrix **Aₙ** on the input data.

- `getFittedFiDiff`  
  Computes the derivative of the fitted data using the corresponding
  differentiation matrix **Bₙ**.

These functions provide the main entry points for using the algorithm.

> **Note**
> The polynomial degree n in **Bₙ** refers to the degree of the
> fitting matrix it is derived from. For example, **B₄** corresponds
> to the derivative of a polynomial fit of degree 3.

### Core algorithms

- `fillAil_Alg1`  
  Implements **Algorithm 1** from the paper. Computes the fitting
  matrix using a recursive row-wise approach.

- `fillAil_Alg2`  
  Implements **Algorithm 2**, an optimized version that uses a buffer
  to reuse intermediate results and improve performance.

### Low-level routines

- `get_Aj_il`  
  Computes individual contributions \( A^j\_{i\ell} \) using the
  recursive relation in equation (52), while accounting for symmetry.

- `get_next_column`  
  Core routine implementing the column-wise recursion of the
  orthogonal polynomials.

- `get_Bj_il`  
  Analogous to `get_Aj_il`, used for constructing the derivative
  matrix.

- `sum_over_Aj_Kahan` (and related functions)  
  Performs numerically stable summation using the Kahan algorithm
  to reduce floating-point errors in the accumulation over the
  polynomial degree.

---

The implementation closely follows the notation and algorithms
presented in Section III of the associated paper.

## Usage

The main entry points are:

- `getFittedFi` for smoothing
- `getFittedFiDiff` for differentiation

These functions take a vector of input samples and return the
filtered signal (or its derivative).

### Example / demonstration

- `run_example`  
  Provides a minimal self-contained example. It generates a simple equally
  spaced dataset, applies the polynomial fitting and differentiation procedures,
  and prints the input signal together with the fitted values and their derivative.

    This function illustrates the typical workflow:
    construction of the fitting matrices, application to input data, and
    retrieval of the smoothed signal and its derivative.

## About

This code is provided as a reference implementation of the algorithms
described in the associated publication, with a focus on numerical
stability and clarity rather than a full software library.

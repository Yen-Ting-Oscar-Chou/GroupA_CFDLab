#pragma once

#include <complex>
#include <fftw3.h>
#include <utility>

#include "Boundary.hpp"
#include "Fields.hpp"
#include "Grid.hpp"

/**
 * @brief Abstract class for pressure Poisson equation solver
 *
 */
class PressureSolver {
  public:
    PressureSolver() = default;
    virtual ~PressureSolver() = default;

    /**
     * @brief Solve the pressure equation on given field, grid and boundary
     *
     * @param[in] field to be used
     * @param[in] grid to be used
     * @param[in] boundary to be used
     */
    virtual bool solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) = 0;
};

/**
 * @brief Successive Over-Relaxation algorithm for solution of pressure Poisson
 * equation
 */
class SOR : public PressureSolver {
  public:
    SOR() = default;

    /**
     * @brief Constructor of SOR solver
     *
     * @param[in] relaxation factor
     */
    SOR(double omega, int max_iter, double tolerance);

    virtual ~SOR() = default;

    /**
     * @brief Solve the pressure equation on given field, grid and boundary
     *
     * @param[in] field to be used
     * @param[in] grid to be used
     * @param[in] boundary to be used
     */
    virtual bool solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries);

  private:
    double _omega;
    /// Maximum number of iterations for the solver
    int _max_iter;
    /// Solver convergence tolerance
    double _tolerance;
};

/**
 * @brief Conjugate Gradient algorithm for solution of pressure Poisson
 * equation
 */
class CG : public PressureSolver {
  public:
    CG() = delete;

    /**
     * @brief Constructor of CG solver
     *
     * @param[in]
     */
    CG(const Grid &grid, int max_iter, double tolerance);

    virtual ~CG() = default;

    /**
     * @brief Solve the pressure equation on given field, grid and boundary
     *
     * @param[in] field to be used
     * @param[in] grid to be used
     * @param[in] boundary to be used
     */
    virtual bool solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries);

  private:
    /// Maximum number of iterations for the solver
    int _max_iter;
    /// Solver convergence tolerance
    double _tolerance;

    /// Vectors necessary for CG
    Matrix<double> _r, _r_old, _d, _z;
};

/**
 * @brief Conjugate Gradient algorithm for solution of pressure Poisson
 * equation
 */
class FFT : public PressureSolver {
  public:
    FFT() = delete;

    FFT(Grid &grid);

    virtual ~FFT();

    /**
     * @brief Solve the pressure equation on given field, grid and boundary
     *
     * @param[in] field to be used
     * @param[in] grid to be used
     * @param[in] boundary to be used
     */
    virtual bool solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries);

  private:
    Matrix<double> _fft_x;
    Matrix<std::complex<double>> _fft_k;
    fftw_plan _plan_forward;
    fftw_plan _plan_backward;
};

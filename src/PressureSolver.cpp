#include <cmath>
#include <math.h>

#include "Communication.hpp"
#include "PressureSolver.hpp"

SOR::SOR(double omega, int max_iter, double tolerance) : _omega(omega), _max_iter(max_iter), _tolerance(tolerance) {}

bool SOR::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    double n_cells_loc = grid.fluid_cells().size();
    double n_cells = Communication::reduce_sum(std::array{n_cells_loc})[0];
    double dx = grid.dx();
    double dy = grid.dy();

    double coeff = _omega / (2.0 * (1.0 / (dx * dx) + 1.0 / (dy * dy))); // = _omega * h^2 / 4.0, if dx == dy == h

    double res = 0.0;
    for (int n = 0; n < _max_iter; n++) {
        // Apply pressure boundary conditions
        for (auto &boundary : boundaries) {
            boundary->applyPressure(field);
        }

        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();

            field.p(i, j) = (1.0 - _omega) * field.p(i, j) +
                            coeff * (Discretization::sor_helper(field.p_matrix(), i, j) - field.rs(i, j));
        }

        Communication::communicate(grid, field.p_matrix());

        double rloc = 0.0;
        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();
            double val = Discretization::laplacian(field.p_matrix(), i, j) - field.rs(i, j);
            rloc += (val * val);
        }

        auto res_glob = Communication::reduce_sum(std::array{rloc})[0];
        res = std::sqrt(res_glob / n_cells);

        // Stop if desired tolerance reached
        if (res < _tolerance) break;
    }

    return res < _tolerance;
}

CG::CG(const Grid &grid, int max_iter, double tolerance) : _max_iter(max_iter), _tolerance(tolerance) {
    // TODO: Remove 2, change indexing
    _r = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _r_old = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _d = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _z = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
}

bool CG::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    // for now: x0 = 0
    double n_cells_loc = grid.fluid_cells().size();
    double n_cells = Communication::reduce_sum(std::array{n_cells_loc})[0];
    double res = 0.;
    double alpha = 0.;
    double beta = 0.;

    // Apply pressure boundary conditions
    for (auto &boundary : boundaries) {
        boundary->applyPressure(field);
    }

    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        // r_0 = b - A * x_0
        _r_old(i, j) = field.rs(i, j) - Discretization::laplacian(field.p_matrix(), i, j);
        // d_0 = r_0
        _d(i, j) = _r_old(i, j);
    }

    for (int n = 0; n < _max_iter; n++) {
        Communication::communicate(grid, _d);

        double alpha_num = 0.;
        double alpha_den = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // z_k = A * d_k
            _z(i, j) = Discretization::laplacian(_d, i, j);
            // alpha = r_k^2 / (d_k * z_k)
            alpha_num += _r_old(i, j) * _r_old(i, j);
            alpha_den += _d(i, j) * _z(i, j);
        }
        auto alpha_vals = Communication::reduce_sum(std::array{alpha_num, alpha_den});
        alpha_num = alpha_vals.at(0);
        alpha_den = alpha_vals.at(1);
        alpha = alpha_num / alpha_den;

        double res_sq_loc = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // x_(k+1) = x_k + alpha * d_k
            field.p(i, j) += alpha * _d(i, j);
            // r_(k+1) = r_k - alpha * z_k
            _r(i, j) = _r_old(i, j) - alpha * _z(i, j);
            res_sq_loc += _r(i, j) * _r(i, j);
        }
        double res_glob = Communication::reduce_sum(std::array{res_sq_loc})[0];
        res = std::sqrt(res_glob / n_cells);

        if (res < _tolerance) break;

        double beta_num = 0.;
        double beta_den = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // beta = r_(k+1)^2 / r_k^2
            beta_num += _r(i, j) * _r(i, j);
            beta_den += _r_old(i, j) * _r_old(i, j);
        }
        auto beta_vals = Communication::reduce_sum(std::array{beta_num, beta_den});
        beta_num = beta_vals.at(0);
        beta_den = beta_vals.at(1);
        beta = beta_num / beta_den;

        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // d_(k+1) = r_(k+1) + beta * d_k
            _d(i, j) = _r(i, j) + beta * _d(i, j);
        }

        _r_old = _r;
    }

    Communication::communicate(grid, field.p_matrix());

    return res < _tolerance;
}

FFT::FFT(Grid &grid) {
    _fft_x = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _fft_k = Matrix<std::complex<double>>(grid.size_x() + 2, grid.size_y() + 2);
    _plan_forward = fftw_plan_dft_r2c_2d(grid.size_x() + 2, grid.size_y() + 2, _fft_x.data(),
                                         reinterpret_cast<fftw_complex *>(_fft_k.data()), FFTW_MEASURE);
    _plan_backward = fftw_plan_dft_c2r_2d(grid.size_x() + 2, grid.size_y() + 2,
                                          reinterpret_cast<fftw_complex *>(_fft_k.data()), _fft_x.data(), FFTW_MEASURE);
}

FFT::~FFT() {
    fftw_destroy_plan(_plan_forward);
    fftw_destroy_plan(_plan_backward);
}

bool FFT::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    _fft_x = field.rs_matrix();

    fftw_execute(_plan_forward);

    auto Lx = grid.dx() * (grid.size_x() + 2);
    auto Ly = grid.dy() * (grid.size_y() + 2);

    for (int j = 0; j < grid.size_y() + 2; j++) {
        for (int i = 0; i < grid.size_x() + 2; i++) {
            double kx = i;
            if (i >= (grid.size_x() + 2) / 2) kx = i - (grid.size_x() + 2);
            kx /= grid.size_x() + 2;

            double ky = j;
            if (j >= (grid.size_y() + 2) / 2) ky = j - (grid.size_y() + 2);
            ky /= grid.size_y() + 2;

            double n1 = 2 * (std::cos(2. * M_PI * kx / Lx) - 1) / (grid.dx() * grid.dx());
            double n2 = 2 * (std::cos(2. * M_PI * ky / Ly) - 1) / (grid.dy() * grid.dy());
            _fft_k(i, j) /= n1 + n2;
        }
    }
    _fft_k(0, 0) = 0;

    for (int i = 0; i < grid.size_x() + 1; i++) {
        println("i = ", i, ": ", _fft_k(i, 0));
    }

    fftw_execute(_plan_backward);

    for (int j = 0; j < grid.size_y() + 2; j++) {
        for (int i = 0; i < grid.size_x() + 2; i++) {
            field.p(i, j) = _fft_x(i, j) / (4 * (grid.size_x() + 2) * (grid.size_y() + 2));
        }
    }

    for (auto &boundary : boundaries) {
        boundary->applyPressure(field);
    }

    double rloc = 0.0;
    for (auto currentCell : grid.fluid_cells()) {
        int i = currentCell->i();
        int j = currentCell->j();
        double val = Discretization::laplacian(_fft_x, i, j) - field.rs(i, j);
        rloc += (val * val);
    }

    double res = std::sqrt(rloc / grid.fluid_cells().size());
    println("res: ", res);

    return true;
}

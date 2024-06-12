#include <cmath>

#include "Communication.hpp"
#include "PressureSolver.hpp"

SOR::SOR(double omega, int max_iter, double tolerance) : _omega(omega), _max_iter(max_iter), _tolerance(tolerance) {}

bool SOR::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    double dx = grid.dx();
    double dy = grid.dy();

    double coeff = _omega / (2.0 * (1.0 / (dx * dx) + 1.0 / (dy * dy))); // = _omega * h^2 / 4.0, if dx == dy == h

    double res = 0.0;
    for (int n = 0; n < _max_iter; n++) {
        // Apply pressure boundary conditions
        for (auto &boundary : boundaries) {
            boundary->applyPressure(field);
        }

        Communication::communicate(grid, field.p_matrix());

        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();

            field.p(i, j) = (1.0 - _omega) * field.p(i, j) +
                            coeff * (Discretization::sor_helper(field.p_matrix(), i, j) - field.rs(i, j));
        }

        double rloc = 0.0;
        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();
            double val = Discretization::laplacian(field.p_matrix(), i, j) - field.rs(i, j);
            rloc += (val * val);
        }

        double n_cells_loc = grid.fluid_cells().size();
        auto res_vals_glob = Communication::reduce_sum(std::array{rloc, n_cells_loc});
        res = std::sqrt(res_vals_glob.at(0) / res_vals_glob.at(1));

        // Stop if desired tolerance reached
        if (res < _tolerance) break;
    }

    Communication::communicate(grid, field.p_matrix());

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
    int n_cells = grid.fluid_cells().size();
    double res_sq = 0.;
    double alpha = 0.;
    double beta = 0.;

    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        // r_0 = b - A * x_0
        _r_old(i, j) = field.rs(i, j) - Discretization::laplacian(field.p_matrix(), i, j);
        // d_0 = r_0
        _d(i, j) = _r_old(i, j);
    }

    for (int n = 0; n < _max_iter; n++) {
        // Apply pressure boundary conditions
        for (auto &boundary : boundaries) {
            boundary->applyPressure(field);
        }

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
        alpha = alpha_num / alpha_den;

        res_sq = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // x_(k+1) = x_k + alpha * d_k
            field.p(i, j) += alpha * _d(i, j);
            // r_(k+1) = r_k - alpha * z_k
            _r(i, j) = _r_old(i, j) - alpha * _z(i, j);
            res_sq += _r(i, j) * _r(i, j);
        }
        res_sq /= n_cells;

        if (res_sq < _tolerance * _tolerance) break;

        double beta_num = 0.;
        double beta_den = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // beta = r_(k+1)^2 / r_k^2
            beta_num += _r(i, j) * _r(i, j);
            beta_den += _r_old(i, j) * _r_old(i, j);
        }
        beta = beta_num / beta_den;

        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // d_(k+1) = r_(k+1) + beta * d_k
            _d(i, j) = _r(i, j) + beta * _d(i, j);
        }

        _r_old = _r;
    }

    return res_sq < _tolerance * _tolerance;
}

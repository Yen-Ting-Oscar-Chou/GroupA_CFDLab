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

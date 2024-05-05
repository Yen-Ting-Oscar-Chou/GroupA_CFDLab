
#include <algorithm>
#include <cmath>

#include "Communication.hpp"
#include "Fields.hpp"

Fields::Fields(
    double nu, double alpha, double beta,
    double dt, double tau, int imax, int jmax, bool energy_eq,
    double UI, double VI, double PI, double TI
)
    : _nu(nu), _alpha(alpha), _beta(beta), _dt(dt), _tau(tau), _energy_eq(energy_eq) {
    _U = Matrix<double>(imax + 2, jmax + 2, UI);
    _V = Matrix<double>(imax + 2, jmax + 2, VI);
    _P = Matrix<double>(imax + 2, jmax + 2, PI);
    _T = Matrix<double>(imax + 2, jmax + 2, TI);

    _F = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _G = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _RS = Matrix<double>(imax + 2, jmax + 2, 0.0);
}

void Fields::calculate_fluxes(Grid &grid) {
    for (int i = 1; i <= grid.size_x(); i++) {
        for (int j = 1; j <= grid.size_y(); j++) {
            // F
            auto convective_f = Discretization::convection_u(_U, _V, i, j);
            auto diffusive_f = _nu * Discretization::laplacian(_U, i, j);
            _F(i,j) = _U(i,j) + _dt * (diffusive_f + convective_f + _gx);

            // G
            auto convective_g = Discretization::convection_v(_U, _V, i, j);
            auto diffusive_g = _nu * Discretization::laplacian(_V, i, j);
            _G(i,j) = _V(i,j) + _dt * (diffusive_g + convective_g + _gy);
        }
    }
}

void Fields::calculate_rs(Grid &grid) {
    for (int i = 1; i <= grid.size_x(); i++) {
        for (int j = 1; j <= grid.size_y(); j++) {
            _RS(i,j) = ((_F(i,j) - _F(i-1,j)) / grid.dx() + (_G(i,j) - _G(i,j-1)) / grid.dy()) / _dt;
        }
    }
}

void Fields::calculate_velocities(Grid &grid) {
    for (int i = 1; i <= grid.size_x(); i++) {
        for (int j = 1; j <= grid.size_y(); j++) {
            _U(i,j) = _F(i,j) - _dt / grid.dx() * (_P(i+1,j) - _P(i,j));
            _V(i,j) = _G(i,j) - _dt / grid.dy() * (_P(i,j+1) - _P(i,j));
        }
    }
}

double Fields::calculate_dt(Grid &grid) {
    double umax = 0.;
    double vmax = 0.;

        for (auto cell: grid.fluid_cells()) {
            if (std::abs(u(cell->i(), cell->j())) > umax) {
                umax = std::abs(u(cell->i(), cell->j()));
            }
            if (std::abs(v(cell->i(), cell->j())) > vmax) {
                vmax = std::abs(v(cell->i(), cell->j()));
            }
        }

    auto dt1 = 1 / (2 * _nu * (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    auto dt2 = grid.dx() / umax;
    auto dt3 = grid.dy() / vmax;

    _dt = _tau * std::min({dt1, dt2, dt3});
    return _dt;
}

double &Fields::p(int i, int j) { return _P(i, j); }
double &Fields::u(int i, int j) { return _U(i, j); }
double &Fields::v(int i, int j) { return _V(i, j); }
double &Fields::f(int i, int j) { return _F(i, j); }
double &Fields::g(int i, int j) { return _G(i, j); }
double &Fields::rs(int i, int j) { return _RS(i, j); }

Matrix<double> &Fields::p_matrix() { return _P; }

double Fields::dt() const { return _dt; }

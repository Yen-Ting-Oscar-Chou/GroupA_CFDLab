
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
    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        // F
        auto convective_f = Discretization::convection_u(_U, _V, i, j);
        auto diffusive_f = _nu * Discretization::laplacian(_U, i, j);
        _F(i, j) = _U(i, j) + _dt * (diffusive_f + convective_f + _gx);

        // G
        auto convective_g = Discretization::convection_v(_U, _V, i, j);
        auto diffusive_g = _nu * Discretization::laplacian(_V, i, j);
        _G(i, j) = _V(i, j) + _dt * (diffusive_g + convective_g + _gy);
    }
}

void Fields::calculate_rs(Grid &grid) {
    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        _RS(i, j) = ((_F(i, j) - _F(i - 1, j)) / grid.dx() + (_G(i, j) - _G(i, j - 1)) / grid.dy()) / _dt;
    }
}

void Fields::calculate_velocities(Grid &grid) {
    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        _U(i, j) = _F(i, j) - _dt / grid.dx() * (_P(i + 1, j) - _P(i, j));
        _V(i, j) = _G(i, j) - _dt / grid.dy() * (_P(i, j + 1) - _P(i, j));
    }
}

double Fields::calculate_dt(Grid &grid) {
    double umax = 0.;
    double vmax = 0.;

    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        if (std::abs(u(i, j)) > umax) {
            umax = std::abs(u(i, j));
        }
        if (std::abs(v(i, j)) > vmax) {
            vmax = std::abs(v(i, j));
        }
    }

    // Time stepping constraints
    // convection
    auto dt_conv = 1 / (2 * _nu * (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    // maximum u
    auto dt_umax = grid.dx() / umax;
    // maximum v
    auto dt_vmax = grid.dy() / vmax;
    // energy transport
    double dt_temp = INFINITY;
    if (_energy_eq) {
        dt_temp = 1 / (2 * _alpha * (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    }

    _dt = _tau * std::min({dt_conv, dt_umax, dt_vmax, dt_temp});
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


#include "Fields.hpp"
#include "Communication.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

Fields::Fields(double nu, double alpha, double beta, double gx, double gy, double dt, double tau, int imax, int jmax,
               bool energy_eq, double UI, double VI, double PI, double TI)
    : _nu(nu), _alpha(alpha), _beta(beta), _gx(gx), _gy(gy), _dt(dt), _tau(tau), _energy_eq(energy_eq) {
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
        _F(i, j) = _U(i, j) + _dt * (diffusive_f + convective_f);
        if (_energy_eq) {
            _F(i, j) -= _beta * _dt / 2 * (_T(i, j) + _T(i + 1, j)) * _gx;
        } else {
            _F(i, j) += _dt * _gx;
        }

        // G
        auto convective_g = Discretization::convection_v(_U, _V, i, j);
        auto diffusive_g = _nu * Discretization::laplacian(_V, i, j);
        _G(i, j) = _V(i, j) + _dt * (diffusive_g + convective_g);
        if (_energy_eq) {
            _G(i, j) -= _beta * _dt / 2 * (_T(i, j) + _T(i, j + 1)) * _gy;
        } else {
            _G(i, j) += _dt * _gy;
        }
    }

    Communication::communicate(grid, _F);
    Communication::communicate(grid, _G);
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

        if (std::isnan(_U(i, j))) {
            MPI_Finalize();
            throw std::runtime_error("encountered NaN");
        }
        if (std::isnan(_V(i, j))) {
            MPI_Finalize();
            throw std::runtime_error("encountered NaN");
        }
    }

    Communication::communicate(grid, _U);
    Communication::communicate(grid, _V);
}

void Fields::calculate_temperatures(Grid &grid) {
    auto T_old = _T;

    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        auto convection_Tx = Discretization::convection_Tx(_U, T_old, i, j);
        auto convection_Ty = Discretization::convection_Ty(_V, T_old, i, j);
        auto diffusion = _alpha * Discretization::laplacian(T_old, i, j);

        _T(i, j) = T_old(i, j) + _dt * (convection_Tx + convection_Ty + diffusion);
    }

    Communication::communicate(grid, _T);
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

    auto one_over_vmax = Communication::reduce_min(std::array{1. / umax, 1. / vmax});

    // Time stepping constraints
    // convection
    auto dt_conv = 1 / (2 * _nu * (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    // maximum u
    auto dt_umax = grid.dx() * one_over_vmax.at(0);
    // maximum v
    auto dt_vmax = grid.dy() * one_over_vmax.at(1);

    double dt = std::min({dt_conv, dt_umax, dt_vmax});
    if (_energy_eq) {
        // energy transport
        double dt_temp = 1 / (2 * _alpha * (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
        dt = std::min({dt, dt_temp});
    }

    _dt = _tau * dt;
    return _dt;
}

double &Fields::p(int i, int j) { return _P(i, j); }
double &Fields::u(int i, int j) { return _U(i, j); }
double &Fields::v(int i, int j) { return _V(i, j); }
double &Fields::f(int i, int j) { return _F(i, j); }
double &Fields::g(int i, int j) { return _G(i, j); }
double &Fields::t(int i, int j) { return _T(i, j); }
double &Fields::rs(int i, int j) { return _RS(i, j); }

Matrix<double> &Fields::p_matrix() { return _P; }

double Fields::dt() const { return _dt; }

bool Fields::energy_eq() const { return _energy_eq; }

Matrix<double> &Fields::rs_matrix() { return _RS; }

#include "Discretization.hpp"

#include <cmath>

double Discretization::_dx = 0.0;
double Discretization::_dy = 0.0;
double Discretization::_gamma = 0.0;

Discretization::Discretization(double dx, double dy, double gamma) {
    _dx = dx;
    _dy = dy;
    _gamma = gamma;
}

double Discretization::convection_u(const Matrix<double> &U, const Matrix<double> &V, int i, int j) {
    // - d(u^2)/dx - d(uv)/dy
    auto central_difference = ((U(i, j) + U(i + 1, j)) / 2) * ((U(i, j) + U(i + 1, j)) / 2) -
                              ((U(i - 1, j) + U(i, j)) / 2) * ((U(i - 1, j) + U(i, j)) / 2);
    auto donor_cell = std::abs(U(i, j) + U(i + 1, j)) / 2 * (U(i, j) - U(i + 1, j)) / 2 -
                      std::abs(U(i - 1, j) + U(i, j)) / 2 * (U(i - 1, j) - U(i, j)) / 2;
    auto du2_dx = (central_difference + _gamma * donor_cell) / _dx;

    auto central_difference_2 = (V(i, j) + V(i + 1, j)) / 2 * (U(i, j) + U(i, j + 1)) / 2 -
                                (V(i, j - 1) + V(i + 1, j - 1)) / 2 * (U(i, j - 1) + U(i, j)) / 2;
    auto donor_cell_2 = std::abs(V(i, j) + V(i + 1, j)) / 2 * (U(i, j) - U(i, j + 1)) / 2 -
                        std::abs(V(i, j - 1) + V(i + 1, j - 1)) / 2 * (U(i, j - 1) - U(i, j)) / 2;
    auto duv_dy = (central_difference_2 + _gamma * donor_cell_2) / _dy;

    return -du2_dx - duv_dy;
}

double Discretization::convection_v(const Matrix<double> &U, const Matrix<double> &V, int i, int j) {
    // - d(uv)/dx - d(v^2)/dy
    auto central_difference = (U(i, j) + U(i, j + 1)) / 2 * (V(i, j) + V(i + 1, j)) / 2 -
                              (U(i - 1, j) + U(i - 1, j + 1)) / 2 * (V(i - 1, j) + V(i, j)) / 2;
    auto donor_cell = std::abs(U(i, j) + U(i, j + 1)) / 2 * (V(i, j) - V(i + 1, j)) / 2 -
                      std::abs(U(i - 1, j) + U(i - 1, j + 1)) / 2 * (V(i - 1, j) - V(i, j)) / 2;
    auto duv_dx = (central_difference + _gamma * donor_cell) / _dx;

    auto central_difference_2 = ((V(i, j) + V(i, j + 1)) / 2) * ((V(i, j) + V(i, j + 1)) / 2) -
                                ((V(i, j - 1) + V(i, j)) / 2) * ((V(i, j - 1) + V(i, j)) / 2);
    auto donor_cell_2 = std::abs(V(i, j) + V(i, j + 1)) / 2 * (V(i, j) - V(i, j + 1)) / 2 -
                        std::abs(V(i, j - 1) + V(i, j)) / 2 * (V(i, j - 1) - V(i, j)) / 2;
    auto dv2_dy = (central_difference_2 + _gamma * donor_cell_2) / _dy;

    return -duv_dx - dv2_dy;
}

double Discretization::convection_Tx(const Matrix<double> &U, const Matrix<double> &T, int i, int j) {
    auto central_difference = U(i, j) * (T(i, j) + T(i + 1, j)) / 2 - U(i - 1, j) * (T(i - 1, j) + T(i, j)) / 2;
    auto donor_cell =
        std::abs(U(i, j)) * (T(i, j) - T(i + 1, j)) / 2 - std::abs(U(i - 1, j)) * (T(i - 1, j) - T(i, j)) / 2;
    return (central_difference + _gamma * donor_cell) / _dx;
}

double Discretization::convection_Ty(const Matrix<double> &V, const Matrix<double> &T, int i, int j) {
    auto central_difference = V(i, j) * (T(i, j) + T(i, j + 1)) / 2 - V(i, j - 1) * (T(i, j - 1) + T(i, j)) / 2;
    auto donor_cell =
        std::abs(V(i, j)) * (T(i, j) - T(i, j + 1)) / 2 - std::abs(V(i, j - 1)) * (T(i, j - 1) - T(i, j)) / 2;
    return (central_difference + _gamma * donor_cell) / _dy;
}

double Discretization::laplacian(const Matrix<double> &A, int i, int j) {
    auto d2_dx2 = (A(i + 1, j) - 2 * A(i, j) + A(i - 1, j)) / (_dx * _dx);
    auto d2_dy2 = (A(i, j + 1) - 2 * A(i, j) + A(i, j - 1)) / (_dy * _dy);
    return d2_dx2 + d2_dy2;
}

double Discretization::sor_helper(const Matrix<double> &P, int i, int j) {
    double result = (P(i + 1, j) + P(i - 1, j)) / (_dx * _dx) + (P(i, j + 1) + P(i, j - 1)) / (_dy * _dy);
    return result;
}

double Discretization::interpolate(const Matrix<double> &A, int i, int j, int i_offset, int j_offset) {
    return (A(i, j) + A(i + i_offset, j + j_offset)) / 2;
}
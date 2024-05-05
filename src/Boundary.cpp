#include "Boundary.hpp"

#include <utility>

void applyNeumannPressure(std::vector<Cell *> &cells, Fields &field) {
    for (auto cell : cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.p(cell->i(), cell->j()) = field.p(cell->i(), cell->j() + 1);
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.p(cell->i(), cell->j()) = field.p(cell->i(), cell->j() - 1);
        }
        // corner boundary: fluid at top and left
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::LEFT)) {
            field.p(cell->i(), cell->j()) =
                0.5 * (field.p(cell->i() - 1, cell->j()) + field.p(cell->i(), cell->j() + 1));
        }
        // corner boundary: fluid at top and right
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::RIGHT)) {
            field.p(cell->i(), cell->j()) =
                0.5 * (field.p(cell->i() + 1, cell->j()) + field.p(cell->i(), cell->j() + 1));
        }
        // corner boundary: fluid at bottom and left
        if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::LEFT)) {
            field.p(cell->i(), cell->j()) =
                0.5 * (field.p(cell->i() - 1, cell->j()) + field.p(cell->i(), cell->j() - 1));
        }
        // corner boundary: fluid at bottom and right
        if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::RIGHT)) {
            field.p(cell->i(), cell->j()) =
                0.5 * (field.p(cell->i() + 1, cell->j()) + field.p(cell->i(), cell->j() - 1));
        }
    }
}

Boundary::Boundary(std::vector<Cell *> cells) : _cells(std::move(cells)) {}

void Boundary::applyFlux(Fields &field) {
    auto imax = field.p_matrix().num_cols() - 2;
    auto jmax = field.p_matrix().num_rows() - 2;

    // Boundary of F
    for (int j = 1; j <= jmax; j++) {
        field.f(0, j) = field.u(0, j);
        field.f(imax, j) = field.u(imax, j);
    }

    // Boundary of G
    for (int i = 1; i <= imax; i++) {
        field.g(i, 0) = field.v(i, 0);
        field.g(i, jmax) = field.v(i, jmax);
    }
}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : Boundary(std::move(cells)) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(std::move(cells)), _wall_temperature(std::move(wall_temperature)) {}

void FixedWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
        // corner boundary: fluid at top and left
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j() - 1) = -field.v(cell->i() - 1, cell->j() - 1);
        }
        // corner boundary: fluid at top and right
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.u(cell->i() - 1, cell->j()) = -field.u(cell->i() - 1, cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j() - 1) = -field.v(cell->i() + 1, cell->j() - 1);
        }
        // corner boundary: fluid at bottom and left
        if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
        // corner boundary: fluid at bottom and right
        if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.u(cell->i() - 1, cell->j()) = -field.u(cell->i() - 1, cell->j() - 1);
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
    }
}

void FixedWallBoundary::applyPressure(Fields &field) { applyNeumannPressure(_cells, field); }

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity) : Boundary(cells) {
    _wall_velocity.insert(std::pair(LidDrivenCavity::moving_wall_id, wall_velocity));
}

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_velocity,
                                       std::map<int, double> wall_temperature)
    : Boundary(std::move(cells)), _wall_velocity(std::move(wall_velocity)),
      _wall_temperature(std::move(wall_temperature)) {}

void MovingWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()] - field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()] - field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()] - field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()] - field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
    }
}

void MovingWallBoundary::applyPressure(Fields &field) { applyNeumannPressure(_cells, field); }

InflowBoundary::InflowBoundary(std::vector<Cell *> cells, double uin, double vin)
    : Boundary(std::move(cells)), _uin(uin), _vin(vin) {}

void InflowBoundary::applyPressure(Fields &field) { applyNeumannPressure(_cells, field); }

void InflowBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = _uin;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = _uin;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = _vin;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = _vin;
        }
    }
}

OutflowBoundary::OutflowBoundary(std::vector<Cell *> cells, double uout, double vout)
    : Boundary(std::move(cells)), _uout(uout), _vout(vout) {}

void OutflowBoundary::applyPressure(Fields &field) {
    // Dirichlet BC; Pressure fixed to be 0
    for (auto cell : _cells) {
        field.p(cell->i(), cell->j()) = 0.;
    }
}

void OutflowBoundary::applyVelocity(Fields &field) {
    // Neumann BC; change in velocity = 0.
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i() + 1, cell->j());
            field.v(cell->i(), cell->j()) = field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i() - 1, cell->j());
            field.v(cell->i(), cell->j()) = field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = field.v(cell->i(), cell->j() + 1);
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j()) = field.v(cell->i(), cell->j() - 1);
        }
    }
}

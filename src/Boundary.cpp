#include "Boundary.hpp"

#include <stdexcept>
#include <utility>

void applyNeumannPressure(std::vector<Cell *> &cells, Fields &field) {
    for (auto cell : cells) {
        const auto &borders = cell->borders();
        if (borders.empty()) {
            continue;
        } else if (borders.size() > 2) {
            throw std::logic_error("A cell must not have more than 2 fluid cell neighbors");
        }
        // TODO: Check fluid cells on two sides

        double p = 0.;
        for (const auto &border : borders) {
            if (border == border_position::RIGHT) {
                p += field.p(cell->i() + 1, cell->j());
            } else if (border == border_position::LEFT) {
                p += field.p(cell->i() - 1, cell->j());
            } else if (border == border_position::TOP) {
                p += field.p(cell->i(), cell->j() + 1);
            } else if (border == border_position::BOTTOM) {
                p += field.p(cell->i(), cell->j() - 1);
            }
        }

        field.p(cell->i(), cell->j()) = p / borders.size();
    }
}

Boundary::Boundary(std::vector<Cell *> cells) : _cells(std::move(cells)) {}

void Boundary::applyFlux(Fields &field) {
    for (auto cell : _cells) {
        // fluid at the right
        if (cell->is_border(border_position::RIGHT)) {
            field.f(cell->i(), cell->j()) = field.u(cell->i(), cell->j());
        }
        // fluid at the left
        if (cell->is_border(border_position::LEFT)) {
            field.f(cell->i() - 1, cell->j()) = field.u(cell->i() - 1, cell->j());
        }
        // fluid at the top
        if (cell->is_border(border_position::TOP)) {
            field.g(cell->i(), cell->j()) = field.v(cell->i(), cell->j());
        }
        // fluid at the bottom
        if (cell->is_border(border_position::BOTTOM)) {
            field.g(cell->i(), cell->j() - 1) = field.v(cell->i(), cell->j() - 1);
        }
    }
}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : Boundary(std::move(cells)) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(std::move(cells)), _wall_temperature(std::move(wall_temperature)) {}

void FixedWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        // corner boundary: fluid at top and left
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j() - 1) = -field.v(cell->i() - 1, cell->j() - 1);
        }
        // corner boundary: fluid at top and right
        else if (cell->is_border(border_position::TOP) && cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.u(cell->i() - 1, cell->j()) = -field.u(cell->i() - 1, cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j() - 1) = -field.v(cell->i() + 1, cell->j() - 1);
        }
        // corner boundary: fluid at bottom and left
        else if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
        // corner boundary: fluid at bottom and right
        else if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.u(cell->i() - 1, cell->j()) = -field.u(cell->i() - 1, cell->j() - 1);
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
        // fluid at the right
        else if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
        }
        // fluid at the left
        else if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
        }
        // fluid at the top
        else if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
        }
        // fluid at the bottom
        else if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
    }
}

void FixedWallBoundary::applyPressure(Fields &field) { applyNeumannPressure(_cells, field); }

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity) : Boundary(std::move(cells)) {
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
            field.v(cell->i(), cell->j()) = 2. * _vin - field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = _uin;
            field.v(cell->i(), cell->j()) = 2. * _vin - field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = 2. * _uin - field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = _vin;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = 2. * _uin - field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = _vin;
        }
    }
}

OutflowBoundary::OutflowBoundary(std::vector<Cell *> cells) : Boundary(std::move(cells)) {}

void OutflowBoundary::applyPressure(Fields &field) {
    // Dirichlet BC; Pressure fixed to be 0
    for (auto cell : _cells) {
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
    }
    applyNeumannPressure(_cells, field);
}

void OutflowBoundary::applyVelocity(Fields &field) {
    // Neumann BC; change in velocity = 0.
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i() + 1, cell->j());
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i(), cell->j()) = field.u(cell->i() - 1, cell->j());
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = field.v(cell->i(), cell->j() + 1);
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j()) = field.v(cell->i(), cell->j() - 1);
        }
    }
}

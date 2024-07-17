#include "Boundary.hpp"

#include <stdexcept>
#include <utility>

void Boundary::applyPressureNeumann(std::vector<Cell *> &cells, Fields &field) {
    for (auto cell : cells) {
        const auto &borders = cell->borders();
        if (borders.empty()) {
            continue;
        }

        auto i = cell->i();
        auto j = cell->j();

        double p = 0.;
        for (const auto &border : borders) {
            if (border == border_position::RIGHT) {
                p += field.p(i + 1, j);
            } else if (border == border_position::LEFT) {
                p += field.p(i - 1, j);
            } else if (border == border_position::TOP) {
                p += field.p(i, j + 1);
            } else if (border == border_position::BOTTOM) {
                p += field.p(i, j - 1);
            }
        }

        field.p(i, j) = p / borders.size();
    }
}

Boundary::Boundary(std::vector<Cell *> cells) : _cells(std::move(cells)) {}

void Boundary::applyFlux(Fields &field) {
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();

        // fluid at the right
        if (cell->is_border(border_position::RIGHT)) {
            field.f(i, j) = field.u(i, j);
        }
        // fluid at the left
        if (cell->is_border(border_position::LEFT)) {
            field.f(i - 1, j) = field.u(i - 1, j);
        }
        // fluid at the top
        if (cell->is_border(border_position::TOP)) {
            field.g(i, j) = field.v(i, j);
        }
        // fluid at the bottom
        if (cell->is_border(border_position::BOTTOM)) {
            field.g(i, j - 1) = field.v(i, j - 1);
        }
    }
}

TemperatureBoundary::TemperatureBoundary(std::vector<Cell *> cells) : Boundary(std::move(cells)) {}

TemperatureBoundary::TemperatureBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(std::move(cells)), _wall_temperature(std::move(wall_temperature)) {}

void TemperatureBoundary::applyTemperatureDirichlet(Fields &field, Cell *cell) {
    auto i = cell->i();
    auto j = cell->j();

    // fluid at the right
    if (cell->is_border(border_position::RIGHT)) {
        field.t(i, j) = 2. * _wall_temperature[cell->wall_id()] - field.t(i + 1, j);
    }
    // fluid at the left
    if (cell->is_border(border_position::LEFT)) {
        field.t(i, j) = 2. * _wall_temperature[cell->wall_id()] - field.t(i - 1, j);
    }
    // fluid at the top
    if (cell->is_border(border_position::TOP)) {
        field.t(i, j) = 2. * _wall_temperature[cell->wall_id()] - field.t(i, j + 1);
    }
    // fluid at the bottom
    if (cell->is_border(border_position::BOTTOM)) {
        field.t(i, j) = 2. * _wall_temperature[cell->wall_id()] - field.t(i, j - 1);
    }
}

void TemperatureBoundary::applyTemperatureNeumann(Fields &field, Cell *cell) {
    auto i = cell->i();
    auto j = cell->j();

    // fluid at the right
    if (cell->is_border(border_position::RIGHT)) {
        field.t(i, j) = field.t(i + 1, j);
    }
    // fluid at the left
    if (cell->is_border(border_position::LEFT)) {
        field.t(i, j) = field.t(i - 1, j);
    }
    // fluid at the top
    if (cell->is_border(border_position::TOP)) {
        field.t(i, j) = field.t(i, j + 1);
    }
    // fluid at the bottom
    if (cell->is_border(border_position::BOTTOM)) {
        field.t(i, j) = field.t(i, j - 1);
    }
}

void TemperatureBoundary::applyTemperature(Fields &field) {
    for (auto cell : _cells) {
        if (_wall_temperature[cell->wall_id()] == -1) {
            applyTemperatureNeumann(field, cell);
        } else {
            applyTemperatureDirichlet(field, cell);
        }
    }
}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : TemperatureBoundary(std::move(cells)) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : TemperatureBoundary(std::move(cells), std::move(wall_temperature)) {}

void FixedWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();

        if (cell->borders().size() > 2) {
            eprintln("\033[1;31mError: Invalid geometry! A wall cell must not have more than two neighboring fluid "
                     "cells!\033[0m");
            throw std::logic_error("invalid geometry");
        }

        // corner boundary: fluid at top and left
        if (cell->is_border(border_position::TOP) && cell->is_border(border_position::LEFT)) {
            field.u(i, j) = -field.u(i, j + 1);
            field.u(i - 1, j) = 0.;
            field.v(i, j) = 0.;
            field.v(i, j - 1) = -field.v(i - 1, j - 1);
        }
        // corner boundary: fluid at top and right
        else if (cell->is_border(border_position::TOP) && cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0.;
            field.u(i - 1, j) = -field.u(i - 1, j + 1);
            field.v(i, j) = 0.;
            field.v(i, j - 1) = -field.v(i + 1, j - 1);
        }
        // corner boundary: fluid at bottom and left
        else if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::LEFT)) {
            field.u(i, j) = -field.u(i, j - 1);
            field.u(i - 1, j) = 0.;
            field.v(i, j) = -field.v(i - 1, j);
            field.v(i, j - 1) = 0.;
        }
        // corner boundary: fluid at bottom and right
        else if (cell->is_border(border_position::BOTTOM) && cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0.;
            field.u(i - 1, j) = -field.u(i - 1, j - 1);
            field.v(i, j) = -field.v(i + 1, j);
            field.v(i, j - 1) = 0.;
        }
        // fluid at the right
        else if (cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0.;
            field.v(i, j) = -field.v(i + 1, j);
        }
        // fluid at the left
        else if (cell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0.;
            field.v(i, j) = -field.v(i - 1, j);
        }
        // fluid at the top
        else if (cell->is_border(border_position::TOP)) {
            field.u(i, j) = -field.u(i, j + 1);
            field.v(i, j) = 0.;
        }
        // fluid at the bottom
        else if (cell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = -field.u(i, j - 1);
            field.v(i, j - 1) = 0.;
        } else if (!cell->borders().empty()) {
            eprintln("\033[1;31mError: Invalid geometry! A wall cell must not have two neighboring fluid cells on "
                     "opposing sides!\033[0m");
            MPI_Finalize();
            throw std::logic_error("invalid geometry");
        }
    }
}

void FixedWallBoundary::applyPressure(Fields &field) { applyPressureNeumann(_cells, field); }

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity)
    : TemperatureBoundary(std::move(cells)) {
    _wall_velocity.insert(std::pair(LidDrivenCavity::moving_wall_id, wall_velocity));
}

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_velocity,
                                       std::map<int, double> wall_temperature)
    : TemperatureBoundary(std::move(cells), std::move(wall_temperature)), _wall_velocity(std::move(wall_velocity)) {}

void MovingWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();

        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0.;
            field.v(i, j) = 2. * _wall_velocity[cell->wall_id()] - field.v(i + 1, j);
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0.;
            field.v(i, j) = 2. * _wall_velocity[cell->wall_id()] - field.v(i - 1, j);
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(i, j) = 2. * _wall_velocity[cell->wall_id()] - field.u(i, j + 1);
            field.v(i, j) = 0.;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = 2. * _wall_velocity[cell->wall_id()] - field.u(i, j - 1);
            field.v(i, j - 1) = 0.;
        }
    }
}

void MovingWallBoundary::applyPressure(Fields &field) { applyPressureNeumann(_cells, field); }

InflowBoundary::InflowBoundary(std::vector<Cell *> cells, double uin, double vin)
    : TemperatureBoundary(std::move(cells)), _uin(uin), _vin(vin) {}

InflowBoundary::InflowBoundary(std::vector<Cell *> cells, double uin, double vin,
                               std::map<int, double> wall_temperature)
    : TemperatureBoundary(std::move(cells), std::move(wall_temperature)), _uin(uin), _vin(vin) {}

void InflowBoundary::applyPressure(Fields &field) { applyPressureNeumann(_cells, field); }

void InflowBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();

        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = _uin;
            field.v(i, j) = 2. * _vin - field.v(i + 1, j);
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = _uin;
            field.v(i, j) = 2. * _vin - field.v(i - 1, j);
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(i, j) = 2. * _uin - field.u(i, j + 1);
            field.v(i, j) = _vin;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = 2. * _uin - field.u(i, j - 1);
            field.v(i, j - 1) = _vin;
        }
    }
}

OutflowBoundary::OutflowBoundary(std::vector<Cell *> cells) : Boundary(std::move(cells)) {}

void OutflowBoundary::applyPressure(Fields &field) {
    // Dirichlet BC; Pressure fixed to be 0
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.p(i, j) = -field.p(i + 1, j);
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.p(i, j) = -field.p(i - 1, j);
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.p(i, j) = -field.p(i, j + 1);
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.p(i, j) = -field.p(i, j - 1);
        }
        
    }
}

void OutflowBoundary::applyVelocity(Fields &field) {
    // Neumann BC; change in velocity = 0.
    for (auto cell : _cells) {
        auto i = cell->i();
        auto j = cell->j();

        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(i, j) = field.u(i + 1, j);
            field.v(i, j) = field.v(i + 1, j);
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(i, j) = field.u(i - 1, j);
            field.v(i, j) = field.v(i - 1, j);
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(i, j) = field.u(i, j + 1);
            field.v(i, j) = field.v(i, j + 1);
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = field.u(i, j - 1);
            field.v(i, j) = field.v(i, j - 1);
        }
    }
}

#include "Boundary.hpp"

Boundary::Boundary(std::vector<Cell *> cells) : _cells(cells) {}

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

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : Boundary(cells) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(cells), _wall_temperature(wall_temperature) {}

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
    }
}

void FixedWallBoundary::applyPressure(Fields &field) {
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
}

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity) : Boundary(cells) {
    _wall_velocity.insert(std::pair(LidDrivenCavity::moving_wall_id, wall_velocity));
}

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_velocity,
                                       std::map<int, double> wall_temperature)
    : Boundary(cells), _wall_velocity(wall_velocity), _wall_temperature(wall_temperature) {}

void MovingWallBoundary::applyVelocity(Fields &field) {
    for (auto cell : _cells) {
        // left boundary
        if (cell->is_border(border_position::RIGHT)) {
            field.u(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()]
                                            - field.v(cell->i() + 1, cell->j());
        }
        // right boundary
        if (cell->is_border(border_position::LEFT)) {
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()]
                                            - field.v(cell->i() - 1, cell->j());
        }
        // bottom boundary
        if (cell->is_border(border_position::TOP)) {
            field.u(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()]
                                            - field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
        }
        // top boundary
        if (cell->is_border(border_position::BOTTOM)) {
            field.u(cell->i(), cell->j()) = 2. * _wall_velocity[cell->wall_id()]
                                            - field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
    }
}

void MovingWallBoundary::applyPressure(Fields &field) {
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
}

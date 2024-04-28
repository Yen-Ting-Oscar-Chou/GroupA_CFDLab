#include "Boundary.hpp"

Boundary::Boundary(std::vector<Cell *> cells) : _cells(cells) {}

void Boundary::applyFlux(Fields &field) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : Boundary(cells) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(cells), _wall_temperature(wall_temperature) {}

void FixedWallBoundary::applyVelocity(Fields &field) {
    auto imax = field.p_matrix().num_cols() - 2;

    // left boundary
    if (_cells.at(1)->i() == 0) {
        for (auto cell : _cells) {
            field.u(cell->i(), cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() + 1, cell->j());
        }
    // right boundary
    } else if (_cells.at(1)->i() == imax + 1) {
        for (auto cell: _cells) {
            field.u(cell->i() - 1, cell->j()) = 0.;
            field.v(cell->i(), cell->j()) = -field.v(cell->i() - 1, cell->j());
        }
    // bottom boundary
    } else if (_cells.at(1)->j() == 0) {
        for (auto cell: _cells) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() + 1);
            field.v(cell->i(), cell->j()) = 0.;
        }
    // top boundary
    } else {
        for (auto cell: _cells) {
            field.u(cell->i(), cell->j()) = -field.u(cell->i(), cell->j() - 1);
            field.v(cell->i(), cell->j() - 1) = 0.;
        }
    }
}

void FixedWallBoundary::applyPressure(Fields &field) {
    auto imax = field.p_matrix().num_cols() - 2;

    // left boundary
    if (_cells.at(1)->i() == 0) {
        for (auto cell : _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() + 1, cell->j());
        }
        // right boundary
    } else if (_cells.at(1)->i() == imax + 1) {
        for (auto cell: _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() - 1, cell->j());
        }
        // bottom boundary
    } else if (_cells.at(1)->j() == 0) {
        for (auto cell: _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i(), cell->j() + 1);
        }
        // top boundary
    } else {
        for (auto cell: _cells) {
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
    // assume MovingWallBoundary at top
    for (auto cell: _cells) {
        field.u(cell->i(), cell->j()) = 2. - field.u(cell->i(), cell->j() - 1);
        field.v(cell->i(), cell->j() - 1) = 0.;
    }
}

void MovingWallBoundary::applyPressure(Fields &field) {
    auto imax = field.p_matrix().num_cols() - 2;

    // left boundary
    if (_cells.at(1)->i() == 0) {
        for (auto cell : _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() + 1, cell->j());
        }
        // right boundary
    } else if (_cells.at(1)->i() == imax + 1) {
        for (auto cell: _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i() - 1, cell->j());
        }
        // bottom boundary
    } else if (_cells.at(1)->j() == 0) {
        for (auto cell: _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i(), cell->j() + 1);
        }
        // top boundary
    } else {
        for (auto cell: _cells) {
            field.p(cell->i(), cell->j()) = field.p(cell->i(), cell->j() - 1);
        }
    }
}

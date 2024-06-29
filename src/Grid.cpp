#include <algorithm>
#include <fstream>
#include <sstream>
#include <vector>

#include "Communication.hpp"
#include "Enums.hpp"
#include "Grid.hpp"

Grid::Grid(std::string geom_name, Domain &domain) {
    _domain = domain;

    _cells = Matrix<Cell>(_domain.size_x + 2, _domain.size_y + 2);

    if (Communication::is_border(border_position::LEFT)) {
        _left_neighbor_send = std::vector(size_y(), 0.);
        _left_neighbor_recv = std::vector(size_y(), 0.);
    }
    if (Communication::is_border(border_position::RIGHT)) {
        _right_neighbor_send = std::vector(size_y(), 0.);
        _right_neighbor_recv = std::vector(size_y(), 0.);
    }
    if (Communication::is_border(border_position::BOTTOM)) {
        _bottom_neighbor_send = std::vector(size_x(), 0.);
        _bottom_neighbor_recv = std::vector(size_x(), 0.);
    }
    if (Communication::is_border(border_position::TOP)) {
        _top_neighbor_send = std::vector(size_x(), 0.);
        _top_neighbor_recv = std::vector(size_x(), 0.);
    }

    if (geom_name.compare("NONE")) {
        std::vector<std::vector<int>> geometry_data(_domain.domain_imax + 2,
                                                    std::vector<int>(_domain.domain_jmax + 2, 0));
        parse_geometry_file(geom_name, geometry_data);
        assign_cell_types(geometry_data);
    } else {
        build_lid_driven_cavity();
    }
}

void Grid::build_lid_driven_cavity() {
    std::vector<std::vector<int>> geometry_data(_domain.domain_imax + 2, std::vector<int>(_domain.domain_jmax + 2, 0));

    for (int i = 0; i < _domain.domain_imax + 2; ++i) {
        for (int j = 0; j < _domain.domain_jmax + 2; ++j) {
            // Bottom, left and right walls: no-slip
            if (i == 0 || j == 0 || i == _domain.domain_imax + 1) {
                geometry_data.at(i).at(j) = LidDrivenCavity::fixed_wall_id;
            }
            // Top wall: moving wall
            else if (j == _domain.domain_jmax + 1) {
                geometry_data.at(i).at(j) = LidDrivenCavity::moving_wall_id;
            }
        }
    }

    assign_cell_types(geometry_data);
}

void Grid::assign_cell_types(std::vector<std::vector<int>> &geometry_data) {
    int i = 0;
    int j = 0;
    // Assign ghost cells
    for (int j_geom = _domain.jminb; j_geom < _domain.jmaxb; ++j_geom) {
        i = 0;
        for (int i_geom = _domain.iminb; i_geom < _domain.imaxb; ++i_geom) {
            if (geometry_data.at(i_geom).at(j_geom) == 0) {
                _cells(i, j) = Cell(i, j, cell_type::FLUID);
                if (i != 0 && i != size_x() + 1 && j != 0 && j != size_y() + 1) _fluid_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == 1) {
                _cells(i, j) = Cell(i, j, cell_type::INFLOW, geometry_data.at(i_geom).at(j_geom));
                _inflow_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == 2) {
                _cells(i, j) = Cell(i, j, cell_type::OUTFLOW, geometry_data.at(i_geom).at(j_geom));
                _outflow_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == LidDrivenCavity::moving_wall_id) {
                _cells(i, j) = Cell(i, j, cell_type::MOVING_WALL, geometry_data.at(i_geom).at(j_geom));
                _moving_wall_cells.push_back(&_cells(i, j));
            } else {
                // Outer walls and inner obstacles
                _cells(i, j) = Cell(i, j, cell_type::FIXED_WALL, geometry_data.at(i_geom).at(j_geom));
                _fixed_wall_cells.push_back(&_cells(i, j));
            }

            ++i;
        }
        ++j;
    }

    // Corner cell neighbour assigment
    // Bottom-Left Corner
    i = 0;
    j = 0;
    _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
    _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
    if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::TOP);
    }
    if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::RIGHT);
    }
    // Top-Left Corner
    i = 0;
    j = _domain.size_y + 1;
    _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
    _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
    if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::BOTTOM);
    }
    if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::RIGHT);
    }

    // Top-Right Corner
    i = _domain.size_x + 1;
    j = Grid::_domain.size_y + 1;
    _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
    _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
    if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::BOTTOM);
    }
    if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::LEFT);
    }

    // Bottom-Right Corner
    i = Grid::_domain.size_x + 1;
    j = 0;
    _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
    _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
    if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::TOP);
    }
    if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::LEFT);
    }
    // Bottom cells
    j = 0;
    for (int i = 1; i < _domain.size_x + 1; ++i) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }

    // Top Cells
    j = Grid::_domain.size_y + 1;

    for (int i = 1; i < _domain.size_x + 1; ++i) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
    }

    // Left Cells
    i = 0;
    for (int j = 1; j < _domain.size_y + 1; ++j) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }
    // Right Cells
    i = Grid::_domain.size_x + 1;
    for (int j = 1; j < _domain.size_y + 1; ++j) {
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }

    // Inner cells
    for (int i = 1; i < _domain.size_x + 1; ++i) {
        for (int j = 1; j < _domain.size_y + 1; ++j) {
            _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
            _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
            _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
            _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);

            if (_cells(i, j).type() != cell_type::FLUID) {
                if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::LEFT);
                }
                if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::RIGHT);
                }
                if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::BOTTOM);
                }
                if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::TOP);
                }
            }
        }
    }
}

void Grid::parse_geometry_file(std::string filedoc, std::vector<std::vector<int>> &geometry_data) {

    int num_cells_in_x, num_cells_in_y, depth;

    std::ifstream infile(filedoc);
    std::stringstream ss;
    std::string inputLine;

    // First line : version
    getline(infile, inputLine);
    if (inputLine != "P2") {
        eprint("First line of the PGM file should be P2");
    }

    // Second line : comment
    getline(infile, inputLine);

    // Continue with a stringstream
    ss << infile.rdbuf();
    // Third line : size
    ss >> num_cells_in_x >> num_cells_in_y;
    // Fourth line : depth
    ss >> depth;

    if (num_cells_in_x != _domain.domain_imax + 2 || num_cells_in_y != _domain.domain_jmax + 2) {
        eprintln("\033[1;31mError: Inconsistent problem sizes!\nProblem size specified in configuration: ",
                 _domain.domain_imax + 2, ", ", _domain.domain_jmax + 2,
                 "\nProblem size specified in PGM: ", num_cells_in_x, ", ", num_cells_in_y, "\033[0m");
        throw std::logic_error("inconsistent problem size");
    }

    // Following lines : data (origin of x-y coordinate system in bottom-left corner)
    for (int y = num_cells_in_y - 1; y > -1; --y) {
        for (int x = 0; x < num_cells_in_x; ++x) {
            ss >> geometry_data.at(x).at(y);
        }
    }

    infile.close();
}

int Grid::size_x() const { return _domain.size_x; }
int Grid::size_y() const { return _domain.size_y; }

Cell Grid::cell(int i, int j) const { return _cells(i, j); }

double Grid::dx() const { return _domain.dx; }

double Grid::dy() const { return _domain.dy; }

const Domain &Grid::domain() const { return _domain; }

const std::vector<Cell *> &Grid::fluid_cells() const { return _fluid_cells; }

const std::vector<Cell *> &Grid::inflow_cells() const { return _inflow_cells; }

const std::vector<Cell *> &Grid::outflow_cells() const { return _outflow_cells; }

const std::vector<Cell *> &Grid::fixed_wall_cells() const { return _fixed_wall_cells; }

const std::vector<Cell *> &Grid::moving_wall_cells() const { return _moving_wall_cells; }

std::vector<double> &Grid::neighbor_send(border_position direction) {
    switch (direction) {
    case border_position::TOP:
        return _top_neighbor_send;
    case border_position::BOTTOM:
        return _bottom_neighbor_send;
    case border_position::LEFT:
        return _left_neighbor_send;
    case border_position::RIGHT:
        return _right_neighbor_send;
    }
}

std::vector<double> &Grid::neighbor_recv(border_position direction) {
    switch (direction) {
    case border_position::TOP:
        return _top_neighbor_recv;
    case border_position::BOTTOM:
        return _bottom_neighbor_recv;
    case border_position::LEFT:
        return _left_neighbor_recv;
    case border_position::RIGHT:
        return _right_neighbor_recv;
    }
}

double &Grid::neighbor_corner_send(border_position direction1, border_position direction2) {
    switch (direction1) {
    case border_position::TOP:
        switch (direction2) {
        case border_position::TOP:
        case border_position::BOTTOM:
            throw std::runtime_error("invalid direction");
        case border_position::LEFT:
            return _top_left_send;
        case border_position::RIGHT:
            return _top_right_send;
        }
        break;
    case border_position::BOTTOM:
        switch (direction2) {
        case border_position::TOP:
        case border_position::BOTTOM:
            throw std::runtime_error("invalid direction");
        case border_position::LEFT:
            return _bottom_left_send;
        case border_position::RIGHT:
            return _bottom_right_send;
        }
        break;
    case border_position::LEFT:
        switch (direction2) {
        case border_position::LEFT:
        case border_position::RIGHT:
            throw std::runtime_error("invalid direction");
        case border_position::TOP:
            return _top_left_send;
        case border_position::BOTTOM:
            return _bottom_left_send;
        }
        break;
    case border_position::RIGHT:
        switch (direction2) {
        case border_position::LEFT:
        case border_position::RIGHT:
            throw std::runtime_error("invalid direction");
        case border_position::TOP:
            return _top_right_send;
        case border_position::BOTTOM:
            return _bottom_right_send;
        }
        break;
    }
}

double &Grid::neighbor_corner_recv(border_position direction1, border_position direction2) {
    switch (direction1) {
    case border_position::TOP:
        switch (direction2) {
        case border_position::TOP:
        case border_position::BOTTOM:
            throw std::runtime_error("invalid direction");
        case border_position::LEFT:
            return _top_left_recv;
        case border_position::RIGHT:
            return _top_right_recv;
        }
        break;
    case border_position::BOTTOM:
        switch (direction2) {
        case border_position::TOP:
        case border_position::BOTTOM:
            throw std::runtime_error("invalid direction");
        case border_position::LEFT:
            return _bottom_left_recv;
        case border_position::RIGHT:
            return _bottom_right_recv;
        }
        break;
    case border_position::LEFT:
        switch (direction2) {
        case border_position::LEFT:
        case border_position::RIGHT:
            throw std::runtime_error("invalid direction");
        case border_position::TOP:
            return _top_left_recv;
        case border_position::BOTTOM:
            return _bottom_left_recv;
        }
        break;
    case border_position::RIGHT:
        switch (direction2) {
        case border_position::LEFT:
        case border_position::RIGHT:
            throw std::runtime_error("invalid direction");
        case border_position::TOP:
            return _top_right_recv;
        case border_position::BOTTOM:
            return _bottom_right_recv;
        }
        break;
    }
}

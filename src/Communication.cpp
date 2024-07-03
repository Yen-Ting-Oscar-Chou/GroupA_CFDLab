#include <optional>
#include <stdexcept>

#include "Communication.hpp"
#include "Datastructures.hpp"
#include "Grid.hpp"

bool Communication::_use_mpi;
MPI_Comm Communication::_communicator;
int Communication::_size;
int Communication::_rank;
std::array<int, 2> Communication::_dims;
std::array<int, 2> Communication::_coords;

int Communication::size() { return _size; }

int Communication::rank() { return _rank; }

int Communication::dim(int i) { return _dims.at(i); }

int Communication::coord(int i) { return _coords.at(i); }

bool Communication::use_mpi() { return _use_mpi; }

bool Communication::is_border(border_position position) {
    switch (position) {
    case border_position::TOP:
        if (coord(1) == dim(1) - 1) return false;
        return true;
    case border_position::BOTTOM:
        if (coord(1) == 0) return false;
        return true;
    case border_position::LEFT:
        if (coord(0) == 0) return false;
        return true;
    case border_position::RIGHT:
        if (coord(0) == dim(0) - 1) return false;
        return true;
    }
    eprintln("Error: Invalid border determination in Communication");
    return false;
}

void Communication::init_serial() {
    _use_mpi = false;
    _size = 1;
    _dims = {1, 1};
    _rank = 0;
    _coords = {0, 0};
}

void Communication::init_parallel(int *argc, char ***argv, int iproc, int jproc) {
    _use_mpi = true;

    MPI_Init(argc, argv);
    MPI_Comm_size(MPI_COMM_WORLD, &_size);
    MPI_Comm_rank(MPI_COMM_WORLD, &_rank);

    if (iproc != 0 && jproc != 0 && iproc * jproc != _size) {
        eprintln("\033[1;31mError: Inconsistent processor count!\nNumber of processors: ", _size,
                 "\nNumber of processors per direction: ", iproc, ", ", jproc, "\033[0m");
        MPI_Finalize();
        throw std::logic_error("inconsistent processor count");
    }

    // Division of processors in a cartesian grid
    if (iproc == 0 || jproc == 0) {
        println("No number of processors per dimension specified. Using default values.");
        MPI_Dims_create(_size, 2, _dims.data());
    } else {
        _dims = {iproc, jproc};
    }

    const int periods[2]{false, false};
    int status = MPI_Cart_create(MPI_COMM_WORLD, 2, _dims.data(), periods, true, &_communicator);

    if (status != MPI_SUCCESS) {
        MPI_Finalize();
        throw std::runtime_error("failed creating MPI cartesian coordinates");
    }

    MPI_Comm_rank(_communicator, &_rank);
    MPI_Cart_coords(_communicator, _rank, 2, _coords.data());
}

void Communication::finalize() { MPI_Finalize(); }

void Communication::send_data(Grid &grid, Matrix<double> &matrix, border_position direction) {
    int dim, shift;
    switch (direction) {
    case border_position::TOP:
        dim = 1;
        shift = 1;
        break;
    case border_position::BOTTOM:
        dim = 1;
        shift = -1;
        break;
    case border_position::LEFT:
        dim = 0;
        shift = -1;
        break;
    case border_position::RIGHT:
        dim = 0;
        shift = 1;
        break;
    }
    int source;
    int dest;
    MPI_Cart_shift(_communicator, dim, shift, &source, &dest);

    auto &recv_buffer = grid.neighbor_recv(invert_direction(direction));
    auto &send_buffer = grid.neighbor_send(direction);
    if (source != MPI_PROC_NULL) {
        MPI_Recv(recv_buffer.data(), recv_buffer.size(), MPI_DOUBLE, source, 0, _communicator, MPI_STATUS_IGNORE);
        write_recv_data(grid, matrix, invert_direction(direction));
    }
    if (dest != MPI_PROC_NULL) {
        MPI_Send(send_buffer.data(), send_buffer.size(), MPI_DOUBLE, dest, 0, _communicator);
    }
}

void Communication::write_recv_data(Grid &grid, Matrix<double> &matrix, border_position direction) {
    const auto &buffer = grid.neighbor_recv(direction);
    switch (direction) {
    case border_position::TOP: {
        int j = grid.size_y() + 1;
        for (int i = 0; i < grid.size_x() + 2; i++) {
            matrix(i, j) = buffer.at(i);
        }
    } break;
    case border_position::BOTTOM: {
        int j = 0;
        for (int i = 0; i < grid.size_x() + 2; i++) {
            matrix(i, j) = buffer.at(i);
        }
    } break;
    case border_position::LEFT: {
        int i = 0;
        for (int j = 0; j < grid.size_y() + 2; j++) {
            matrix(i, j) = buffer.at(j);
        }
    } break;
    case border_position::RIGHT: {
        int i = grid.size_x() + 1;
        for (int j = 0; j < grid.size_y() + 2; j++) {
            matrix(i, j) = buffer.at(j);
        }
    } break;
    }
}

void Communication::communicate(Grid &grid, Matrix<double> &matrix) {
    if (Communication::size() <= 1) return;

    int left_idx = 0;
    int right_idx = 0;
    int bottom_idx = 0;
    int top_idx = 0;

    for (int i = 0; i < grid.size_x() + 2; i++) {
        if (is_border(border_position::BOTTOM)) {
            auto &bottom_neighbor = grid.neighbor_send(border_position::BOTTOM);
            bottom_neighbor.at(bottom_idx) = matrix(i, 1);
            bottom_idx++;
        }

        if (is_border(border_position::TOP)) {
            auto &top_neighbor = grid.neighbor_send(border_position::TOP);
            top_neighbor.at(top_idx) = matrix(i, grid.size_y());
            top_idx++;
        }
    }

    for (int j = 0; j < grid.size_y() + 2; j++) {
        if (is_border(border_position::LEFT)) {
            auto &left_neighbor = grid.neighbor_send(border_position::LEFT);
            left_neighbor.at(left_idx) = matrix(1, j);
            left_idx++;
        }

        if (is_border(border_position::RIGHT)) {
            auto &right_neighbor = grid.neighbor_send(border_position::RIGHT);
            right_neighbor.at(right_idx) = matrix(grid.size_x(), j);
            right_idx++;
        }
    }

    // Send to top, receive from bottom
    send_data(grid, matrix, border_position::TOP);
    // Send to bottom, receive from top
    send_data(grid, matrix, border_position::BOTTOM);
    // Send to left, receive from right
    send_data(grid, matrix, border_position::LEFT);
    // Send to right, receive from left
    send_data(grid, matrix, border_position::RIGHT);
}

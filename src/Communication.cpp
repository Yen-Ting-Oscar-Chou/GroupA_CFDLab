#include <stdexcept>

#include "Communication.hpp"
#include "Datastructures.hpp"
#include "Grid.hpp"

MPI_Comm Communication::_communicator;
int Communication::_size;
int Communication::_rank;
std::array<int, 2> Communication::_dims;
std::array<int, 2> Communication::_coords;

int Communication::size() { return _size; }

int Communication::rank() { return _rank; }

int Communication::dim(int i) { return _dims.at(i); }

int Communication::coord(int i) { return _coords.at(i); }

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
}

void Communication::init_parallel(int *argc, char ***argv) {
    MPI_Init(argc, argv);
    MPI_Comm_size(MPI_COMM_WORLD, &_size);

    // Division of processors in a cartesian grid
    _dims = {0, 0};
    MPI_Dims_create(_size, 2, _dims.data());

    const int periods[2]{false, false};
    int status = MPI_Cart_create(MPI_COMM_WORLD, 2, _dims.data(), periods, true, &_communicator);

    if (status != MPI_SUCCESS) {
        MPI_Finalize();
        throw std::runtime_error("MPI_Cart_create failed");
    }

    MPI_Comm_rank(_communicator, &_rank);
    MPI_Cart_coords(_communicator, _rank, 2, _coords.data());

    if (_size > 1) {
        print("Using ", _size, " MPI processes.\n");
    }

    println_all("Rank ", rank(), ": coordinates (", coord(0), ", ", coord(1), ")");
}

void Communication::finalize() { MPI_Finalize(); }

border_position invert_direction(border_position direction) {
    switch (direction) {
    case border_position::TOP:
        return border_position::BOTTOM;
    case border_position::BOTTOM:
        return border_position::TOP;
    case border_position::LEFT:
        return border_position::RIGHT;
    case border_position::RIGHT:
        return border_position::LEFT;
    }
}

void Communication::send_data(Grid &grid, border_position direction) {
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

    auto source_tag = Communication::rank() + source;
    auto dest_tag = Communication::rank() + dest;

    int counter = 0;
    auto &buffer = grid.neighbor_recv(invert_direction(direction));
    std::array<MPI_Request, 2> requests{};
    std::array<MPI_Status, 2> status{};
    if (source != MPI_PROC_NULL) {
        MPI_Irecv(buffer.data(), buffer.size(), MPI_DOUBLE, source, source_tag, _communicator, &requests.at(counter++));
    }
    if (dest != MPI_PROC_NULL) {
        auto &neighbor = grid.neighbor_send(direction);
        MPI_Isend(neighbor.data(), neighbor.size(), MPI_DOUBLE, dest, dest_tag, _communicator, &requests.at(counter++));
    }

    MPI_Waitall(counter, requests.data(), status.data());
}

void write_recv_data(Grid &grid, Matrix<double> &matrix) {
    if (Communication::is_border(border_position::TOP)) {
        const auto &top_buffer = grid.neighbor_recv(border_position::TOP);
        int j = grid.size_y() + 1;
        for (int i = 0; i < grid.size_x(); i++) {
            matrix(i + 1, j) = top_buffer.at(i);
        }
    }

    if (Communication::is_border(border_position::BOTTOM)) {
        const auto &bottom_buffer = grid.neighbor_recv(border_position::BOTTOM);
        int j = 0;
        for (int i = 0; i < grid.size_x(); i++) {
            matrix(i + 1, j) = bottom_buffer.at(i);
        }
    }

    if (Communication::is_border(border_position::LEFT)) {
        const auto &left_buffer = grid.neighbor_recv(border_position::LEFT);
        int i = 0;
        for (int j = 0; j < grid.size_y(); j++) {
            matrix(i, j + 1) = left_buffer.at(j);
        }
    }

    if (Communication::is_border(border_position::RIGHT)) {
        const auto &right_buffer = grid.neighbor_recv(border_position::RIGHT);
        int i = grid.size_x() + 1;
        for (int j = 0; j < grid.size_y(); j++) {
            matrix(i, j + 1) = right_buffer.at(j);
        }
    }
}

void Communication::communicate(Grid &grid, Matrix<double> &matrix) {
    int left_idx = 0;
    int right_idx = 0;
    int bottom_idx = 0;
    int top_idx = 0;

    for (int i = 0; i < grid.size_x(); i++) {
        if (is_border(border_position::BOTTOM)) {
            auto &bottom_neighbor = grid.neighbor_send(border_position::BOTTOM);
            bottom_neighbor.at(bottom_idx) = matrix(i + 1, 1);
            bottom_idx++;
        }

        if (is_border(border_position::TOP)) {
            auto &top_neighbor = grid.neighbor_send(border_position::TOP);
            top_neighbor.at(top_idx) = matrix(i + 1, grid.size_y());
            top_idx++;
        }
    }

    for (int j = 0; j < grid.size_x(); j++) {
        if (is_border(border_position::LEFT)) {
            auto &left_neighbor = grid.neighbor_send(border_position::LEFT);
            left_neighbor.at(left_idx) = matrix(1, j + 1);
            left_idx++;
        }

        if (is_border(border_position::RIGHT)) {
            auto &right_neighbor = grid.neighbor_send(border_position::RIGHT);
            right_neighbor.at(right_idx) = matrix(grid.size_x(), j + 1);
            right_idx++;
        }
    }

    // Send to top, receive from bottom
    send_data(grid, border_position::TOP);
    // Send to bottom, receive from top
    send_data(grid, border_position::BOTTOM);
    // Send to left, receive from right
    send_data(grid, border_position::LEFT);
    // Send to right, receive from left
    send_data(grid, border_position::RIGHT);

    write_recv_data(grid, matrix);
}

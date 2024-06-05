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

void Communication::init_serial() {
    _size = 1;
    _dims = {1, 1};
    _rank = 0;
    _coords = {0, 0};
}

void Communication::init_parallel(int *argc, char ***argv, int iproc, int jproc) {
    MPI_Init(argc, argv);
    MPI_Comm_size(MPI_COMM_WORLD, &_size);

    if (iproc != 0 && jproc != 0 && iproc * jproc != _size) {
        throw std::logic_error("grid division of processors inconsistent with processor count");
    }

    // Division of processors in a cartesian grid
    if (iproc == 0 || jproc == 0) {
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

    if (iproc == 0 || jproc == 0) {
        println("Warning: No number of processors per dimension specified. Using default values.");
    }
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

void Communication::send_data_side(Grid &grid, border_position direction, std::array<MPI_Request, 8> &requests,
                                   int &counter) {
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

    auto source_tag = 10000 + _rank * 100 + dim * 10 + shift;
    auto dest_tag = 10000 + dest * 100 + dim * 10 + shift;

    auto &recv_buffer = grid.neighbor_recv(invert_direction(direction));
    auto &send_buffer = grid.neighbor_send(direction);
    if (source != MPI_PROC_NULL) {
        MPI_Irecv(recv_buffer.data(), recv_buffer.size(), MPI_DOUBLE, source, source_tag, _communicator,
                  &requests.at(counter++));
    }
    if (dest != MPI_PROC_NULL) {
        MPI_Isend(send_buffer.data(), send_buffer.size(), MPI_DOUBLE, dest, dest_tag, _communicator,
                  &requests.at(counter++));
    }
}

void Communication::send_data_corner(Grid &grid, border_position direction1, border_position direction2,
                                     std::array<MPI_Request, 8> &requests, int &counter) {
    std::optional<std::array<int, 2>> source = {{0, 0}};
    std::optional<std::array<int, 2>> dest = {{0, 0}};

    for (auto direction : {direction1, direction2}) {
        switch (direction) {
        case border_position::TOP:
            source.value()[1] = coord(1) - 1;
            dest.value()[1] = coord(1) + 1;
            break;
        case border_position::BOTTOM:
            source.value()[1] = coord(1) + 1;
            dest.value()[1] = coord(1) - 1;
            break;
        case border_position::LEFT:
            source.value()[0] = coord(0) + 1;
            dest.value()[0] = coord(0) - 1;
            break;
        case border_position::RIGHT:
            source.value()[0] = coord(0) - 1;
            dest.value()[0] = coord(0) + 1;
            break;
        }
    }

    if (source.value()[0] < 0 || source.value()[0] > dim(0) - 1 || source.value()[1] < 0 ||
        source.value()[1] > dim(1) - 1) {
        source = {};
    }
    if (dest.value()[0] < 0 || dest.value()[0] > dim(0) - 1 || dest.value()[1] < 0 || dest.value()[1] > dim(1) - 1) {
        dest = {};
    }

    if (source.has_value()) {
        auto &recv_buffer = grid.neighbor_corner_recv(invert_direction(direction1), invert_direction(direction2));
        int source_rank;
        MPI_Cart_rank(_communicator, source->data(), &source_rank);
        auto source_tag = 20000 + 100 * rank() + source_rank;

        MPI_Irecv(&recv_buffer, 1, MPI_DOUBLE, source_rank, source_tag, _communicator, &requests.at(counter++));
    }
    if (dest.has_value()) {
        auto &send_buffer = grid.neighbor_corner_send(direction1, direction2);
        int dest_rank;
        MPI_Cart_rank(_communicator, dest->data(), &dest_rank);
        auto dest_tag = 20000 + 100 * dest_rank + rank();

        MPI_Isend(&send_buffer, 1, MPI_DOUBLE, dest_rank, dest_tag, _communicator, &requests.at(counter++));
    }
}

void write_recv_data_side(Grid &grid, Matrix<double> &matrix) {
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

void write_recv_data_corner(Grid &grid, Matrix<double> &matrix) {
    if (Communication::is_border(border_position::TOP) && Communication::is_border(border_position::RIGHT)) {
        matrix(grid.size_x() + 1, grid.size_y() + 1) =
            grid.neighbor_corner_recv(border_position::TOP, border_position::RIGHT);
    }
    if (Communication::is_border(border_position::TOP) && Communication::is_border(border_position::LEFT)) {
        matrix(0, grid.size_y() + 1) = grid.neighbor_corner_recv(border_position::TOP, border_position::LEFT);
    }
    if (Communication::is_border(border_position::BOTTOM) && Communication::is_border(border_position::RIGHT)) {
        matrix(grid.size_x() + 1, 0) = grid.neighbor_corner_recv(border_position::BOTTOM, border_position::RIGHT);
    }
    if (Communication::is_border(border_position::BOTTOM) && Communication::is_border(border_position::LEFT)) {
        matrix(0, 0) = grid.neighbor_corner_recv(border_position::BOTTOM, border_position::LEFT);
    }
}

void Communication::communicate(Grid &grid, Matrix<double> &matrix) {
    if (Communication::size() <= 1) return;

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

    for (int j = 0; j < grid.size_y(); j++) {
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

    grid.neighbor_corner_send(border_position::TOP, border_position::LEFT) = matrix(1, grid.size_y());
    grid.neighbor_corner_send(border_position::TOP, border_position::RIGHT) = matrix(grid.size_x(), grid.size_y());
    grid.neighbor_corner_send(border_position::BOTTOM, border_position::LEFT) = matrix(1, 1);
    grid.neighbor_corner_send(border_position::BOTTOM, border_position::RIGHT) = matrix(grid.size_x(), 1);

    std::array<MPI_Request, 8> requests_side{};
    int counter_side = 0;
    // Send to top, receive from bottom
    send_data_side(grid, border_position::TOP, requests_side, counter_side);
    // Send to bottom, receive from top
    send_data_side(grid, border_position::BOTTOM, requests_side, counter_side);
    // Send to left, receive from right
    send_data_side(grid, border_position::LEFT, requests_side, counter_side);
    // Send to right, receive from left
    send_data_side(grid, border_position::RIGHT, requests_side, counter_side);
    // Wait for all data to be sent and received
    MPI_Waitall(counter_side, requests_side.data(), MPI_STATUSES_IGNORE);

    std::array<MPI_Request, 8> requests_corner{};
    int counter_corner = 0;
    // Send to top, receive from bottom
    send_data_corner(grid, border_position::TOP, border_position::RIGHT, requests_corner, counter_corner);
    // Send to bottom, receive from top
    send_data_corner(grid, border_position::TOP, border_position::LEFT, requests_corner, counter_corner);
    // Send to left, receive from right
    send_data_corner(grid, border_position::BOTTOM, border_position::RIGHT, requests_corner, counter_corner);
    // Send to right, receive from left
    send_data_corner(grid, border_position::BOTTOM, border_position::LEFT, requests_corner, counter_corner);
    // Wait for all data to be sent and received
    MPI_Waitall(counter_corner, requests_corner.data(), MPI_STATUSES_IGNORE);

    write_recv_data_side(grid, matrix);
    write_recv_data_corner(grid, matrix);
}

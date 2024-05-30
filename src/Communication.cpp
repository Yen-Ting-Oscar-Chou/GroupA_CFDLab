#include <stdexcept>

#include "Communication.hpp"
#include "Datastructures.hpp"
#include "Fields.hpp"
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
        if (coord(1) == 0) return false;
        return true;
    case border_position::BOTTOM:
        if (coord(1) == _dims[1] - 1) return false;
        return true;
    case border_position::LEFT:
        if (coord(0) == 0) return false;
        return true;
    case border_position::RIGHT:
        if (coord(0) == _dims[0] - 1) return false;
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

    std::array<int, 8> blocks = {1, 1, 1, 1, 1, 1, 1, 1};
    std::array<MPI_Aint, 8> displacements = {offsetof(Data, i), offsetof(Data, j), offsetof(Data, u),
                                             offsetof(Data, v), offsetof(Data, p), offsetof(Data, t),
                                             offsetof(Data, f), offsetof(Data, g)};
    std::array<MPI_Datatype, 8> types = {MPI_INT,   MPI_INT,   MPI_FLOAT, MPI_FLOAT,
                                         MPI_FLOAT, MPI_FLOAT, MPI_FLOAT, MPI_FLOAT};
    MPI_Datatype tmp_type;
    MPI_Type_create_struct(8, blocks.data(), displacements.data(), types.data(), &tmp_type);

    MPI_Aint lb, extent;
    MPI_Type_get_extent(tmp_type, &lb, &extent);
    MPI_Type_create_resized(tmp_type, lb, extent, &_datatype);
    MPI_Type_commit(&_datatype);
}

void Communication::finalize() { MPI_Finalize(); }

void assign_data(Fields &field, Grid &grid, int idx, border_position direction, int i, int j) {
    auto &neighbor = grid.neighbor_send(direction);
    Data data{.i = i,
              .j = j,
              .u = field.u(i, j),
              .v = field.v(i, j),
              .p = field.p(i, j),
              .t = field.t(i, j),
              .f = field.f(i, j),
              .g = field.g(i, j)};
    neighbor.at(idx) = data;
    idx++;
}

void write_recv_data(Fields &field, Grid &grid, border_position direction) {
    int i, j;
    for (const auto &datum : grid.neighbor_recv(direction)) {
        switch (direction) {
        case border_position::TOP:
            i = datum.i;
            j = grid.size_y() + 1;
            break;
        case border_position::BOTTOM:
            i = datum.i;
            j = 0;
            break;
        case border_position::LEFT:
            i = 0;
            j = datum.j;
            break;
        case border_position::RIGHT:
            i = grid.size_x() + 1;
            j = datum.j;
            break;
        }

        field.u(i, j) = datum.u;
        field.v(i, j) = datum.v;
        field.p(i, j) = datum.p;
        field.t(i, j) = datum.t;
        field.f(i, j) = datum.f;
        field.g(i, j) = datum.g;
    }
}

void Communication::send_data(Fields &field, Grid &grid, border_position direction) {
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
    auto &buffer = grid.neighbor_recv(direction);
    std::array<MPI_Request, 2> requests{};
    std::array<MPI_Status, 2> status{};
    if (source != MPI_PROC_NULL) {
        MPI_Irecv(buffer.data(), buffer.size(), _datatype, source, source_tag, _communicator, &requests.at(counter++));
    }
    if (dest != MPI_PROC_NULL) {
        auto &neighbor = grid.neighbor_send(direction);
        MPI_Isend(neighbor.data(), neighbor.size(), _datatype, dest, dest_tag, _communicator, &requests.at(counter++));
    }

    MPI_Waitall(counter, requests.data(), status.data());

    write_recv_data(field, grid, direction);
}

void Communication::communicate(Fields &field, Grid &grid) {
    int left_idx = 0;
    int right_idx = 0;
    int bottom_idx = 0;
    int top_idx = 0;

    for (auto cell : grid.neighboring_grid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        // left boundary
        if (i == 0) {
            assign_data(field, grid, left_idx, border_position::LEFT, i, j);
        }
        // right boundary
        if (i == grid.size_x() + 1) {
            assign_data(field, grid, right_idx, border_position::RIGHT, i, j);
        }
        // bottom boundary
        if (j == 0) {
            assign_data(field, grid, bottom_idx, border_position::BOTTOM, i, j);
        }
        // top boundary
        if (j == grid.size_y() + 1) {
            assign_data(field, grid, top_idx, border_position::TOP, i, j);
        }
    }

    // Send to top, receive from bottom
    send_data(field, grid, border_position::TOP);
    // Send to bottom, receive from top
    send_data(field, grid, border_position::BOTTOM);
    // Send to left, receive from right
    send_data(field, grid, border_position::LEFT);
    // Send to right, receive from left
    send_data(field, grid, border_position::LEFT);
}

double Communication::reduce_min(const double *buffer, int count) {
    double min;
    MPI_Allreduce(buffer, &min, count, MPI_DOUBLE, MPI_MIN, _communicator);
    return min;
}

double Communication::reduce_sum(const double *buffer, int count) {
    double min;
    MPI_Allreduce(buffer, &min, count, MPI_DOUBLE, MPI_SUM, _communicator);
    return min;
}

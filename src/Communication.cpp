#include <iostream>
#include <stdexcept>

#include "Communication.hpp"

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

    //Division of processors in a cartesian grid 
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
}

void Communication::finalize() { MPI_Finalize(); }

void Communication::communicate(Fields &field) {
    // TODO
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

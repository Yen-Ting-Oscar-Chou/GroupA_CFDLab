#include <stdexcept>
#include "Communication.hpp"

void Communication::init_parallel(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &_size);

    if (_size % 2 != 0) {
        throw std::logic_error("Only even number of threads allowed");
    }

    const int dims[2] {_size / 2, _size / 2};
    const int periods[2] {false, false};
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, true, &_communicator);

    MPI_Comm_size(MPI_COMM_WORLD, &_rank);
}

void Communication::finalize() { MPI_Finalize(); }

void Communication::communicate(Fields &field) {}

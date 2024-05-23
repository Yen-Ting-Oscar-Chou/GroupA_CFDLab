#include <iostream>
#include <stdexcept>

#include "Communication.hpp"

MPI_Comm Communication::_communicator;
int Communication::_size;
int Communication::_rank;

void Communication::init_parallel(int *argc, char ***argv) {
    MPI_Init(argc, argv);
    MPI_Comm_size(MPI_COMM_WORLD, &_size);

    std::cout << _size << std::endl;
    if (_size != 1 && _size % 2 != 0) {
        throw std::logic_error("Only even number of threads allowed");
    }

    int *dims;
    if (_size == 1) {
        dims[0] = 1;
        dims[1] = 1;
    } else {
        dims[0] = _size / 2;
        dims[1] = _size / 2;
    }
    const int periods[2]{false, false};
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, true, &_communicator);

    MPI_Comm_rank(MPI_COMM_WORLD, &_rank);
}

void Communication::finalize() { MPI_Finalize(); }

void Communication::communicate(Fields &field) {}

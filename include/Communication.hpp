#include <iostream>
#include <iterator>
#include <mpi.h>

#include "Fields.hpp"

class Communication {
  private:
    static MPI_Comm _communicator;

  public:
    static int _rank;
    static int _size;

    static void init_parallel(int *argc, char ***argv);

    static void finalize();

    static void communicate(Fields &field);

    template <typename Iterator> static double reduce_min(Iterator begin, Iterator end) {
        std::size_t count = (end - begin) / sizeof(double) + 1;
        double min;
        MPI_Allreduce(begin, &min, count, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    }

    template <typename Iterator> static double reduce_sum(Iterator begin, Iterator end) {
        std::size_t count = (end - begin) / sizeof(double) + 1;
        double min;
        MPI_Allreduce(begin, &min, count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
};

template <typename... T> void print(T... args) {
    if (Communication::_rank == 0) (std::cout << ... << args);
}

template <typename... T> void eprint(T... args) {
    if (Communication::_rank == 0) (std::cerr << ... << args);
}

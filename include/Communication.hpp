#include <array>
#include <iostream>
#include <iterator>
#include <mpi.h>

#include "Fields.hpp"

/**
 * @brief Class to control MPI statically.
 *
 */
class Communication {
  private:
    /// Cartesian grid communicator
    static MPI_Comm _communicator;
    /// Total number of processors
    static int _size;
    /// Rank of the current processor
    static int _rank;
    /// Cartesian coordinates of the current processor
    static std::array<int, 2> _coords;

  public:
    static int size();

    static int rank();

    static int coord(int i);

    static void init_parallel(int *argc, char ***argv);

    static void finalize();

    static void communicate(Fields &field);

    template <typename Iterator> static double reduce_min(Iterator begin, Iterator end) {
        std::size_t count = (end - begin) / sizeof(double) + 1;
        double min;
        MPI_Allreduce(begin, &min, count, MPI_DOUBLE, MPI_MIN, _communicator);
    }

    template <typename Iterator> static double reduce_sum(Iterator begin, Iterator end) {
        std::size_t count = (end - begin) / sizeof(double) + 1;
        double min;
        MPI_Allreduce(begin, &min, count, MPI_DOUBLE, MPI_SUM, _communicator);
    }
};

template <typename... T> void print(T... args) {
    if (Communication::rank() == 0) (std::cout << ... << args);
}

template <typename... T> void print_all(T... args) { (std::cout << ... << args); }

template <typename... T> void eprint(T... args) {
    if (Communication::rank() == 0) (std::cerr << ... << args);
}

template <typename... T> void eprint_all(T... args) { (std::cerr << ... << args); }

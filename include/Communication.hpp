#pragma once

#include <array>
#include <iostream>
#include <iterator>
#include <mpi.h>

#include "Datastructures.hpp"
#include "Enums.hpp"

class Grid;

/**
 * @brief Class to control MPI statically.
 *
 */
class Communication {
  private:
    static bool _use_mpi;
    /// Cartesian grid communicator
    static MPI_Comm _communicator;
    /// Total number of processors
    static int _size;
    /// Rank of the current processor
    static int _rank;
    /// Number of processes in each dimension
    static std::array<int, 2> _dims;
    /// Cartesian coordinates of the current processor
    static std::array<int, 2> _coords;

    static void send_data_side(Grid &grid, border_position direction);
    static void send_data_corner(Grid &grid, border_position direction1, border_position direction2);
    static void write_recv_data_side(Grid &grid, Matrix<double> &matrix);
    static void write_recv_data_corner(Grid &grid, Matrix<double> &matrix);

  public:
    /// Getter of total number of processors
    static int size();

    /// Getter of rank of current processor
    static int rank();

    /// Getter of number of processors in the ith dimension
    static int dim(int i);

    /// Getter of ith cartesian coordinate of current processor
    static int coord(int i);

    /// Whether to use MPI
    static bool use_mpi();

    /**
     * @brief Check whether the given position is a border to the
     * grid of a different processor or not.
     *
     * @param[in] border position where fluid cell exists
     * @param[out] whether the given position is border or not
     */
    static bool is_border(border_position position);

    /**
     * @brief Initialize without MPI.
     */
    static void init_serial();

    /**
     * @brief Initialize MPI.
     *
     * @param argc number of command line arguments
     * @param argv command line arguments
     */
    static void init_parallel(int *argc, char ***argv, int iproc, int jproc);

    /**
     * @brief Finalize MPI.
     */
    static void finalize();

    /**
     * @brief Communicate between MPI processes, synchronizing the borders of the fields.
     *
     * @param field field of the current process
     */
    static void communicate(Grid &grid, Matrix<double> &matrix);

    /**
     * @brief Find the minimum value in `buffer` over all processes.
     *
     * @param buffer pointer to the buffer containing the values
     * @param count how many elements the buffer contains
     * @return minimum value
     */
    template <std::size_t N> static std::array<double, N> reduce_min(std::array<double, N> buffer) {
        if (Communication::size() <= 1) return buffer;

        std::array<double, N> recv_buffer = buffer;
        MPI_Allreduce(buffer.data(), recv_buffer.data(), N, MPI_DOUBLE, MPI_MIN, _communicator);
        return recv_buffer;
    }

    /**
     * @brief Find the sum over all values in `buffer` over all processes.
     *
     * @param buffer pointer to the buffer containing the values
     * @param count how many elements the buffer contains
     * @return sum
     */
    template <std::size_t N> static std::array<double, N> reduce_sum(std::array<double, N> buffer) {
        if (Communication::size() <= 1) return buffer;

        std::array<double, N> recv_buffer = buffer;
        MPI_Allreduce(buffer.data(), recv_buffer.data(), N, MPI_DOUBLE, MPI_SUM, _communicator);
        return recv_buffer;
    }
};

/// Print the arguments to stdout on only one MPI process.
template <typename... T> void print(T... args) {
    if (Communication::rank() == 0) (std::cout << ... << args);
}

/// Print the arguments to stdout on only one MPI process.
template <typename... T> void println(T... args) {
    if (Communication::rank() == 0) {
        (std::cout << ... << args);
        std::cout << std::endl;
    }
}

/// Print the arguments to stdout on all MPI processes.
template <typename... T> void print_all(T... args) { (std::cout << ... << args); }

/// Print the arguments to stdout on all MPI processes.
template <typename... T> void println_all(T... args) {
    (std::cout << ... << args);
    std::cout << std::endl;
}

/// Print the arguments to stderr on only one MPI process.
template <typename... T> void eprint(T... args) {
    if (Communication::rank() == 0) (std::cerr << ... << args);
}

/// Print the arguments to stderr on only one MPI process.
template <typename... T> void eprintln(T... args) {
    if (Communication::rank() == 0) {
        (std::cerr << ... << args);
        std::cerr << std::endl;
    }
}

/// Print the arguments to stderr on all MPI processes.
template <typename... T> void eprint_all(T... args) { (std::cerr << ... << args); }
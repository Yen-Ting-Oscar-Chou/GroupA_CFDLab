#pragma once
#include "Enums.hpp"
#include <mpi.h>

/**
 * @brief Data structure that holds geometrical information
 * necessary for decomposition.
 *
 */
struct Domain {
    /// Local minimum x index including ghost cells
    int iminb{-1};
    /// Local maximum x index including ghost cells
    int imaxb{-1};

    /// Local minimum y index including ghost cells
    int jminb{-1};
    /// Local maximum y index including ghost cells
    int jmaxb{-1};

    /// Cell length
    double dx{-1.0};
    /// Cell height
    double dy{-1.0};

    /// Local number of cells in x direction, excluding ghost cells
    int size_x{-1};
    /// Local number of cells in y direction, excluding ghost cells
    int size_y{-1};

    /// Number of cells in x direction, not-decomposed
    int domain_imax{-1};
    /// Number of cells in y direction, not-decomposed
    int domain_jmax{-1};
};

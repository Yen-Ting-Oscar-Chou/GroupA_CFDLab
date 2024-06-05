#pragma once

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "Cell.hpp"
#include "Communication.hpp"
#include "Datastructures.hpp"
#include "Domain.hpp"
#include "Enums.hpp"

/**
 * @brief Data structure holds cells and related sub-containers
 *
 */
class Grid {
  public:
    Grid() = default;

    /**
     * @brief Constructor for the Grid
     *
     * @param[in] geom_name geometry file name
     * @param[in] domain struct storing geometry information
     *
     */
    Grid(std::string geom_name, Domain &domain);

    /// index based cell access
    Cell cell(int i, int j) const;

    /// access number of cells in x direction
    int size_x() const;
    /// access number of cells in y direction
    int size_y() const;

    /// access number of cells in x direction excluding ghost cells
    const Domain &domain() const;

    /// access cell size in x-direction
    double dx() const;
    /// access cell size in y-direction
    double dy() const;

    /**
     * @brief Access fluid cells
     *
     * @param[out] vector of fluid cells
     */
    const std::vector<Cell *> &fluid_cells() const;

    /**
     * @brief Access inflow cells
     *
     * @param[out] vector of fluid cells
     */
    const std::vector<Cell *> &inflow_cells() const;

    /**
     * @brief Access outflow cells
     *
     * @param[out] vector of fluid cells
     */
    const std::vector<Cell *> &outflow_cells() const;

    /**
     * @brief Access moving wall cells
     *
     * @param[out] vector of moving wall cells
     */
    const std::vector<Cell *> &moving_wall_cells() const;

    /**
     * @brief Access fixed wall cells
     *
     * @param[out] vector of fixed wall cells
     */
    const std::vector<Cell *> &fixed_wall_cells() const;

    std::vector<double> &neighbor_send(border_position direction);
    std::vector<double> &neighbor_recv(border_position direction);
    double &neighbor_corner_send(border_position direction1, border_position direction2);
    double &neighbor_corner_recv(border_position direction1, border_position direction2);

  private:
    /**@brief Default lid driven cavity case generator
     *
     * This function creates default lid driven cavity
     * case without need for a pgm file
     */
    void build_lid_driven_cavity();

    /// Build cell data structures with given geometrical data
    void assign_cell_types(std::vector<std::vector<int>> &geometry_data);
    /// Extract geometry from pgm file and create geometrical data
    void parse_geometry_file(std::string filedoc, std::vector<std::vector<int>> &geometry_data);

    /// Actual matrix of all cells (including ghost cells)
    Matrix<Cell> _cells;
    /// Vector of pointers to all fluid cells
    std::vector<Cell *> _fluid_cells;
    /// Vector of pointers to all inflow cells
    std::vector<Cell *> _inflow_cells;
    /// Vector of pointers to all outflow cells
    std::vector<Cell *> _outflow_cells;
    /// Vector of pointers to all cells belonging to fixed walls
    std::vector<Cell *> _fixed_wall_cells;
    /// Vector of pointers to all cells belonging to moving walls
    std::vector<Cell *> _moving_wall_cells;

    /// Vectors of values to be shared between processors
    std::vector<double> _left_neighbor_send, _right_neighbor_send, _top_neighbor_send, _bottom_neighbor_send;
    std::vector<double> _left_neighbor_recv, _right_neighbor_recv, _top_neighbor_recv, _bottom_neighbor_recv;
    double _top_left_send, _top_right_send, _bottom_left_send, _bottom_right_send;
    double _top_left_recv, _top_right_recv, _bottom_left_recv, _bottom_right_recv;

    /// Domain object holding geometrical information
    Domain _domain;
};
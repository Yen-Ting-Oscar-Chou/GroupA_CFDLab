#pragma once

#include <vector>

#include "Cell.hpp"
#include "Fields.hpp"

/**
 * @brief Abstract of boundary conditions.
 *
 * This class patches the physical values to the given field.
 */
class Boundary {
  public:
    /**
     * @brief Method to patch the velocity boundary conditions to the given field.
     *
     * @param[in] Field to be applied
     */
    virtual void applyVelocity(Fields &field) = 0;

    /**
     * @brief Method to patch the pressure boundary conditions to the given field.
     *
     * @param[in] Field to be applied
     */
    virtual void applyPressure(Fields &field) = 0;

    /**
     * @brief Method to patch the flux (F & G) boundary conditions to the given field.
     *
     * @param[in] Field to be applied
     */
    virtual void applyFlux(Fields &field);

    virtual ~Boundary() = default;

  protected:
    Boundary(std::vector<Cell *> cells);
    std::vector<Cell *> _cells;

    static void applyPressureNeumann(std::vector<Cell *> &cells, Fields &field);
};

/**
 * @brief Abstract of boundary conditions.
 *
 * This class patches the physical values to the given field.
 */
class TemperatureBoundary : public Boundary {
  public:
    /**
     * @brief Method to patch the temperature boundary conditions to the given field.
     *
     * @param[in] Field to be applied
     */
    virtual void applyTemperature(Fields &field);

    virtual ~TemperatureBoundary() = default;

  protected:
    std::map<int, double> _wall_temperature;

    TemperatureBoundary(std::vector<Cell *> cells);
    TemperatureBoundary(std::vector<Cell *> cells, std::map<int, double> _wall_temperature);

    void applyTemperatureDirichlet(Fields &field, Cell *cell);
    static void applyTemperatureNeumann(Fields &field, Cell *cell);
};

/**
 * @brief Fixed wall boundary condition for the outer boundaries of the domain.
 * Dirichlet for velocities, which is zero, Neumann for pressure
 */
class FixedWallBoundary : public TemperatureBoundary {
  public:
    FixedWallBoundary(std::vector<Cell *> cells);
    FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature);
    ~FixedWallBoundary() override = default;
    void applyVelocity(Fields &field) override;
    void applyPressure(Fields &field) override;
};

/**
 * @brief Moving wall boundary condition for the outer boundaries of the domain.
 * Dirichlet for velocities for the given velocity parallel to the fluid,
 * Neumann for pressure
 */
class MovingWallBoundary : public TemperatureBoundary {
  public:
    MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity);
    MovingWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_velocity,
                       std::map<int, double> wall_temperature);
    ~MovingWallBoundary() override = default;
    void applyVelocity(Fields &field) override;
    void applyPressure(Fields &field) override;

  private:
    std::map<int, double> _wall_velocity;
};

/**
 * @brief Inflow boundary condition for the outer boundaries of the domain.
 * Dirichlet for velocities for the given velocity orthogonal to the fluid,
 * Neumann for pressure
 */
class InflowBoundary : public TemperatureBoundary {
  public:
    InflowBoundary(std::vector<Cell *> cells, double uin, double vin);
    InflowBoundary(std::vector<Cell *> cells, double uin, double vin, std::map<int, double> wall_temperature);
    ~InflowBoundary() override = default;
    void applyVelocity(Fields &field) override;
    void applyPressure(Fields &field) override;

  private:
    double _uin;
    double _vin;
};

/**
 * @brief Outflow boundary condition for the outer boundaries of the domain.
 * Neumann for velocities for the given velocity orthogonal to the fluid,
 * Dirichlet for pressure
 */
class OutflowBoundary : public Boundary {
  public:
    OutflowBoundary(std::vector<Cell *> cells);
    ~OutflowBoundary() override = default;
    void applyVelocity(Fields &field) override;
    void applyPressure(Fields &field) override;
};

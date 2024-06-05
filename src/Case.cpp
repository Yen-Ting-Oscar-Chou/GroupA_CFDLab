#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

namespace filesystem = std::filesystem;

#include <vtkCellData.h>
#include <vtkDoubleArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkStructuredGridWriter.h>
#include <vtkTuple.h>

#include "Case.hpp"
#include "Communication.hpp"
#include "Enums.hpp"

Case::Case(std::string file_name, int argn, char **args) {
    // Read input parameters
    const int MAX_LINE_LENGTH = 1024;
    std::ifstream file(file_name);
    double nu{};                       /* viscosity */
    double UI{};                       /* velocity x-direction */
    double VI{};                       /* velocity y-direction */
    double UIN{};                      /* inlet velocity x-direction */
    double VIN{};                      /* inlet velocity y-direction */
    double PI{};                       /* pressure */
    double TI{};                       /* temperature */
    double GX{};                       /* gravitation x-direction */
    double GY{};                       /* gravitation y-direction */
    double xlength{};                  /* length of the domain x-dir. */
    double ylength{};                  /* length of the domain y-dir. */
    double dt{};                       /* time step */
    int imax{};                        /* number of cells x-direction */
    int jmax{};                        /* number of cells y-direction */
    bool mpi{};                        /* whether to use MPI */
    int iproc{};                       /* number of processors x-direction */
    int jproc{};                       /* number of processors y-direction */
    double gamma{};                    /* uppwind differencing factor */
    double omg{};                      /* relaxation factor */
    double tau{};                      /* safety factor for time step */
    int itermax{};                     /* max. number of iterations for pressure per time step */
    double eps{};                      /* accuracy bound for pressure */
    bool energy_eq{};                  /* whether to use the energy equation */
    double alpha{};                    /* thermal diffusivity */
    double beta{};                     /* thermal extension coefficient */
    int num_walls{};                   /* number of walls */
    std::map<int, double> wall_temp{}; /* wall temperatures */

    if (file.is_open()) {

        std::string var;
        while (!file.eof() && file.good()) {
            file >> var;
            if (var[0] == '#') { /* ignore comment line*/
                file.ignore(MAX_LINE_LENGTH, '\n');
            } else {
                if (var == "xlength") file >> xlength;
                if (var == "ylength") file >> ylength;
                if (var == "nu") file >> nu;
                if (var == "t_end") file >> _t_end;
                if (var == "dt") file >> dt;
                if (var == "omg") file >> omg;
                if (var == "eps") file >> eps;
                if (var == "tau") file >> tau;
                if (var == "gamma") file >> gamma;
                if (var == "alpha") file >> alpha;
                if (var == "beta") file >> beta;
                if (var == "dt_value") file >> _output_freq;
                if (var == "UI") file >> UI;
                if (var == "VI") file >> VI;
                if (var == "UIN") file >> UIN;
                if (var == "VIN") file >> VIN;
                if (var == "GX") file >> GX;
                if (var == "GY") file >> GY;
                if (var == "PI") file >> PI;
                if (var == "TI") file >> TI;
                if (var == "itermax") file >> itermax;
                if (var == "imax") file >> imax;
                if (var == "jmax") file >> jmax;
                if (var == "mpi") {
                    std::string temp{};
                    file >> temp;
                    if (temp == "on" || temp == "true") {
                        mpi = true;
                    } else {
                        mpi = false;
                    }
                }
                if (var == "iproc") file >> iproc;
                if (var == "jproc") file >> jproc;
                if (var == "geo_file") file >> _geom_name;
                if (var == "num_walls") file >> num_walls;
                if (var == "energy_eq") {
                    std::string temp{};
                    file >> temp;
                    if (temp == "on" || temp == "true") {
                        energy_eq = true;
                    } else {
                        energy_eq = false;
                    }
                }
                if (var.rfind("wall_temp_", 0) == 0) {
                    int num = stoi(var.substr(10));
                    file >> wall_temp[num];
                }
            }
        }
    }
    file.close();

    if (mpi) {
        Communication::init_parallel(&argn, &args, iproc, jproc);
    } else {
        Communication::init_serial();
    }

    println("Using configuration file ", file_name, "...");

    if (Communication::size() > 1) {
        println("Using ", Communication::size(), " MPI processes with dimensions (", Communication::dim(0), ", ",
                Communication::dim(1), ").");
    }

    std::map<int, double> wall_vel;
    if (_geom_name == "NONE") {
        println("No geometry file specified. Using lid-driven cavity.");
        wall_vel.insert(std::pair<int, double>(LidDrivenCavity::moving_wall_id, LidDrivenCavity::wall_velocity));
    } else {
        println("Reading geometry file ", _geom_name, "...");
    }

    // Set file names for geometry file and output directory
    set_file_names(file_name);

    // Build up the domain
    Domain domain;
    domain.dx = xlength / static_cast<double>(imax);
    domain.dy = ylength / static_cast<double>(jmax);
    domain.domain_imax = imax;
    domain.domain_jmax = jmax;
    build_domain(domain, imax, jmax);

    _grid = Grid(_geom_name, domain);
    _field = Fields(nu, alpha, beta, GX, GY, dt, tau, _grid.domain().size_x, _grid.domain().size_y, energy_eq, UI, VI,
                    PI, TI);

    if (dt == 0.) {
        println("Using variable time stepping.");
    } else {
        println("Using time step ", dt, ".");
    }

    _discretization = Discretization(domain.dx, domain.dy, gamma);
    _pressure_solver = std::make_unique<SOR>(omg, itermax, eps);

    // Construct boundaries
    if (not _grid.inflow_cells().empty()) {
        _boundaries.push_back(std::make_unique<InflowBoundary>(_grid.inflow_cells(), UIN, VIN));
    }
    if (not _grid.outflow_cells().empty()) {
        _boundaries.push_back(std::make_unique<OutflowBoundary>(_grid.outflow_cells()));
    }
    if (not _grid.moving_wall_cells().empty()) {
        _boundaries.push_back(std::make_unique<MovingWallBoundary>(_grid.moving_wall_cells(), wall_vel, wall_temp));
    }
    if (not _grid.fixed_wall_cells().empty()) {
        _boundaries.push_back(std::make_unique<FixedWallBoundary>(_grid.fixed_wall_cells(), wall_temp));
    }

    print("\n");
}

void Case::set_file_names(std::string file_name) {
    std::string temp_dir;
    bool case_name_flag = true;
    bool prefix_flag = false;

    for (int i = file_name.size() - 1; i > -1; --i) {
        if (file_name[i] == '/') {
            case_name_flag = false;
            prefix_flag = true;
        }
        if (case_name_flag) {
            _case_name.push_back(file_name[i]);
        }
        if (prefix_flag) {
            _prefix.push_back(file_name[i]);
        }
    }

    for (int i = file_name.size() - _case_name.size() - 1; i > -1; --i) {
        temp_dir.push_back(file_name[i]);
    }

    std::reverse(_case_name.begin(), _case_name.end());
    std::reverse(_prefix.begin(), _prefix.end());
    std::reverse(temp_dir.begin(), temp_dir.end());

    _case_name.erase(_case_name.size() - 4);
    _dict_name = temp_dir;
    _dict_name.append(_case_name);
    _dict_name.append("_Output");

    if (_geom_name.compare("NONE") != 0) {
        _geom_name = _prefix + _geom_name;
    }

    // Create output directory
    filesystem::path folder(_dict_name);
    try {
        filesystem::create_directory(folder);
    } catch (const std::exception &e) {
        eprintln("Output directory ", folder, " could not be created.");
        eprintln("Make sure that you have write permissions to the corresponding location");
    }
}

/**
 * This function is the main simulation loop. In the simulation loop, following steps are required
 * - Calculate and apply velocity boundary conditions for all the boundaries in _boundaries container
 *   using applyVelocity() member function of Boundary class DONE
 * - Calculate fluxes (F and G) using calculate_fluxes() member function of Fields class.
 *   Flux consists of diffusion and convection part, which are located in Discretization class DONE
 * - Apply Flux boundary conditions using applyFlux() DONE
 * - Calculate right-hand-side of PPE using calculate_rs() member function of Fields class DONE
 * - Iterate the pressure poisson equation until the residual becomes smaller than the desired tolerance
 *   or the maximum number of the iterations are performed using solve() member function of PressureSolver DONE
 * - Update pressure boundary conditions after each iteration of the SOR solver Done
 * - Calculate the velocities u and v using calculate_velocities() member function of Fields class DONE
 * - calculate the maximal timestep size for the next iteration using calculate_dt() member function of Fields class
 * DONE
 * - Write vtk files using output_vtk() function DONE
 *
 * Please note that some classes such as PressureSolver, Boundary are abstract classes which means they only provide the
 * interface and/or common functions. You need to define functions with individual functionalities in inherited
 * classes such as MovingWallBoundary class.
 *
 * For information about the classes and functions, you can check the header files.
 */
void Case::simulate() {
    double t = 0.0;
    double dt = _field.dt();
    bool variable = dt == 0.;
    int timestep = 0;
    double output_counter = _output_freq;
    int num_max_iter = 0;

    println("Progress:");

    while (t < _t_end) {
        // Variable time step
        // If user chose 0, use dynamic time stepping
        if (variable) dt = _field.calculate_dt(_grid);

        // Set boundary conditions
        for (auto &boundary : _boundaries)
            boundary->applyVelocity(_field);

        // Calculate temperatures
        if (_field.energy_eq()) {
            for (auto &boundary : _boundaries)
                if (auto *temperature_boundary = dynamic_cast<TemperatureBoundary *>(&*boundary)) {
                    temperature_boundary->applyTemperature(_field);
                };
            _field.calculate_temperatures(_grid);
        }

        // Calculate fluxes
        _field.calculate_fluxes(_grid);
        for (auto &boundary : _boundaries)
            boundary->applyFlux(_field);

        // Calculate RHS of pressure equation
        _field.calculate_rs(_grid);

        // Solve Poisson equation
        bool reached_tolerance = _pressure_solver->solve(_field, _grid, _boundaries);
        if (!reached_tolerance) num_max_iter++;

        _field.calculate_velocities(_grid);

        if (t >= output_counter) {
            output_vtk(timestep, Communication::rank());
            print(100 * t / _t_end, "% done");
            if (variable) {
                print(" (dt = ", dt, ")");
            }
            println();
            output_counter += _output_freq;
        }

        // Update time
        t += dt;
        timestep++;

        //if (Communication::rank() == 2) {
        //    println_all("Rank 2: p = ", _field.p(0, _grid.size_y() + 1));
        //} else if (Communication::rank() == 1) {
        //    println_all("Rank 1: p = ", _field.p(_grid.size_x(), 1));
        //}
    }

    println("Done.\n\nSummary:");
    println("Number of iterations: ", timestep);
    println("Number of non-convergent Poisson solutions: ", num_max_iter, " (",
            100. * static_cast<double>(num_max_iter) / timestep, "%)");

    if (Communication::size() > 1) Communication::finalize();
}

void Case::output_vtk(int timestep, int my_rank) {
    // TODO: Don't write ghost cells

    // Create a new structured grid
    vtkSmartPointer<vtkStructuredGrid> structuredGrid = vtkSmartPointer<vtkStructuredGrid>::New();

    // Create grid
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();

    double dx = _grid.dx();
    double dy = _grid.dy();

    double x = _grid.domain().iminb * dx;
    double y = _grid.domain().jminb * dy;

    y += dy;
    x += dx;

    double z = 0;
    for (int col = 0; col < _grid.domain().size_y + 1; col++) {
        x = _grid.domain().iminb * dx;
        { x += dx; }
        for (int row = 0; row < _grid.domain().size_x + 1; row++) {
            points->InsertNextPoint(x, y, z);
            x += dx;
        }
        y += dy;
    }

    // Specify the dimensions of the grid
    structuredGrid->SetDimensions(_grid.domain().size_x + 1, _grid.domain().size_y + 1, 1);
    structuredGrid->SetPoints(points);

    // Pressure Array
    vtkSmartPointer<vtkDoubleArray> Pressure = vtkSmartPointer<vtkDoubleArray>::New();
    Pressure->SetName("pressure");
    Pressure->SetNumberOfComponents(1);

    // Velocity Array for cell data
    vtkSmartPointer<vtkDoubleArray> Velocity = vtkSmartPointer<vtkDoubleArray>::New();
    Velocity->SetName("velocity");
    Velocity->SetNumberOfComponents(3);

    // Temperature Array
    vtkSmartPointer<vtkDoubleArray> Temperature = vtkSmartPointer<vtkDoubleArray>::New();
    Temperature->SetName("temperature");
    Temperature->SetNumberOfComponents(1);

    // Temp Velocity
    float vel[3];
    vel[2] = 0; // Set z component to 0

    // Print pressure, velocity and temperature from bottom to top
    for (int j = 1; j < _grid.domain().size_y + 1; j++) {
        for (int i = 1; i < _grid.domain().size_x + 1; i++) {
            double pressure = _field.p(i, j);
            Pressure->InsertNextTuple(&pressure);

            vel[0] = (_field.u(i - 1, j) + _field.u(i, j)) * 0.5;
            vel[1] = (_field.v(i, j - 1) + _field.v(i, j)) * 0.5;
            Velocity->InsertNextTuple(vel);

            double temperature = _field.t(i, j);
            Temperature->InsertNextTuple(&temperature);
        }
    }

    // Velocity Array for point data
    vtkSmartPointer<vtkDoubleArray> VelocityPoints = vtkSmartPointer<vtkDoubleArray>::New();
    VelocityPoints->SetName("velocity");
    VelocityPoints->SetNumberOfComponents(3);

    // Print Velocity from bottom to top
    for (int j = 0; j < _grid.domain().size_y + 1; j++) {
        for (int i = 0; i < _grid.domain().size_x + 1; i++) {
            vel[0] = (_field.u(i, j) + _field.u(i, j + 1)) * 0.5;
            vel[1] = (_field.v(i, j) + _field.v(i + 1, j)) * 0.5;
            VelocityPoints->InsertNextTuple(vel);
        }
    }

    // Add Pressure to Structured Grid
    structuredGrid->GetCellData()->AddArray(Pressure);

    // Add Velocity to Structured Grid
    structuredGrid->GetCellData()->AddArray(Velocity);
    structuredGrid->GetPointData()->AddArray(VelocityPoints);

    // Add Temperature to Structured Grid
    if (_field.energy_eq()) {
        structuredGrid->GetCellData()->AddArray(Temperature);
    }

    // Blank wall cells
    for (int j = 0; j < _grid.domain().size_y; j++) {
        for (int i = 0; i < _grid.domain().size_x; i++) {
            auto size_x = _grid.domain().size_x;

            if (_grid.cell(i + 1, j + 1).type() != cell_type::FLUID) {
                structuredGrid->BlankCell(j * size_x + i);
            }
        }
    }

    // Write Grid
    vtkSmartPointer<vtkStructuredGridWriter> writer = vtkSmartPointer<vtkStructuredGridWriter>::New();

    // Create Filename
    std::string outputname =
        _dict_name + '/' + _case_name + "_" + std::to_string(my_rank) + "." + std::to_string(timestep) + ".vtk";

    writer->SetFileName(outputname.c_str());
    writer->SetInputData(structuredGrid);
    writer->Write();
}

void Case::build_domain(Domain &domain, int imax_domain, int jmax_domain) {
    auto local_imax = imax_domain / Communication::dim(0);
    if (Communication::coord(0) == Communication::dim(0) - 1) {
        local_imax += imax_domain % Communication::dim(0);
    }
    auto local_jmax = jmax_domain / Communication::dim(1);
    if (Communication::coord(1) == Communication::dim(1) - 1) {
        local_jmax += jmax_domain % Communication::dim(1);
    }

    domain.iminb = imax_domain / Communication::dim(0) * Communication::coord(0);
    domain.jminb = jmax_domain / Communication::dim(1) * Communication::coord(1);
    domain.imaxb = domain.iminb + local_imax + 2;
    domain.jmaxb = domain.jminb + local_jmax + 2;
    domain.size_x = local_imax;
    domain.size_y = local_jmax;
}

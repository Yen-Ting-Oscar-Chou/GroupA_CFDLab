#include <cmath>
#include <math.h>
//for testing and doing outputs
#include <chrono>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <thread>
//
#include "Communication.hpp"
#include "PressureSolver.hpp"

SOR::SOR(double omega, int max_iter, double tolerance) : _omega(omega), _max_iter(max_iter), _tolerance(tolerance) {}

bool SOR::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    double n_cells_loc = grid.fluid_cells().size();
    double n_cells = Communication::reduce_sum(std::array{n_cells_loc})[0];
    double dx = grid.dx();
    double dy = grid.dy();

    double coeff = _omega / (2.0 * (1.0 / (dx * dx) + 1.0 / (dy * dy))); // = _omega * h^2 / 4.0, if dx == dy == h
    double res = 0.0;
    
    //test
    int y_slice = grid.size_y();
    auto now = std::chrono::system_clock::now();
    auto now_c = std::chrono::system_clock::to_time_t(now);
    std::tm now_tm = *std::localtime(&now_c);
    std::stringstream filename;
    filename << "sor_initial_rs_slice_" << std::put_time(&now_tm, "%Y%m%d_%H%M%S") << ".txt";
    std::ofstream outFileInitial(filename.str());
    for (int i = 1; i <= grid.size_x(); i++) {
        outFileInitial << field.rs(i, y_slice) << std::endl;
    }
    //_max_iter changed to get converged output for testing against fft
    _max_iter = 10000;
    //println("(0, 0) rhs value: ", field.rs(1, 1));
    
    for (int n = 0; n < _max_iter; n++) {
        // Apply pressure boundary conditions
        for (auto &boundary : boundaries) {
            boundary->applyPressure(field);
        }

        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();

            field.p(i, j) = (1.0 - _omega) * field.p(i, j) +
                            coeff * (Discretization::sor_helper(field.p_matrix(), i, j) - field.rs(i, j));
        }

        Communication::communicate(grid, field.p_matrix());

        double rloc = 0.0;
        for (auto currentCell : grid.fluid_cells()) {
            int i = currentCell->i();
            int j = currentCell->j();
            double val = Discretization::laplacian(field.p_matrix(), i, j) - field.rs(i, j);
            rloc += (val * val);
        }

        auto res_glob = Communication::reduce_sum(std::array{rloc})[0];
        res = std::sqrt(res_glob / n_cells);

        // Stop if desired tolerance reached
        _tolerance = 1e-6;
        if (res < _tolerance) {
            
            //write output to file to check input vs output
            std::stringstream filename_out;
            filename_out << "sor_transformed_p_slice_" << std::put_time(&now_tm, "%Y%m%d_%H%M%S") << ".txt";
            std::ofstream outFileTransformed(filename_out.str());
            for (int i = 1; i <= grid.size_x(); i++) {
                outFileTransformed << field.p(i, y_slice) << std::endl;
            }
            outFileTransformed.close();
            println("sor converged");
            double p_sum = 0.0;
            for (int j = 0; j < grid.size_y(); j++) {
                for (int i = 0; i < grid.size_x(); i++) {
                    p_sum += field.p(i + 1, j + 1);
                }
            }
            //println("sor p sum: ", p_sum);
            std::this_thread::sleep_for(std::chrono::milliseconds(5000));
            
            break;
        }
    }
    
    //write output to file to check input vs output
    std::stringstream filename_out;
    filename_out << "sor_transformed_p_slice_" << std::put_time(&now_tm, "%Y%m%d_%H%M%S") << ".txt";
    std::ofstream outFileTransformed(filename_out.str());
    for (int i = 1; i <= grid.size_x(); i++) {
        outFileTransformed << field.p(i, y_slice) << std::endl;
    }
    outFileTransformed.close();
    println("sor did not converge");
    std::this_thread::sleep_for(std::chrono::milliseconds(5000));
    
    return res < _tolerance;
}

CG::CG(const Grid &grid, int max_iter, double tolerance) : _max_iter(max_iter), _tolerance(tolerance) {
    // TODO: Remove 2, change indexing
    _r = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _r_old = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _d = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
    _z = Matrix<double>(grid.size_x() + 2, grid.size_y() + 2);
}

bool CG::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    // for now: x0 = 0
    double n_cells_loc = grid.fluid_cells().size();
    double n_cells = Communication::reduce_sum(std::array{n_cells_loc})[0];
    double res = 0.;
    double alpha = 0.;
    double beta = 0.;

    // Apply pressure boundary conditions
    for (auto &boundary : boundaries) {
        boundary->applyPressure(field);
    }

    for (auto cell : grid.fluid_cells()) {
        auto i = cell->i();
        auto j = cell->j();

        // r_0 = b - A * x_0
        _r_old(i, j) = field.rs(i, j) - Discretization::laplacian(field.p_matrix(), i, j);
        // d_0 = r_0
        _d(i, j) = _r_old(i, j);
    }

    for (int n = 0; n < _max_iter; n++) {
        Communication::communicate(grid, _d);

        double alpha_num = 0.;
        double alpha_den = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // z_k = A * d_k
            _z(i, j) = Discretization::laplacian(_d, i, j);
            // alpha = r_k^2 / (d_k * z_k)
            alpha_num += _r_old(i, j) * _r_old(i, j);
            alpha_den += _d(i, j) * _z(i, j);
        }
        auto alpha_vals = Communication::reduce_sum(std::array{alpha_num, alpha_den});
        alpha_num = alpha_vals.at(0);
        alpha_den = alpha_vals.at(1);
        alpha = alpha_num / alpha_den;

        double res_sq_loc = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // x_(k+1) = x_k + alpha * d_k
            field.p(i, j) += alpha * _d(i, j);
            // r_(k+1) = r_k - alpha * z_k
            _r(i, j) = _r_old(i, j) - alpha * _z(i, j);
            res_sq_loc += _r(i, j) * _r(i, j);
        }
        double res_glob = Communication::reduce_sum(std::array{res_sq_loc})[0];
        res = std::sqrt(res_glob / n_cells);

        if (res < _tolerance) {
            //println("(50, 50) solved p value: ", field.p(50, 50));
            break;
        }
        double beta_num = 0.;
        double beta_den = 0.;
        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // beta = r_(k+1)^2 / r_k^2
            beta_num += _r(i, j) * _r(i, j);
            beta_den += _r_old(i, j) * _r_old(i, j);
        }
        auto beta_vals = Communication::reduce_sum(std::array{beta_num, beta_den});
        beta_num = beta_vals.at(0);
        beta_den = beta_vals.at(1);
        beta = beta_num / beta_den;

        for (auto cell : grid.fluid_cells()) {
            auto i = cell->i();
            auto j = cell->j();

            // d_(k+1) = r_(k+1) + beta * d_k
            _d(i, j) = _r(i, j) + beta * _d(i, j);
        }

        _r_old = _r;
    }

    Communication::communicate(grid, field.p_matrix());
    //println("p(49, 49) solved p value: ", field.p(50, 50));
    return res < _tolerance;
}

FFT::FFT(Grid &grid) {
    auto x_len = grid.size_x();
    auto y_len = grid.size_y();
    _fft = Matrix<long double>(x_len, y_len);
    _planf = fftwl_plan_r2r_2d(x_len, y_len, _fft.data(), _fft.data(), FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
    _planb = fftwl_plan_r2r_2d(x_len, y_len, _fft.data(), _fft.data(), FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);
}

FFT::~FFT() {
    fftwl_destroy_plan(_planf);
    fftwl_destroy_plan(_planb);    
}

bool FFT::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {
    
    //output file timestamp for naming
    auto now = std::chrono::system_clock::now();
    auto now_c = std::chrono::system_clock::to_time_t(now);
    std::tm now_tm = *std::localtime(&now_c);

    for (auto &boundary : boundaries) {
        boundary->applyPressure(field);
    }
    
    //write output to file to check input vs output
    int y_slice = grid.size_y();
    
    std::stringstream filename;
    filename << "fft_initial_rs_slice_" << std::put_time(&now_tm, "%Y%m%d_%H%M%S") << ".txt";
    std::ofstream outFileInitial(filename.str());
    for (int i = 1; i <= grid.size_x(); i++) {
        outFileInitial << field.rs(i, y_slice) << std::endl;
    }
    outFileInitial.close();
    
    //initialize _fft matrix with rs values
    for (int j = 0; j < grid.size_y(); j++) {
        for (int i = 0; i < grid.size_x(); i++) {
            _fft(i, j) = field.rs(i + 1, j + 1);
        }
    }

    //TODO: try using "new-array execute" instead of "execute" to reuse the same MEASURED plan,
    //for better performance
    fftwl_execute(_planf);
    
    long double Lx = grid.dx() * grid.size_x(); // local x grid length
    long double Ly = grid.dy() * grid.size_y(); // local y grid length
    long double k1;
    long double k2;
    long double denominator;
    for (int j = 0; j < grid.size_y(); j++) {
        for (int i = 0; i < grid.size_x(); i++) {
            k1 = - M_PI * M_PI * i * i / (Lx * Lx);
            k2 = - M_PI * M_PI * j * j / (Ly * Ly);
            //k1 = 2 * (std::cos(2 * M_PI * i / grid.size_x()) - 1) / (grid.dx() * grid.dx());
            //k2 = 2 * (std::cos(2 * M_PI * j / grid.size_y()) - 1) / (grid.dy() * grid.dy());
            denominator = k1 + k2;
            _fft(i, j) /=  denominator;
        }
    }
    //0th frequency explicit solution
    _fft(0, 0) = 0.0;

    //output frequencies
    std::ofstream outFile_freqeuncies("fft_frequencies_output.csv");
    for (int j = 0; j < grid.size_y(); j++) {
        for (int i = 0; i < grid.size_x(); i++) {
            outFile_freqeuncies << _fft(i, j);
            if (i < grid.size_x() - 1) outFile_freqeuncies << ", "; // Separate values in the same row
        }
        outFile_freqeuncies << std::endl; // New line for each row
    }
    outFile_freqeuncies.close();

    fftwl_execute(_planb);
    
    //normalization following N scaling text in official fftw documentation
    //Scale factor for REDT10 / REDFT01
    long double n1 = 2.0 * grid.size_x();
    long double n2 = 2.0 * grid.size_y();
    long double scale_factor = n1 * n2;
    for (int j = 0; j < grid.size_y(); j++) {
        for (int i = 0; i < grid.size_x(); i++) {
            _fft(i, j) /= scale_factor;
        }
    }
    //write _fft to p
    for (int j = 0; j < grid.size_y(); j++) {
        for (int i = 0; i < grid.size_x(); i++) {
            field.p(i + 1, j + 1) = _fft(i, j);
        }
    }
    
    //write output to file to check input vs output
    std::stringstream filename_out;
    filename_out << "fft_transformed_p_slice_" << std::put_time(&now_tm, "%Y%m%d_%H%M%S") << ".txt";
    std::ofstream outFileTransformed(filename_out.str());
    for (int i = 1; i <= grid.size_x(); i++) {
        outFileTransformed << field.p(i, y_slice) << std::endl;
    }
    outFileTransformed.close();
    
    for (auto &boundary : boundaries) {
        boundary->applyPressure(field);
    }
    double rloc = 0.0;
    //Calculate residual
    for (auto currentCell : grid.fluid_cells()) {
        int i = currentCell->i();
        int j = currentCell->j();
        double val = Discretization::laplacian(field.p_matrix(), i, j) - field.rs(i, j);
        rloc += (val * val);
    }
    println("res: ", std:: sqrt(rloc/(grid.size_x() * grid.size_y())));
    std::this_thread::sleep_for(std::chrono::milliseconds(5000));
    return true;
}

# Fluidchen Group A
## Software Requirements
This code is known to work on all currently supported Ubuntu LTS versions (22.04, 20.04). In particular, you will need:
- A recent version of the GCC compiler (>9.1). Other compilers should also work, but you may need to tweak the CMakeLists.txt file (contributions welcome). GCC 9.3, 11.2 and 13.2 are known to work.
- CMake, to configure the build.
- The VTK library, to generate result files. libvtk7 and libvtk9 are known to work.
- OpenMPI.
- FFTW3.

## Build options
By default, fluidchen is installed in DEBUG mode. To obtain full performance, you can execute cmake as
```bash
cmake -DCMAKE_BUILD_TYPE=RELEASE ..
```
or
```bash
cmake -DCMAKE_CXX_FLAGS="-O3" ..
```

## Running
In order to run Fluidchen, the case file should be given as input parameter. Some default case files are located in the `example_cases` directory. Navigate to the `build/` directory and run:
```bash
./fluidchen ../example_cases/LidDrivenCavity/LidDrivenCavity.dat
```
This will run the case file and create the output folder `../example_cases/LidDrivenCavity/LidDrivenCavity_Output`, which holds the `.vtk` files of the solution.

Example output:
```
No geometry file specified. Using lid-driven cavity.
Using variable time stepping.

Progress: 
1% done (dt = 0.005)
2% done (dt = 0.005)
[...]
98% done (dt = 0.005)
99% done (dt = 0.005)
Done.

Summary:
Number of iterations: 10000
Number of non-convergent Poisson solutions: 76 (0.76%)
Process finished with exit code 0
```

In order to use variable time stepping, set `dt` to 0.


## MPI
In order to use MPI, set `mpi` to `true` in the `.dat` file. Then, run the file with `p` processors using
```bash
mpirun -n {p} ./fluidchen ../example_cases/LidDrivenCavity/LidDrivenCavity.dat
```
By default, the decomposition of the spatial domain is automatically handled. If this is not desired, `iproc` and `jproc` can be specified in the `.dat` file.


## Linear solver
In order to switch the linear solver, set `solver`. The options are:
- `sor`: successive over-relaxation
- `cg`: conjugate gradient
- `fft`: fast-fourier transform
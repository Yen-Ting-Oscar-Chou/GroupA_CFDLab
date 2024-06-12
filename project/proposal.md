# Idea
Currently, Fluidchen uses SOR to solve the pressure Poisson equation. This is not optimal. \
\
One way to improve on it is a generally faster iterative linear solvers for sparse matrices, for example using the Conjugate Gradient (CG) method. \
\
The other way is to go back to the theory and look at the differential equation
$$ \Delta p = \mathrm{RHS}. $$
A well-known way to analytically solve it is using the $d$-dimensional Fourier transform
$$ \mathcal{F}(f)(k) = \frac{1}{\sqrt{2\pi}^d} \int_\Omega f(\vec{x}) \mathrm{e}^{\mathrm{i}\vec{x}\vec{k}} \mathrm{d}^d x. $$
Using the property $\mathrm{F}(\nabla f(x)) = -\mathrm{i} \vec{k} f(k)$, this reduces the Poisson equation to an algebraic equation $-\vec{k}^2 p = \mathrm{RHS}$. \
Numerically, this can be used by calculating the Discrete Fourier Transform (DFT). Using the Fast Fourier Transform (FFT) algorithm, this reduces the amount of work that needs to be done to $O(n \log n)$. \
FFT implementations are generally not easy, so we will start out using preexisting libraries. \
\
If time permits, the V cycle multi-level scheme might also be of interest. \
\
These different methods can then be compared depending on the problem size, as a case study on Poisson equation solvers.


# Literature
For the CG method, we will use the lecture scripts for Scientific Computing 2 and Numerical Programming 2. \
As for FFT, we currently plan on using the (FFTW)[https://fftw.org/] library. As a starting-of point, we will use a the lecture (Numerical Analysis of Boundary-Value Problems)[https://atmos.washington.edu/~breth/classes/AM585/lect/FS_2DPoisson] by Chris Bretherton. \
The V cycle was also covered in Scientific Computing 2.


# Relevance and Feasibility
This idea is very relevant as it is expected to result in a big speedup. \
It also seems feasible, since we use the general framework of Fluidchen and do not plan on writing the FFT on our own, but using an existing library. CG seems fairly simple.


# Challenged
As the FFT automatically assumes periodic boundary conditions, we will need to find a way to enforce our boundary conditions. The simplest idea is just using zero padding, but we also want to try to use the sine transform, which enforces Dirichlet boundaries. \
Another interesting issue will be how to implement it in the existing MPI parallelization.


# Time Plan
- Week 0 (until 06-16): Research about theory of CG method, application to problem at hand
- Week 1 (06-17 to 06-23): Implementation of CG method
- Week 2 (06-24 to 06-30): Research and implementation of sequential FFT (one processor only), deal with boundary conditions
- Week 3 (07-01 to 07-08): Integration of FFT into MPI parallelization
- 07-09: Deadline

If week 2 and 3 can be combined into one:
- Week 3 (alternative) (07-01 to 07-08): Research and implementation of V cycle method

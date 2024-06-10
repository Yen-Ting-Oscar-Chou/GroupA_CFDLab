# Worksheet 3
## Methodology
All benchmarks were performed using [hyperfine](https://github.com/sharkdp/hyperfine) on an AMD Ryzen 5 5600X (6 cores, 12 threads).

## Validation
### Lid-Driven Cavity
Contrary to the task description, $i_\mathrm{max} = j_\mathrm{max} = 100$ were chosen in order to get a larger sample size in a sensible time frame.
TODO: Use 300, but different domain size

- (1, 1) \
    runtime: (63.529 ± 0.417) s \
    non-convergent iterations: 441

- (2, 2) \
    runtime: (18.786 ± 0.118) s \
    non-convergent iterations: 444

- (1, 4) \
    runtime: (19.685 ± 0.668) s \
    non-convergent iterations: 455

- (3, 2) \
    runtime: (14.553 ± 0.112) s \
    non-convergent iterations: 454

As expected, the runtime decreases with the number of processors. Comparing (2, 2) and (1, 4), one can see that a two-dimensional decomposition is favorable over only one direction. \
The difference in number of non-convergent iterations is to be expected, as SOR depends on the order. In the limit of as many processors as cells, it reduces to Jacobi, which converges slower. This explains the higher number of iterations.

### Fluid Trap
- (1, 1) \
    runtime: (5.761 ± 0.010) s \
    non-convergent iterations: 0

- (2, 3) \
    runtime: (2.760 ± 0.033) s \
    non-convergent iterations: 0

- (3, 2) \
    runtime: (2.705 ± 0.023) s \
    non-convergent iterations: 0

The runtime also decreases as expected. Using a different decomposition results in a similar runtime. While there is a difference, the sample size of 10 is too small to draw any statistical consequences. \
As all SORs converge in the case of one processor already, the same behavior with more processor validates the parallelization.


## Performance Analysis
As the used processor has six cores, in order to use $>6$ threads (i.e. also SMT threads), `--oversubscribe` is necessary.

### Strong Scaling
| $n$ |    $T$ [s]     | $S$  | $E$  |
|-----|----------------|------|------|
|  1  | 40.730 ± 0.189 | 1    | 1    |
|  2  | 25.080 ± 0.365 | 1.62 | 0.81 |
|  3  | 21.071 ± 0.360 | 1.93 | 0.64 |
|  4  | 18.539 ± 0.198 | 2.19 | 0.55 |
|  5  | 18.784 ± 0.115 | 2.17 | 0.43 |
|  6  | 17.462 ± 0.080 | 2.33 | 0.39 |
|  7  | 42.630 ± 1.910 | 0.96 | 0.14 |
|  8  | 38.690 ± 1.120 | 1.05 | 0.13 |
The efficiency is consistently smaller than 1, making the problem sublinearly scaling. Thus, the maximum efficiency is reached in the serial case. \
The speedup reaches its maximum when all hardware threads are used (i.e. 6), and a sharp decline is noticeable when using more threads. This is because all threads have to synchronize at every message, and the SMT thread is the bottleneck. \
An unexpected effect happens with five threads: The speedup is almost the same as with four threads. Presumably, this is due to the fact that 5 is prime and thus there is no two-dimensional decomposition of the domain. As proven in the validation, a one-dimensional decomposition is slower.

### Weak Scaling
| $n$ | imax | jmax |    $T$ [s]     | $S$   |
|-----|------|------|----------------|-------|
|  1  |  50  |  50  | 5.364 ± 0.014  | 1     |
|  2  | 100  |  50  | 11.489 ± 0.016 | 0.47  |
|  2  |  50  | 100  | 11.557 ± 0.088 | 0.46  |
|  4  | 100  | 100  | 18.540 ± 0.105 | 0.29  |
|  8  | 200  | 100  | 76.759 ± 0.305 | 0.070 |
|  8  | 100  | 200  | 76.727 ± 0.839 | 0.070 |
With perfect scalability, the weak scaling speedup should stay 1. This is not the case. One reason is the previously shown sublinear scaling. Another influence is the scaling of `dt` with the discretization `h`. When increasing the number of cells without increasing the physical size, the time step has to decrease to make up.

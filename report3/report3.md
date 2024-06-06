# Worksheet 3
## Methodology
All benchmarks were performed using [hyperfine](https://github.com/sharkdp/hyperfine) on an AMD Ryzen 5 5600X (6 cores, 12 threads).

## Lid-Driven Cavity
Contrary to the task description, $i_\mathrm{max} = j_\mathrm{max} = 100$ were chosen in order to get a larger sample size in a sensible time frame.

### (1, 1)
runtime: (63.529 ± 0.417) s
non-convergent iterations: 441

### (2, 2)
runtime: (18.786 ± 0.118) s
non-convergent iterations: 444

### (1, 4)
runtime: (19.685 ± 0.668) s
non-convergent iterations: 455

### (3, 2)
runtime: (14.553 ± 0.112) s
non-convergent iterations: 454


## Fluid Trap
### (1, 1)
runtime: (5.761 ± 0.010) s
non-convergent iterations: 0

### (2, 3)
runtime: (2.760 ± 0.033) s
non-convergent iterations: 0

### (3, 2)
runtime: (2.705 ± 0.023) s
non-convergent iterations: 0


## Rayleigh-Benard
>6 threads: use SMT threads via `--oversubscribe`

### Strong Scaling
| $n$ |    $T$ [s]     |
|-----|----------------|
|  1  | 40.730 ± 0.189 |
|  2  | 25.080 ± 0.365 |
|  3  | 21.071 ± 0.360 |
|  4  | 18.539 ± 0.198 |
|  5  | 18.784 ± 0.115 |
|  6  | 17.462 ± 0.080 |
|  7  | 42.630 ± 1.910 |
|  8  | 38.690 ± 1.120 |

### Weak Scaling
| $n$ | imax | jmax |    $T$ [s]     |
|-----|------|------|----------------|
|  1  | 20   |  9   | 
|  2  | 
|  3  | 
|  4  | 
|  5  | 
|  6  | 
|  7  | 
|  8  | 


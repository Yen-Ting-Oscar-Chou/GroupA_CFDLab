# Report for Worksheet 1
## Methodology
Many problems required the variation of parameters. To this end, we always set all parameters to the default values specified in problem 3, and only varied one parameter at a time. We report the results in table specifying the varied parameter and the outputs of interest.

The column _maximum iterations in SOR_ specifies the fraction of time step in which the Successive Overrelaxation algorithm (SOR) was not able to reach the required tolerance and instead terminated due to `itermax`.


## Problem 4


## Problem 5

| `omg` | maximum iterations in SOR |
|-------|---------------------------|
| 1.7   | 0.76 %                    |
| 1.2   | 2.50 %                    |
| 0.7   | 6.22 %                    |

For lower values of $\omega$, the number of maximum iterations reached in SOR increase. \
$\omega$ controls the ratio of the second-order central difference scheme and the donor-cell scheme, where lower values increase the contribution of the former one. As the central difference scheme is known to be unstable in strongly convective scenarios, and instabilities lead to slower convergence of the SOR, this is to be expected.

| `itermax` | maximum iterations in SOR |
|-----------|---------------------------|
| 200       | 0.34 %                    |
| 100       | 0.76 %                    |
| 50        | 1.51 %                    |

Allowing a higher number of maximum iterations decreases the amount of non-convergent pressure solutions. The divergences mostly happen in the beginning. \
While this is clearly expected, the fact that halving the iterations doubles the divergences shows that there's still only a small fraction of time steps in which the pressure solver needs many iterations. The vast majority of time steps seem easily solvable. As the situation is only variable in the beginning and reaches equilibrium fairly quickly, this also makes sense.


## Problem 6

| `dt`    | maximum iterations in SOR |
|---------|---------------------------|
| dynamic | 0.76 %                    |
| 0.5     | 100 %                     |
| 0.1     | 100 %                     |
| 0.05    | 100%                      |
| 0.01    | 100%                      |
| 0.0075  | 0.96%                     |
| 0.005   | 0.76%                     |

The number of maximum iterations sharply drops off below a time step of $0.01$. \
As the dynamic time stepping also chooses a step size of $0.005$, this mathematically has to be stable. But even above, there is still a stable regime. This is due the safety factor `tau` in the dynamic time stepping, which enforces the step size to be below the threshold.

## Problem 7

For this problem, `dt` is set to a fixed value of $0.05$.

| `imax`, `jmax` | maximum iterations in SOR |
|----------------|---------------------------|
| 16             | 0 %                       |
| 32             | 0.7 %                     |
| 64             | 100 %                     |
| 128            | 100 %                     |

For the coarse grids, every time step convergences. Finer grids lead to more maximum iterations, at a certain point, this saturates to 100 %. \
This fact is the reason multi-grid schemes are used: Coarser grids can get rid of low-frequency wave modes much easier and thus converge faster.


## Problem 8

| `nu`    | average `dt` | maximum iterations in SOR |
|---------|--------------|---------------------------|
| 0.01    | 0.005        | 0.76 %                    |
| 0.002   | 0.011        | 0.79 %                    |
| 0.0005  | 0.013        | 0.50 %                    |
| 0.0001  | 0.019        | 0.44 %                    |

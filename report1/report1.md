# Report for Worksheet 1
## Methodology
Many problems required the variation of parameters. To this end, we always set all parameters to the default values specified in problem 3, and only varied one parameter at a time. We report the results in table specifying the varied parameter and the outputs of interest.

The column _maximum iterations in SOR_ specifies the fraction of time step in which the Successive Overrelaxation algorithm (SOR) was not able to reach the required tolerance and instead terminated due to `itermax`.


## Problem 4
This problem requires visualization of results using the standard conditions. The corresponding images are shown next:

Pressure:
![Pressure.png](Pressure.png)

Velocity magnitude:
![Velocity_Magnitude.png](Velocity_Magnitude.png)

X component of velocity ($u$):
![Velocity_x_component__u_.png](Velocity_x_component__u_.png)

Y component of velocity ($v$):
![Velocity_y_component__v_.png](Velocity_y_component__v_.png)

Glyph velocity:
![Glyph_velocity.png](Glyph_velocity.png)

Stream tracer:
![StreamTracer.png](StreamTracer.png)

- The pressure is low at the top left and high at the top right. Thus, as opposed to the poisson equation, the fluid does not flow from the high to the low pressure area, but in the opposite direction. This is because the wall drags it to the right, which creates the pressure.
- The velocity is zero at the bounds and the velocity directions show a clockwise rotation, which seems physically sensible.
- $u$ has values between 0 and 1, which follows from the velocity of the moving lid being 1. $v$ is significantly lower as it is not directly dragged. After recovering units, the pressure ranges from $-0.92 \mathrm{Pa}$ to $1.6 \mathrm{Pa}$. The order of magnitude seems sensible.

## Problem 5

| `omg` | maximum iterations in SOR |
|-------|---------------------------|
| 1.7   | 0.76 %                    |
| 1.2   | 2.50 %                    |
| 0.7   | 6.22 %                    |

For lower values of $\omega$, the number of maximum iterations reached in SOR increase. \
$\omega$, also known as the relaxation factor, determines the rate of copnvergence. For a positive definite and symmetric matrix, convergence is guaranteed for $\omega$ between 0 and 2. $\omega$ greater than 1 is called over-relaxation and it increases the weight of correction term in one SOR iteration and hence also increases the rate of convergence. This is evident from the table, as only 0.76% of the iterations reach `itermax`. On the other hand, $\omega$ less than 1 is under-relaxation, which decreases the weight of correction term of SOR and hence also decreases the rate of convergence. This is generally set to get more stable solutions with slower convergences.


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

For this problem, `dt` is set to a fixed value of $0.05$, and `nu` is $0.001$.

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

The step size increases with decreasing $\nu$, and the maximum iterations first increase and then decrease again. \
While the step size decreasing is expected, it should be inversely proportional to $\nu$. This is not the case because the other stability conditions take over, which depend on the grid size and maximum velocity. The reason `dt` still decreases is that with lower viscosity, the fluid cannot be dragged along as strongly and the maximum velocity decreases. For the maximum iterations, two aspects compete:
- With lower viscosity, the peak pressure is a lot lower, and the SOR, which tries to relax the pressure, has an easier job.
- Additionally, the system takes longer to reach equilibrium, and the previously mentioned aspect in problem 6 is relevant.

$\nu = 0.01$:
![nu_0.01_t_end.png](nu_0.01_t_end.png)
$\nu = 0.002$:
![nu_0.002_t_end.png](nu_0.002_t_end.png)
$\nu = 0.0005$:
![nu_0.0005_t_end.png](nu_0.0005_t_end.png)
$\nu = 0.0001$:
![nu_0.0001_t_end.png](nu_0.0001_t_end.png)

In these pictures, one can recognize that the fluid cannot be dragged along as easily, so peak velocities are lower.
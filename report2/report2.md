# Report for Worksheet 2
## Methodology
In this report, we first extend the simulation to include obstacles, and then the Navier-Stokes equations to include temperature, energy and heat transfer.

## Obstacles
### Plane shear flow
This scenario is composed of
- an inflow boundary on the left side with a constant inflow velocity of $u_{in} = 1$ and $v_{in} = 0$,
- an outflow boundary on the right,
- and no-slip walls at the top and bottom.

The resulting velocity distribution looks the following:
![Channel](Channel.png)
The fraction of non-convergent SORs was 1.58%. \
The expected fixed velocity on the left, constant velocity on the right, and vanishing velocity at the top and bottom are all visible.

### Karman vortex street
When compare to the plane shear, an obstacle at a 45° angle is added in the channel. This results in the following velocity distribution:
![Channel with obstacle](ChannelWithObstacle.png)
The fraction of non-convergent SORs was 2.21%. \
An alternating sequence of vortices of high velocity and low pressure at the top and bottom of the obstacle is visible. This is called vortex shedding, and is the expected result of this configuration ([cf. Wikipedia](https://en.wikipedia.org/wiki/K%C3%A1rm%C3%A1n_vortex_street)).

### Flow over a step
Instead of a central obstacle, a step at the bottom of the inflow boundary is introduced. The effect can be seen in the following:
![Channel with BFS](ChannelWithBFS.png)
The fraction of non-convergent SORs was 5.71%. \
As with the empty channel, the boundaries are consistent. The non-slip conditions of the floor and ceiling make the velocity distribution symmetric around the horizontal axis on the right side, and the fluid has to continuously flow into this distribution. This creates the downward flow in the middle. This flow drags along the top layer of the fluid to the right of the stair, which conversely creates lower pressure, sucking in the fluid below. This creates a vortex.


## Energy transport
### Natural convection
Here we begin to introduce temperature into the system. Thus we need to extend the equations for the boundary conditions and heat flux to account for the energy transportation by the fluid.

For a natural convection simulation, a box is setup with one hot wall on the left, one cold wall on the right, and the other two walls are adiabatic. 
The temperature difference is small, only 
2 degrees.
![Natural convection A](NaturalConvection_a.png)
With this configuration we observe the fluid moving around the box  clockwise, while the pressure is highest at the top left and lowest at the bottom left. The temperature

This makes sense because the fluid should rise when it is heated, and sink when it is cooled. Therefore the pressure will build up at the top left. 

We also observe that the thermal diffusivity greatly influences the convection pattern. When it is higher, the fluid flows in an almost perfect clockwise fashion. As it gets lower, the pattern starts to resemble a "infinity symbol" shape. 
![Natural convection B](NaturalConvection_b.png)
Then when it is even lower, it returns to a circular shape with the center more to the left.
![Natural convection C](NaturalConvection_c.png)

### Fluid trap
In this system, there are two additional adiabatic walls in between the hot and cold walls.
![Fluid trap](FluidTrap.png)
This creates a system where the pressure builds up at the top left corner and also the bottom right corner. There are now 3 major convection sections, at the left, center, and right.
There is a vortex at the center because the adiabatic walls cause the hot fluid to not cool down against the wall and sink, and similarly the cold fluid
does not rise. Therefore the fluids have a clear temperature difference in the center and, as they flow in opposite directions, they create a vortex.

### Rayleigh-Benard convection
The Rayleigh number is defined as:
$$Ra = \frac{g\beta}{\nu\alpha} (T_b - T_u) L^3 $$
with the variables:
- $T_u$: temperature of the top plate,
- $T_b$: temperature of the bottom plate,
- $L$: height of the container,
- $g$: acceleration due to gravity,
- $\nu$: kinematic viscosity,
- $\alpha$: thermal diffusivity,
- $\beta$: thermal expansion coefficient.

Increase of the Rayleigh number causes greater instability, and convection cells appear when it reaches the critical number for the specific system.
Simulation was run using different values of Rayleighs Number ranging from 8.96e4 to 2.72e16. We varied temperature values along with thermal diffusivity and kinematic viscosity to get a range of Rayleighs numbers. Correlation between Rayleighs Number and Percentage divergence of SOR solver is tabulated next.




| Rayleigh number | maximum iterations in SOR |
|-------------|---------------------------|
|  8.96E+04   | 0.0035%                   |
|  8.96E+05   | 0.0035%                   |
|  9.71E+06   | 0.0035%                   |
|  2.50E+07   |  0.0035%                  |
|  6.78E+08   | 0.04%                     |
|  2.72E+09   | 1.49%                     |
|  2.72E+10   | 3.65%                     |
|  2.72E+11   | 25.97%                    |
|  2.72E+12   | 14.59%                    |
|  2.72E+13   | 32.8%                     |
|  2.72E+14   | 37.5%                     |
|  2.72E+15   | 92.24%                    |
|  2.72E+16   | 93.22%                    |

From the literature, we know that flow is laminar at Ra below 10e7. This is also evident from our results as there is almost 100% convergence observed for this range.


For Ra number in the range from 10e7 to 10e14, flow has mixed regions (laminar and turbulent) and hence we observe a wide range of different divergence percentage with increasing trend towards higher Ra numer.

Above Ra 10e14, flow is categorized as turbulent and hence greater instabilities are observed and the SOR solver diverges for almost all the iterations.

![Rayleigh-Benard convection](RayleighBenard.png)


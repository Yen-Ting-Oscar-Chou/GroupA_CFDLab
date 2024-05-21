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
![Natural convection A](NaturalConvection_a.png)
![Natural convection B](NaturalConvection_b.png)

### Fluid trap
![Fluid trap](FluidTrap.png)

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


| Rayleigh number | maximum iterations in SOR |
|-------------|---------------------------|
|             |  %                        |
|             |  %                        |
|             |  %                        |
|             |  %                        |
![Rayleigh-Benard convection](RayleighBenard.png)


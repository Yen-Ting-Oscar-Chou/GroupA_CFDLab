# Report for Worksheet 2
## Methodology
In this report, we first extend the simulation to include obstacles, and then the Navier-Stokes equations to include temperature, energy and heat transfer.

## Plane shear flow (Chris)

## Karman vortex street

## Flow over a step

## Natural convection (Oscar)
Here we begin to introduce temperature into the system. Thus we need to extend the equations for the boundary conditions and heat flux to account for the energy transportation by the fluid.

For a natural convection simulation, a box is setup with one hot wall on the left, one cold wall on the right, and the other two walls are adiabatic. 
The temperature difference is small, only 
2 degrees.

With this configuration we observe the fluid moving around the box  clockwise, while the pressure is highest at the top left and lowest at the bottom left. The temperature

This makes sense because the fluid should rise when it is heated, and sink when it is cooled. Therefore the pressure will build up at the top left. 

We also observe that the thermal diffusivity greatly influences the convection pattern. When it is higher, the fluid flows in an almost perfect clockwise fashion. As it gets lower, the pattern starts to resemble a "infinity symbol" shape. Then when it is even lower, it returns to a circular shape with the center more to the left.
## Fluid trap
In this system, there are two additional adiabatic walls in between the hot and cold walls.
This creates a system where the pressure builds up at the top left corner and also the bottom right corner. There are now 3 major convection sections, at the left, center, and right.
## Rayleigh-Benard convection (Wasay)
The Rayleigh number is defined as:
$Ra = \frac{g\beta}{\nu\alpha} (T_b - T_u) L^3 $,

with the variables:

    T_u: temperature of the top plate

    T_b: temperature of the bottom plate

    L : height of the container

    g : acceleration due to gravity

    ν : kinematic viscosity

    α : thermal diffusivity

    β : thermal expansion coefficient.

Increase of the Rayleigh number causes greater instability, and convection cells appear when it reaches the critical number for the specific system.


| Rayleigh number | maximum iterations in SOR |
|-------------|---------------------------|
|             |  %                        |
|             |  %                        |
|             |  %                        |
|             |  %                        |
## Obstacles
### Plane shear flow
![Channel](Channel.png)

### Karman vortex street
![Channel with obstacle](ChannelWithObstacle.png)

### Flow over a step
![Channel with BFS](ChannelWithBFS.png)


## Energy transport
### Natural convection
![Natural convection A](NaturalConvection_a.png)
![Natural convection B](NaturalConvection_b.png)

### Fluid trap
![Fluid trap](FluidTrap.png)

### Rayleigh-Benard convection
![Rayleigh-Benard convection](RayleighBenard.png)


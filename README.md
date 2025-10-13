# seed_2d
Simulation of Arctic cloud glaciation in two dimensions after seeding with dry ice.

The seed2d folder contains the xcode project for the simulation written in C++.
Before running, create a results directory next to the seed2d folder called csvSeed2d.
The two most important classes are diffuseSettle and cloud.
Class diffuseSettle advances the time step and calculates the glaciation, diffusion, and advection.
Class cloud calculates the cloud properties used by diffuseSettle, for example the thermodynamic variables.
The time step dt, number of steps nt, number of radial bins nr, and number of spatial bins nx, nz are assigned in main().
The cloud vertical dimensions and spatial bin widths dx and dz are assigned in cloud.hpp.  Usually dx is a multiple of dz.
The gradient of horizontal velocity with respect to height dUxdz is assigned in cloud.hpp.
The radial bin width dr and the x-bin index for the dry ice curtain are assigned in diffuseSettle.hpp.
The dry ice deployed in kg/km is assigned in diffuseSettle.hpp.

plotCsvSeed2d.py plots the .csv files under directory cscSeed2d that were created by the simulation.

fallingPellet.py is a standalone simulation of the sublimation of a dry ice pellet.
It uses the formula from Kochtubajda and Lozowski described in the manuscript.
It provides diffuseSettle::fractionSublimated[], the fraction of dry ice sublimated every 20 m.

plotManuscript.py created the plots for the journal manuscript.
Before running, create a new results directory called images in the same directory as plotManuscript.py.

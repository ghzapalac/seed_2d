# seed_2d
Simulation of Arctic cloud glaciation in two dimensions after seeding with dry ice.

The folder seed2d is an Xcode project with the main simulation in C++.  The simulation 
runs from class diffuseSettle.  Methods for calculating properties of the cloud are 
under the class cloud.  Data is written by the simulation into .csv files under the 
folder csvSeed2d.  This folder should be provided next to the seed2d folder.  

The program plotCsvSeed2d.py plots the .csv data written to the folder csvSeed2d.

The folder csvData contains the ARM data.  This data is read and plotted by the program
plotarm.py.  plotarm.py creates .csv files that are provided to the seed2d simulation 
under the folder armClouds, located next to the seed2d folder.  The program filterIIR.py
is imported by plotarm.py to allow digital filtering of the data.

The program fallingPellet_MKS_ARM.py calculates the sublimation of a dry ice pellet.
The results are entered into the array fractionSublimated[] in diffuseSettle::init().

# APPM-4350-Age-of-the-Earth-

Also please note that the only time the coefficients or anything is evaluated into closed form is in the simulations. I will make a point to go back so that everything is in closed form so the model runs more efficiently. Till then, highermode counts may take a while to run. I have added in a count that determines how long the code is running, so you can get an idea for how long it may take to generate. It is worth mentioning that to run the 'RadiallySymmetricCoolingCore.m' adequately requires a mode count of n >= 100 (again I am  very sorry about this, I will go back and make things closed form when I have the time). 

double command should also be added, for the time being, to add precision to the evaluated integrals

This is the repository for the code concerning the APPM 4350 Age of the Earth project by Caleb Farr, Tater Lange, and Andrew Yates.


To run the program, ensure that the Symbolic Math Toolbox MATLAB package is installed.

The script 'RadiallySymmetricConductionWithRadiogenicHeating.m' is the main script to run that produces results relevant to the model that includes only radiogenic heating and mantle conduction, as well as the model that includes mantle convection on top of those two.

The script 'RadiallySymmetricCoolingCore.m' is the main script to run that produces results relevant to the model that includes a cooling core on top of the aforementioned three phenomena.

The 'ThermalEvolutionForCoolingCase.m' script produces the thermal evolution simulation for the cooling core case.

The 'ThermalEvolutionForT_r.m' script produces the thermal evolution simulation for the radiogenic heating and mantle conduction only case.

The 'ThermalEvolutionForT_reff.m' script produces the thermal evolution simulation for the radiogenic heating and mantle conduction and convection case.

All other scripts may be read but should not be edited or ran stand-alone, as they are functions used in the main scripts.

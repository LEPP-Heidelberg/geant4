#include <iostream>
#include <CLHEP/Random/MixMaxRng.h>
extern "C" {
#include <TestU01.h>
}

// Instantiate the CLHEP MixMax engine
static CLHEP::MixMaxRng mixmaxEngine;

// Wrapper function taking zero arguments
double get_mixmax_double() {
    return mixmaxEngine.flat();
}

int main(int argc, char** argv) {
    // Non-const char array for the generator name
    char genName[] = "MixMaxRng (Geant4 default)";
    
    unif01_Gen* gen = unif01_CreateExternGen01(genName, &get_mixmax_double);

    std::cout << "Running TestU01 SmallCrush battery on Geant4 MixMaxRng..." << std::endl;
    
    // Run SmallCrush test battery
    bbattery_Crush(gen);

    // Cleanup
    unif01_DeleteExternGen01(gen);
    
    return 0;
}

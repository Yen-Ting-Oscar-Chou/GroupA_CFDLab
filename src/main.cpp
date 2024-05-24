#include <string>

#include "Case.hpp"
#include "Communication.hpp"

int main(int argn, char **args) {
    Communication::init_parallel(&argn, &args);

    if (argn > 1) {
        std::string file_name{args[1]};
        Case problem(file_name, argn, args);
        problem.simulate();
    } else {
        print("Error: No input file is provided to fluidchen.");
        print("Example usage: /path/to/fluidchen /path/to/input_data.dat");
    }

    Communication::finalize();
}

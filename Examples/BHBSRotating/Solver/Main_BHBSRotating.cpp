/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// Constraint-satisfying initial data for a binary of a black hole and a
// rotating boson star. See ../README.md.

#include "mpi.h"
#include <iostream>

#include "GRParmParse.hpp"

#include "CurvedCTT.hpp"

int main(int argc, char *argv[])
{
    MPI_Init(&argc, &argv);
    if (argc < 2)
    {
        std::cerr << "usage: " << argv[0] << " <params file>" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int status;
    {
        GRParmParse pp(argc - 2, argv + 2, NULL, argv[1]);
        if (!pp.contains("input_filename"))
            MayDay::Error("input_filename must name a BHBSBinary checkpoint, "
                          "which supplies the grids");
        RotatingStarSolver solver(pp);
        solver.setup();
        status = solver.run();
    }

    MPI_Finalize();
    return status;
}

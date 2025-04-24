/* -----------------------------------------------------------------------------
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
--------------------------------------------------------------------------------
License
    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

----------------------------------------------------------------------------- */
# include "appObjects.H"
# include "coupledSolver.H"
# include "objectsManage.H"

extern "C" int* init_solver_parallel_
(
    int *a,
    char *arg0,
    char *arg1,
    char *arg2,
    char *arg3,
    char *arg4,
    char *arg5,
    int *pointer
)
{

    int argcp=*a;
    Info << " argcp " << argcp << endl;
    char *argvp[] =
    {
        arg0,
        arg1,
        arg2,
        arg3,
        arg4,
        arg5
    };

    return init_solver_obj (argcp, argvp, pointer);
}

extern "C" int* init_solver_
(
    int *a,
    char *arg0,
    char *arg1,
    char *arg2,
    int *pointer
)
{

    int argcp=*a;
    Info << " arg0 " << arg0 << endl;
    Info << " arg1 " << arg1 << endl;
    Info << " arg2 " << arg2 << endl;
    char *argvp[] =
    {
        arg0,
        arg1,
        arg2
    };

    return init_solver_obj (argcp, argvp, pointer);
}


extern "C" int* init_solver_obj(int argc, char *argv[], int *error)
{// Allocation and initialization function

    Info << "\n argc    --" << argc     <<  endl;
    Info << "\n argv [0]--" << argv [0] <<  endl;
    Info << "\n argv [1]--" << argv [1] <<  endl;
    Info << "\n argv [2]--" << argv [2] <<  endl;

//    Info << "\n argv [3]  " << argv [3] <<  endl;
//    Info << "\n argv [4]  " << argv [4] <<  endl;
//    Info << "\n argv [5]  " << argv [5] <<  endl;
/*    
    if(argc < 5)
    {
    	delete argv[3];
    	delete argv[4];
    	delete argv[5];
    }

    string cmd = "mpirun";
    cmd += " -np ";
    cmd += argv[5];
    
    system(cmd);

    int perform_launch = 0;
    // Scan argv[] for special option like "-launchmpi"
    // and set perform_launch if found 

    if (perform_launch)
    {
        // #args = argc + 3 ("mpirun -np 4" added) + NULL
        // #args should be reduced by one if "-launchmpi" is present
        char* args[] = { "mpirun", "-np", "4", NULL};
        // Copy the entire argv to the rest of args but skip "-launchmpi"

        execvp("mpirun", args);

    }
*/
    Info << "\n Memory allocation for case: " << argv [2] << nl << nl;

    autoPtr<coupledSolver> solver
    (
        coupledSolver::New(argc,argv)
    );
	
    coupledSolver* solverDyn = solver.ptr();

    Info << "\n Wrapping objects and sending them back " << endl;

    wrapper* objects;
    objects = new wrapper
    (
        solverDyn
    );

    *error=0;

    return (int*) objects; // Restituzione puntatore castato
}






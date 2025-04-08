/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "coupledSolver.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(coupledSolver, 0);
    defineRunTimeSelectionTable(coupledSolver, dictionary);
}

// * * * * * * * * * * * * * * Private member functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::coupledSolver::coupledSolver
(
    int argc, 
    char *argv[],
    const dictionary& dict
)
:
    args_(argc,argv),
    solverProperties_(dict),
    verbosity_(solverProperties_.lookup("verbosity")),
    parallel_(solverProperties_.lookup("parallel"))
{
    Info << "Inside constructor of coupledSolver" << endl;
    Info << " args : " << args_.args() << endl;
    Info << " arg[0] : " << args_.arg(0) << endl;
/*    Info << " arg[1] : " << args_.arg(1) << endl;
    Info << " arg[2] : " << args_.arg(2) << endl;
    Info << " arg[3] : " << args_.arg(3) << endl;
    
    Info << " args_.additionalArgs() : " << args_.additionalArgs() << endl;
    Info << " args_.options() : " << args_.options() << endl;
*/
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::coupledSolver::~coupledSolver()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// ************************************************************************* //

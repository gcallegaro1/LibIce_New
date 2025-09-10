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
#include "IFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::coupledSolver> Foam::coupledSolver::New
(
    int argc,
    char *argv[]
)
{
//    word coupledSolverTypeName(*argv);

    IFstream dictStream("coupledSolverDict");
    dictionary testDict(dictStream);
    word coupledSolverTypeName(testDict.lookup("solver"));

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(coupledSolverTypeName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "coupledSolver::New(const fvMesh&, const dictionary& dict)"
        )   << "Unknown coupledSolver type " << coupledSolverTypeName
            << endl << endl
            << "Valid coupledSolver types are :" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }
    Info << "Selected coupledSolver : " << coupledSolverTypeName << endl;
Info << "coupledSolver argc : " << argc << endl;
Info << "coupledSolver argc : " << argc << endl;
Info << "coupledSolver argv[0] : " << argv[0] << endl;
Info << "coupledSolver argv[1] : " << argv[1] << endl;
Info << "coupledSolver argv[2] : " << argv[2] << endl;
Info << "coupledSolver argv[3] : " << argv[3] << endl;
//Info << "coupledSolver argv[4] : " << argv[4] << endl;

    return autoPtr<coupledSolver>(cstrIter()(argc,argv,testDict));
}


// ************************************************************************* //

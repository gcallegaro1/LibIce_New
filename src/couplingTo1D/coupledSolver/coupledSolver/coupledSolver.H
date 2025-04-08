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

Class
    coupledSolver

Description
    Virtual base class for coupled flow models

SourceFiles
    coupledSolver.C
    newCoupledSolver.C

\*---------------------------------------------------------------------------*/

#ifndef coupledSolver_H
#define coupledSolver_H

#include "argList.H"
#include "Time.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class coupledSolver Declaration
\*---------------------------------------------------------------------------*/

class coupledSolver
{
    // Private data

        //- args
        argList args_;

        //- Flow properties dictionary
        dictionary solverProperties_;

        Switch verbosity_;

        Switch parallel_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        coupledSolver(const coupledSolver&);

        //- Disallow default bitwise assignment
        void operator=(const coupledSolver&);


protected:

    // Protected member functions

        //- Return flow properties dictionary
        const dictionary& solverProperties() const
        {
            return solverProperties_;
        }



public:

    //- Runtime type information
    TypeName("coupledSolver");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            coupledSolver,
            dictionary,
            (
                int argc, 
                char *argv[],
                const dictionary& dict
            ),
            (argc, argv, dict)
        );


    // Constructors

        //- Construct from components
        coupledSolver
        (
            int argc, 
            char *argv[],
            const dictionary& dict
        );

    // Selectors

        //- Select constructed from mesh
        static autoPtr<coupledSolver> New
        (
            int argc, 
            char *argv[]
        );


    // Destructor

        virtual ~coupledSolver();


    // Member Functions

        // Access

        //- Return mesh

        //- Return time
        const argList& args() const
        {
            return args_;
        }

        virtual void setTimeStep(scalar dtmin) = 0;

        //- Override boundary values with Riemann problem solution
        virtual void setBoundaryValues(word ,scalar ,scalar ,scalar ,scalar ) = 0;

        //- Get boundary values for 1D
        virtual scalar getScalarBCValues(const word&, const word& ) const = 0;

        //- Get boundary values for 1D
        virtual scalar getVectorBCValues(const word&, const word& ) const = 0;

        //- Get time step given CFL
        virtual scalar dtMin(const scalar) const = 0;

        //- Evolve the flow model
        virtual void evolve() = 0;

        //- Is verbose?
        inline Switch isVerbose() const
        {
            return verbosity_;
        }

        //- Is parallel?
        inline Switch isParallel() const
        {
            return parallel_;
        }

//        virtual scalar acousticCoNum() const = 0;

//        virtual scalar CoNum() const = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

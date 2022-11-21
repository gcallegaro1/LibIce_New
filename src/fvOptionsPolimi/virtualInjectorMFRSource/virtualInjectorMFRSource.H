/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::fv::SemiImplicitSource

Description
    Semi-implicit source, described using an input dictionary.  The injection
    rate coefficients are specified as pairs of Su-Sp coefficients, i.e.

        \f[
            S(x) = S_u + S_p x
        \f]

    where
    \vartable
        S(x)    | net source for field 'x'
        S_u     | explicit source contribution
        S_p     | linearised implicit contribution
    \endvartable

    Example of the source specification:

    \verbatim
    <Type>SemiImplicitSourceCoeffs
    {
        volumeMode      absolute; // specific
        injectionRateSuSp
        {
            k           (30.7 0);
            epsilon     (1.5  0);
        }
    }
    \endverbatim

    Valid options for the \c volumeMode entry include:
    - absolute: values are given as \<quantity\>
    - specific: values are given as \<quantity\>/m3

SeeAlso
    Foam::fvOption

SourceFiles
    SemiImplicitSource.C

\*---------------------------------------------------------------------------*/

#ifndef virtualInjectorMFRSource_H
#define virtualInjectorMFRSource_H

#include "Tuple2.H"
#include "fvOption.H"
#include "cellSetOption.H"

#include "IOdictionary.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

// Forward declaration of classes


class virtualInjectorMFRSource;
typedef VectorSpace<Vector<scalar>, scalar, 2> pair;


/*---------------------------------------------------------------------------*\
                     Class SemiImplicitSource Declaration
\*---------------------------------------------------------------------------*/

//template<class Type>
class virtualInjectorMFRSource
:
    public cellSetOption
{
public:

    // Public data



protected:

    // Protected data
        typedef VectorSpace<Vector<scalar>, scalar, 2> pair;

        //- Velocity field name, default = U
        word UName_;

        //- Density field name, default = rho
        word rhoName_;
        
        //- Volume normalisation
        scalar VDash_;
        scalar Cd_;
        scalar intensity_;
        scalar mass_;
        scalar SOI_;
        scalar delay_;

        //- Source field values
        List<pair> massFlowRateProfile_;
       // List<pair> velocityProfile_;
       // List<pair> temperatureProfile_;
        word fuel_;
        scalar temperature_;
        vector direction_;
        scalar d_;
        scalar dh_;

    // Protected functions


        void setFieldData(const dictionary& dict);
        scalar getTableValue(const List<pair>& table, const scalar value) const;
        scalar integrateTable(const List<pair>& table) const;

        scalar turbulentIntensity (const scalar dh, const scalar rho, const scalar mu, const scalar magU);
        scalar turbulentLengthScale (const scalar dh);
        
public:

    //- Runtime type information
    TypeName("virtualInjectorMFRSource");


    // Constructors

        //- Construct from components
        virtualInjectorMFRSource
        (
            const word& name,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );
//- Destructor
        virtual ~virtualInjectorMFRSource();

    // Member Functions

        // Access


            //- Return const access to the source field values

            inline const List<pair>& massFlowRateProfile() const;  
         //   inline const List<pair>& velocityProfile() const;
          //  inline const List<pair>& temperatureProfile() const;


        // Edit


            //- Return access to the source field values
            inline List<pair>& massFlowRateProfile();
          //  inline List<pair>& velocityProfile();
          //  inline List<pair>& temperatureProfile();


        // Evaluation

            //- Add explicit contribution to equation
            virtual void addSup(const volScalarField&, fvMatrix<scalar>& eqn, const label fieldI);
            virtual void addSup(const volScalarField&, fvMatrix<vector>& eqn, const label fieldI);
        // I-O

            //- Write the source properties
            virtual void writeData(Ostream&) const;

            //- Read source dictionary
            virtual bool read(const dictionary& dict);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//#ifdef NoRepository
//#   include "virtualInjectorMFRSource.C"
//#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "virtualInjectorMFRSourceI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

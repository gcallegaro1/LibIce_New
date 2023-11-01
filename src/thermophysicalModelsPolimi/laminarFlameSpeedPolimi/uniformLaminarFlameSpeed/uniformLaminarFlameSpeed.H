/*---------------------------------------------------------------------------*\

Class
    uniformLaminarFlameSpeed

Description

SourceFiles
    uniformLaminarFlameSpeed.C


\*---------------------------------------------------------------------------*/

#ifndef uniformLaminarFlameSpeed_H
#define uniformLaminarFlameSpeed_H

#include "laminarFlameSpeed.H"
#include "thermoPhysicsTypes.H"

#include "janafThermo.H"
#include "perfectGas.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class uniformLaminarFlameSpeed Declaration
\*---------------------------------------------------------------------------*/

class uniformLaminarFlameSpeed
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;

        scalar Su0_;

    // Private member functions

        inline scalar SuRef
        (
            scalar phi
        ) const;

        inline scalar Su0pTphi
        (
            scalar p,
            scalar Tu,
            scalar phi,
            scalar Yres
        ) const;

        tmp<volScalarField> Su0pTphi
        (
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& phi,
            const volScalarField& egr
        ) const;


        //- Construct as copy (not implemented)
        uniformLaminarFlameSpeed(const uniformLaminarFlameSpeed&);

        void operator=(const uniformLaminarFlameSpeed&);


public:

        //- Runtime type information
        TypeName("uniform");

        // Constructors

        //- Construct from dictionary and psiuReactionThermo
        uniformLaminarFlameSpeed
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~uniformLaminarFlameSpeed();


    // Member functions

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> operator()() const;

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> SuFromBetaPDF
        (
            const volScalarField& Z,
            const volScalarField& Z2,
            scalar stoichiometricMixtureFraction,
            const volScalarField& alphaPDF,
            const volScalarField& betaPDF
        )  const
        {
            return operator()();
        }

        tmp<volScalarField> deltaL() const;
        
        tmp<volScalarField> alphaStoich() const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

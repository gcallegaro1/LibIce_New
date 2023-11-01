/*---------------------------------------------------------------------------*\

Class
    derricoLaminarFlameSpeed

Description

SourceFiles
    derricoLaminarFlameSpeed.C


\*---------------------------------------------------------------------------*/

#ifndef derricoLaminarFlameSpeed_H
#define derricoLaminarFlameSpeed_H

#include "laminarFlameSpeed.H"
#include "thermoPhysicsTypes.H"

#include "janafThermo.H"
#include "perfectGas.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class derricoLaminarFlameSpeed Declaration
\*---------------------------------------------------------------------------*/

class derricoLaminarFlameSpeed
:
    public laminarFlameSpeed
{
    // Private Data

        dictionary coeffsDict_;

        scalar B0_;
        scalar B1_;
        scalar B2_;
        scalar B3_;
        scalar B4_;

        scalar A0_;
        scalar A1_;
        scalar A2_;
        scalar A3_;
        scalar A4_;
        scalar phi0_;
        scalar alpha_;
        scalar beta_;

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
        derricoLaminarFlameSpeed(const derricoLaminarFlameSpeed&);

        void operator=(const derricoLaminarFlameSpeed&);


public:

        //- Runtime type information
        TypeName("derrico");

        // Constructors

        //- Construct from dictionary and psiuReactionThermo
        derricoLaminarFlameSpeed
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~derricoLaminarFlameSpeed();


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

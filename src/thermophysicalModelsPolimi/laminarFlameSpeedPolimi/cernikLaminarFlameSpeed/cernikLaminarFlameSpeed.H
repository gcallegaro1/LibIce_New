/*---------------------------------------------------------------------------*\

Class
    cernikLaminarFlameSpeed

Description

SourceFiles
    cernikLaminarFlameSpeed.C


\*---------------------------------------------------------------------------*/

#ifndef cernikLaminarFlameSpeed_H
#define cernikLaminarFlameSpeed_H

#include "laminarFlameSpeed.H"
#include "thermoPhysicsTypes.H"

#include "janafThermo.H"
#include "perfectGas.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class cernikLaminarFlameSpeed Declaration
\*---------------------------------------------------------------------------*/

class cernikLaminarFlameSpeed
:
    public laminarFlameSpeed
{
    // Private Data


    // Private member functions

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
        cernikLaminarFlameSpeed(const cernikLaminarFlameSpeed&);

        void operator=(const cernikLaminarFlameSpeed&);


public:

        //- Runtime type information
        TypeName("cernik");

        // Constructors

        //- Construct from dictionary and psiuReactionThermo
        cernikLaminarFlameSpeed
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Destructor

        ~cernikLaminarFlameSpeed();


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

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "psiReactionThermo.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::fixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }


}


Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::fixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedTotalUnburntEnthalpyFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }

}


Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::fixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{


    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }

}


Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::fixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedTotalUnburntEnthalpyFvPatchScalarField& tppsf
)
:
    fixedValueFvPatchScalarField(tppsf)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }

}


Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::fixedTotalUnburntEnthalpyFvPatchScalarField
(
    const fixedTotalUnburntEnthalpyFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(tppsf, iF)
{

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );

    gasProperties_.setSize(thermo.composition().Y().size());

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(thermo.composition().Y()[i].name())
            )
        );
    }

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fixedTotalUnburntEnthalpyFvPatchScalarField::updateCoeffs()
{

    //Pout << "update coeffs" << endl;

    if (updated())
    {
        return;
    }

    const basicThermo& bthermo = db().lookupObject<basicThermo>
    (
        "thermophysicalProperties"
    );

    const psiReactionThermo& thermo = db().lookupObject<psiReactionThermo>
    (
        "thermophysicalProperties"
    );
    
    const label patchi = patch().index();

    const scalarField& pw = thermo.p().boundaryField()[patchi];
    const volScalarField& p = thermo.p();
    


    volScalarField& Tu = const_cast<volScalarField&>
    (
        thermo.p().mesh().lookupObject<volScalarField>("Tu")
    );

    fvPatchScalarField& Tw =
        const_cast<fvPatchScalarField&>(Tu.boundaryField()[patchi]);

    Tw.evaluate();



    //Pout << "Tw evaluate" << endl;

    const PtrList<volScalarField>& Y = thermo.composition().Y();

    PtrList<volScalarField> Yunburnt(Y.size());

    forAll(Yunburnt, ns)
    {
            
        Yunburnt.set
        (
            ns,
            const_cast<volScalarField&>
            (
                thermo.p().mesh().lookupObject<volScalarField>(Y[ns].name()+"unburnt")
            )        
        );  

    }

    //Pout << "Yunburnt" << endl;
    
    /*
    PtrList<gasHThermoPhysics> gasProperties(Y.size());

    forAll(gasProperties, i)
    {
        gasProperties.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (thermo).specieThermos()[i]
            )
        );
    }
    */

    //Pout << "htotw" << endl;

    //scalarField htotw = bthermo.he(pw, Tw, patchi);
    scalarField htotw = bthermo.he(Tw, patchi);

    forAll(htotw, facei)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
        forAll(Y, ns)
        {
            mixture += Yunburnt[ns].boundaryField()[patchi][facei] * gasProperties_[ns];
        }
        htotw[facei] = mixture.Hs(pw[facei], Tw[facei]) + mixture.Hf();
    }

    //Pout << "pre operator" << endl;

    operator==(htotw);

    //Pout << "post operator" << endl;

    fixedValueFvPatchScalarField::updateCoeffs();

    //Pout << "updated return" << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        fixedTotalUnburntEnthalpyFvPatchScalarField
    );
}


// ************************************************************************* //

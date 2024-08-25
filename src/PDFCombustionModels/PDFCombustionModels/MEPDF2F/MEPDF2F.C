/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "MEPDF2F.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "multiComponentMixture.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(MEPDF2F, 0);

    addToRunTimeSelectionTable
    (
        PDFCombustionModel,
        MEPDF2F,
        dictionary
    );
}

const Foam::label Foam::MEPDF2F::nMEPDFFields = 2;
const Foam::scalar Foam::MEPDF2F::coeffsMEPDF[2] = {1.0, -1.0};


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MEPDF2F::MEPDF2F
(
    dictionary dict,
    const Time& T,
    PtrList<volScalarField>& Y,
    volScalarField& h,
    const volScalarField& Z,
    const volScalarField& rho,
    const psiReactionThermo& thermo,
    const compressible::momentumTransportModel& turbulence,
    const psiReactionThermophysicalTransportModel& thermophysicalTransport,
    multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
    label inertIndex
)
:
    PDFCombustionModel
    (
        dict,
        T,
        Y,
        h,
        Z,
        rho,
        thermo,
        turbulence,
        thermophysicalTransport,
        mvFields,
        inertIndex
    ),
    MEPDFFields_(nMEPDFFields),
    MEPDFDict_(dict.subDict("MEPDF")),
    sprayField_(readLabel(MEPDFDict_.lookup("sprayField"))),
    Cphi_(readScalar(MEPDFDict_.lookup("Cphi"))),
    minpMEPDF_(MEPDFDict_.lookupOrDefault("minpMEPDF", 1e-6)),
    minYMixing_(MEPDFDict_.lookupOrDefault("minYMixing", 1e-8)),
    Cbvar_(readScalar(MEPDFDict_.lookup("Cbvar"))),
    Sct_(dict.lookup("Sct")),
    TFuel_(readScalar(MEPDFDict_.lookup("TFuel"))),
    gasProperties_(thermo.composition().Y().size()),
    CbLim_(readScalar(MEPDFDict_.lookup("CbLim"))),

    nVarMixIter_(MEPDFDict_.lookupOrDefault("nVarMixIter", 1)),

    MEPDFZ_
    (
        IOobject
        (
            "MEPDFZ",
            h().mesh().time().timeName(),
            h().mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Z
    ),
    MEPDFZ2_
    (
        IOobject
        (
            "MEPDFZ2",
            h().mesh().time().timeName(),
            h().mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Z
    ),

    includeSpray_(MEPDFDict_.lookup("includeSpray")),

    includeSprayEvaporation_(MEPDFDict_.lookupOrDefault("includeSprayEvaporation", false)),

    chemistryPtr_
    (
        BasicChemistryModel<psiReactionThermo>::New(thermo)
    ),

    chemistry_(chemistryPtr_()),

    verbose_(MEPDFDict_.lookupOrDefault("verbose", false)),

    minYBa_(readScalar(MEPDFDict_.lookup("minYBa"))),
    minDTBa_(readScalar(MEPDFDict_.lookup("minDTBa"))),

    computeBA_(MEPDFDict_.lookupOrDefault("computeBA", true)),

    excludeZoneNames_(MEPDFDict_.lookup("excludeZoneNames"))

{



    if
    (
        (sprayField_ >= nMEPDFFields)
        ||
        (sprayField_ < 0)
    )
    {
        FatalErrorIn("sprayField could be 0 or 1") << abort(FatalError);
    }

    forAll(gasProperties_, i)
    {
        gasProperties_.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                    (thermo).specieThermos()[i]
            )
        );
    }

    initializeFields();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {
        volScalarField& pi = MEPDFFields()[nf].p();
        MEPDFfields_.add(pi);

        forAll(MEPDFFields_[nf].Y(), i)
        {
            const volScalarField& Yi = MEPDFFields()[nf].Y()[i];
            MEPDFfields_.add(Yi);
        }

        volScalarField& Zi = MEPDFFields()[nf].Z();
        MEPDFfields_.add(Zi);

        volScalarField& hi = MEPDFFields()[nf].h();
        MEPDFfields_.add(hi);

    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::MEPDF2F::~MEPDF2F()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::MEPDF2F::initializeFields()
{

    forAll(MEPDFFields_, i)
    {
        MEPDFFields_.set
        (
            i,
            new MEPDFstochasticField
            (
                thermo(),
                gasProperties_,
                i
            )
        );
    }

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        mvFields().add(MEPDFFields_[nf].p());

        mvFields().add(MEPDFFields_[nf].pZ());
        mvFields().add(MEPDFFields_[nf].Z());

        mvFields().add(MEPDFFields_[nf].ph());
        mvFields().add(MEPDFFields_[nf].h());

        forAll(Y(), i)
        {
            mvFields().add(MEPDFFields_[nf].Y()[i]);
            mvFields().add(MEPDFFields_[nf].pY()[i]);
        }

    }

}

/*
void Foam::MEPDF2F::solveChemistry
(
    CombustionModel<psiReactionThermo>& combustion,
    psiReactionThermo& thermo,
    volScalarField& rho,
    volScalarField& h
)
{

    PtrList<scalarField> Ytmp(thermo.composition().Y().size());
    forAll(Ytmp, ns)
    {
        Ytmp.set
        (
            ns,
            new scalarField(thermo.composition().Y()[ns].internalField())
        );
    }
    scalarField hTmp = h.internalField();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        forAll(thermo.composition().Y(), ns)
        {
            volScalarField::Internal& iY = thermo.composition().Y()[ns];
            iY = MEPDFFields_[nf].Y()[ns];
        }
        volScalarField::Internal& ih = h;
        ih = MEPDFFields_[nf].h().internalField();

        volScalarField::Internal& irho = rho;
        irho = MEPDFFields_[nf].rho().internalField();

        thermo.correct();

        combustion.correct(thermo.composition().Y(), ns);

        forAll()
        {
            MEPDFFields_[nf].Y()[ns] = combustion.R(
        }

    }

    // reset composition to average fields

}
*/

void Foam::MEPDF2F::correctThermo()
{
    for(label nf = 0; nf < nMEPDFFields; nf++)
    {
        MEPDFFields_[nf].correctThermo();
    }
}
// ************************************************************************* //

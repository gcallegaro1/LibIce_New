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

#include "MEPDFstochasticField.H"
#include "fvCFD.H"
#include "fixedMEPDFEnthalpyFvPatchScalarField.H"
#include "gradientMEPDFEnthalpyFvPatchScalarField.H"
#include "mixedMEPDFEnthalpyFvPatchScalarField.H"

#include "fixedMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "gradientMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "mixedMEPDFTotalEnthalpyFvPatchScalarField.H"
#include "inletOutletFvPatchFields.H"

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::MEPDFstochasticField::initialize()
{

    const PtrList<volScalarField>& Y = thermo_.composition().Y();

    forAll(Y, ns)
    {

        IOobject MEPDFYHeader
        (
             "MEPDF" + Y[ns].name() + Foam::name(fieldIndex_),
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ
        );
        
        if(MEPDFYHeader.typeHeaderOk<volScalarField>(true))
        {
                        
            MEPDFY_.set
            (
                ns,
                new volScalarField
                (
                    IOobject
                    (
                        "MEPDF" + Y[ns].name() + Foam::name(fieldIndex_),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    Y[ns].mesh()
                )
            );
        }
        else
        {

            IOobject MEPDFYdefaultHeader
            (
                 "MEPDFYdefault" + Foam::name(fieldIndex_),
                mesh_.time().timeName(),
                mesh_,
                IOobject::MUST_READ
            );
            
            if(MEPDFYdefaultHeader.typeHeaderOk<volScalarField>(true))
            {   
            
                Info << "Initializing MEPDF" << Y[ns].name() << " with " <<  "MEPDFYdefault" + Foam::name(fieldIndex_) << endl;

                volScalarField MEPDFYdefault
                (
                    IOobject(MEPDFYdefaultHeader),
                    Y[ns].mesh()
                );
                
                MEPDFY_.set
                (
                    ns,
                    new volScalarField
                    (
                        IOobject
                        (
                            "MEPDF" + Y[ns].name() + Foam::name(fieldIndex_),
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::READ_IF_PRESENT,
                            IOobject::AUTO_WRITE
                        ),
                        MEPDFYdefault
                    )
                );                    

            }
            else
            {
                MEPDFY_.set
                (
                    ns,
                    new volScalarField
                    (
                        IOobject
                        (
                            "MEPDF" + Y[ns].name() + Foam::name(fieldIndex_),
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::READ_IF_PRESENT,
                            IOobject::AUTO_WRITE
                        ),
                        Y[ns]
                    )
                );                    
            }        
        }
                    
    }


    forAll(Y, ns)
    {
        
        wordList MEPDFBoundaryTypes(Y[ns].boundaryField().size());

        const volScalarField::Boundary& Ybf = Y[ns].boundaryField();

        MEPDFBoundaryTypes = Ybf.types();

        forAll(Ybf, patchi)
        {
            if (isA<fixedValueFvPatchScalarField>(Ybf[patchi]))
            {
                MEPDFBoundaryTypes[patchi] = fixedValueFvPatchScalarField::typeName;
            }
            else if
            (
                isA<zeroGradientFvPatchScalarField>(Ybf[patchi])
            )
            {
                MEPDFBoundaryTypes[patchi] = zeroGradientFvPatchScalarField::typeName;
            }
            else if (isA<inletOutletFvPatchScalarField>(Ybf[patchi]))
            {
                MEPDFBoundaryTypes[patchi] = inletOutletFvPatchScalarField::typeName;
            }
        }

    
        pMEPDFY_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "pMEPDF" + Y[ns].name() + Foam::name(fieldIndex_),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                Y[ns]*pMEPDF_,
                MEPDFBoundaryTypes
            )
        );

        volScalarField::Boundary& MYbf = pMEPDFY_[ns].boundaryFieldRef();

        forAll(Ybf, patchi)
        {
            if (isA<fixedValueFvPatchScalarField>(Ybf[patchi]))
            {
                MYbf[patchi] = Y[ns].boundaryField()[patchi]*pMEPDF_.boundaryField()[patchi];
            }
            else if (isA<inletOutletFvPatchScalarField>(Ybf[patchi]))
            {
                //MEPDFBoundaryTypes[patchi] = inletOutletFvPatchScalarField::typeName;

                inletOutletFvPatchScalarField& MYb = refCast<inletOutletFvPatchScalarField>
                (
                    const_cast<fvPatchScalarField&>(MYbf[patchi])
                );

                const inletOutletFvPatchScalarField& Yb = refCast<inletOutletFvPatchScalarField>
                (
                    const_cast<fvPatchScalarField&>(Y[ns].boundaryField()[patchi])
                );

                const inletOutletFvPatchScalarField& pb = refCast<inletOutletFvPatchScalarField>
                (
                    const_cast<fvPatchScalarField&>(pMEPDF_.boundaryField()[patchi])
                );
                
                MYb.refValue() = Yb.refValue() * pb.refValue();                
                
                if(MYb.refValue().size() > 0)
                {
                    Pout << "Y = " << pMEPDFY_[ns].name() << ", refValue = " << MYb.refValue() << ", Yb.refValue() = " << Yb.refValue() << ", pb.refValue() = " << pb.refValue() << endl;
                }
            }
            
        }
        
        pMEPDFY_[ns].correctBoundaryConditions();
        
        

    }

    forAll(Y, ns)
    {
        MEPDFRR_.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    "MEPDFRR" + Y[ns].name() + Foam::name(fieldIndex_),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName // replace with MEPDFYBoundaryTypes to be implemented
            )
        );
    }

}

void Foam::MEPDFstochasticField::initializeThermo()
{

    Info << "initializeThermo() - 1" << endl;

    volScalarField& hsi = MEPDFh_;
    volScalarField& phsi = pMEPDFh_;
    volScalarField& Cpi = MEPDFCp_;
    volScalarField& rhoi = MEPDFrho_;

    const volScalarField& Ti = MEPDFT_;
    const volScalarField& press = thermo_.p();

    const PtrList<volScalarField>& Yii = MEPDFY_;

    forAll(hsi, celli)
    {
        gasHThermoPhysics mixture = 0.0 * Yii[0][celli] * gasProperties_[0];
        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli] * gasProperties_[ns];
        }

        //hsi[celli] = mixture.Hs(press[celli], Ti[celli]);
        hsi[celli] = mixture.Ha(press[celli], Ti[celli]);
        //phsi[celli] = p()[celli]*mixture.Hs(press[celli], Ti[celli]);
        phsi[celli] = p()[celli]*mixture.Ha(press[celli], Ti[celli]);
        Cpi[celli] = mixture.Cp(press[celli], Ti[celli]);
        rhoi[celli] = mixture.rho(press[celli], Ti[celli]);

    }

    Info << "initializeThermo() - 2" << endl;

    volScalarField::Boundary& hbf = hsi.boundaryFieldRef();
    volScalarField::Boundary& phbf = phsi.boundaryFieldRef();
    volScalarField::Boundary& rhobf = rhoi.boundaryFieldRef();
    volScalarField::Boundary& Cpbf = Cpi.boundaryFieldRef();

    forAll(hsi.boundaryField(), patchi)
    {
        forAll(hsi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * Yii[0].boundaryField()[patchi][facei] * gasProperties_[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties_[ns];
            }

            //hbf[patchi][facei] = mixture.Hs(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            hbf[patchi][facei] = mixture.Ha(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            //phbf[patchi][facei] = p().boundaryField()[patchi][facei]*mixture.Hs(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            phbf[patchi][facei] = p().boundaryField()[patchi][facei]*mixture.Ha(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            rhobf[patchi][facei] = mixture.rho(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            Cpbf[patchi][facei] = mixture.Cp(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);

        }
    }

    Info << "initializeThermo() - 3" << endl;

    forAll(Ti.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = Ti.boundaryField()[patchi];
        fvPatchScalarField& ph = hbf[patchi];
        const fvPatchScalarField& pp = press.boundaryField()[patchi];
        fvPatchScalarField& pph = phbf[patchi];

        fvPatchScalarField& rhoh = rhobf[patchi];
        fvPatchScalarField& cph = Cpbf[patchi];

        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

                forAll(Yii, ns)
                {
                    mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties_[ns] ;
                }

                //ph[facei] = mixture.Hs(pp[facei], pT[facei]);
                //pph[facei] = p().boundaryField()[patchi][facei]*mixture.Hs(pp[facei], pT[facei]);
                ph[facei] = mixture.Ha(pp[facei], pT[facei]);
                pph[facei] = p().boundaryField()[patchi][facei]*mixture.Ha(pp[facei], pT[facei]);
                rhoh[facei] = mixture.rho(pp[facei], pT[facei]);
                cph[facei] = mixture.Cp(pp[facei], pT[facei]);

            }
        }

    }

    Info << "initializeThermo() - 4" << endl;
    hsi.correctBoundaryConditions();
    Info << "initializeThermo() - 5" << endl;
    phsi.correctBoundaryConditions();
    Info << "initializeThermo() - 6" << endl;


}

Foam::wordList Foam::MEPDFstochasticField::MEPDFhBoundaryTypes()
{

    wordList hBoundaryTypes(MEPDFT_.boundaryField().size());

    Info << "hBoundaryTypes.size() = " << hBoundaryTypes.size() << endl;

    const volScalarField::Boundary& tbf = MEPDFT_.boundaryField();

    hBoundaryTypes = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            //hBoundaryTypes[patchi] = fixedMEPDFEnthalpyFvPatchScalarField::typeName;
            hBoundaryTypes[patchi] = fixedMEPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            //hBoundaryTypes[patchi] = gradientMEPDFEnthalpyFvPatchScalarField::typeName;
            hBoundaryTypes[patchi] = gradientMEPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            //hBoundaryTypes[patchi] = mixedMEPDFEnthalpyFvPatchScalarField::typeName;
            hBoundaryTypes[patchi] = mixedMEPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
    }

    Info << "hBt = " << hBoundaryTypes << endl;

    return hBoundaryTypes;

}

void Foam::MEPDFstochasticField::correctThermo()
{

    volScalarField& hsi = MEPDFh_;
    volScalarField& phsi = pMEPDFh_;
    volScalarField& Cpi = MEPDFCp_;
    volScalarField& rhoi = MEPDFrho_;

    volScalarField& Ti = MEPDFT_;
    const volScalarField& press = thermo_.p();

    const PtrList<volScalarField>& Yii = MEPDFY_;

    // compute T from h and Y, re-update h

    forAll(hsi, celli)
    {

        gasHThermoPhysics mixture = 0.0 * Yii[0][celli] * gasProperties_[0];

        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli] * gasProperties_[ns];
        }

        //Ti[celli] = mixture.THs(hsi[celli], press[celli], 1000.0);
        //hsi[celli] = mixture.Hs(press[celli], Ti[celli]);

        Ti[celli] = mixture.THa(hsi[celli], press[celli], 1000.0);
        hsi[celli] = mixture.Ha(press[celli], Ti[celli]);

        //phsi[celli] = p()[celli]*mixture.Hs(press[celli], Ti[celli]);
        phsi[celli] = p()[celli]*mixture.Ha(press[celli], Ti[celli]);
        Cpi[celli] = mixture.Cp(press[celli], Ti[celli]);
        rhoi[celli] = mixture.rho(press[celli], Ti[celli]);

    }

    volScalarField::Boundary& hbf = hsi.boundaryFieldRef();
    volScalarField::Boundary& phbf = phsi.boundaryFieldRef();
    volScalarField::Boundary& rhobf = rhoi.boundaryFieldRef();
    volScalarField::Boundary& Cpbf = Cpi.boundaryFieldRef();
    volScalarField::Boundary& Tbf = Ti.boundaryFieldRef();

    forAll(Ti.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = Ti.boundaryField()[patchi];
        fvPatchScalarField& ph = hbf[patchi];
        const fvPatchScalarField& pp = press.boundaryField()[patchi];
        fvPatchScalarField& pph = phbf[patchi];

        fvPatchScalarField& rhoh = rhobf[patchi];
        fvPatchScalarField& cph = Cpbf[patchi];

        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];

                forAll(Yii, ns)
                {
                    mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties_[ns] ;
                }

                //ph[facei] = mixture.Hs(pp[facei], pT[facei]);
                //pph[facei] = p().boundaryField()[patchi][facei]*mixture.Hs(pp[facei], pT[facei]);

                ph[facei] = mixture.Ha(pp[facei], pT[facei]);
                pph[facei] = p().boundaryField()[patchi][facei]*mixture.Ha(pp[facei], pT[facei]);

            }
        }

    }

    forAll(hsi.boundaryField(), patchi)
    {
        forAll(hsi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * Yii[0].boundaryField()[patchi][facei] * gasProperties_[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties_[ns];
            }

            //Tbf[patchi][facei] = mixture.THs(hbf[patchi][facei], press.boundaryField()[patchi][facei],  1000.0);
            //hbf[patchi][facei] = mixture.Hs(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);

            Tbf[patchi][facei] = mixture.THa(hbf[patchi][facei], press.boundaryField()[patchi][facei],  1000.0);
            hbf[patchi][facei] = mixture.Ha(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);

            //phbf[patchi][facei] = p().boundaryField()[patchi][facei]*mixture.Hs(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            phbf[patchi][facei] = p().boundaryField()[patchi][facei]*mixture.Ha(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);

            rhobf[patchi][facei] = mixture.rho(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
            Cpbf[patchi][facei] = mixture.Cp(press.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);

        }
    }


    hsi.correctBoundaryConditions();
    phsi.correctBoundaryConditions();

    Info << "Field " << fieldIndex_ << ", max T = " << max(MEPDFT_).value() << ", min T = " << min(MEPDFT_).value() << endl;
    Info << "Field " << fieldIndex_ << ", max Z = " << max(MEPDFZ_).value() << ", min Z = " << min(MEPDFZ_).value() << endl;

}

// ************************************************************************* //

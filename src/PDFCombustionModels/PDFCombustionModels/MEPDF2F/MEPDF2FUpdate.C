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

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::MEPDF2F::correct
(
    tmp<fv::convectionScheme<scalar>>& mvConvection,
    const surfaceScalarField& phi,
    const basicSprayCloud& parcels,
    const volScalarField& DpDt,
    psiReactionThermo& thermoAvg,
    volScalarField& rhoAvg,
    volScalarField& hAvg
)
{

    dimensionedScalar rSct = 1.0 / Sct_;


    volScalarField diffTurbSpecies = thermo().mu() + rSct * turbulence().mut();
    volScalarField diffSpecies = turbulence().mut();
    volScalarField nut = turbulence().nut();

    volScalarField invTauT = turbulence().epsilon()/turbulence().k();

    // solve p and Z
    // then solve species

    volScalarField deltaZ = MEPDFFields()[0].Z().oldTime() - MEPDFFields()[1].Z().oldTime();

    volScalarField pMEPDFt(0.0*MEPDFFields()[0].p());

    volScalarField hForMix = thermoAvg.he();

    forAll(hForMix, celli)
    {
        forAll(Y(), ns)
        {
            hForMix[celli] += Y()[ns][celli]*gasProperties_[ns].Hf();
        }
    }


    for(label nf = 0; nf < nMEPDFFields; nf++)
    {
        volScalarField& pi = MEPDFFields()[nf].p();

        if(nf < nMEPDFFields-1)
        {

            fvScalarMatrix pMEPDFEqn
            (
                fvm::ddt(rho(), pi)
              + mvConvection->fvmDiv(phi, pi)
              - fvm::laplacian(diffTurbSpecies, pi)
            );

            if(includeSpray_)
            {
                if(nf == sprayField_)
                {
                    pMEPDFEqn -= parcels.Srho();
                }
            }

            //Info << "with spray, max = " << max(parcels.Srho()).value() << endl;

            pMEPDFEqn.solve("Yi");

            pi.max(0.0);

            pMEPDFt += pi;

            if(verbose_)
            {
                Info << "max " << pi.name() << ", = " << max(pi).value() << ", min = " << min(pi).value() << endl;
            }
        }
        else
        {
            pi = 1.0 - pMEPDFt;

            if(verbose_)
            {
                Info << "max " << pi.name() << ", = " << max(pi).value() << ", min = " << min(pi).value() << endl;
            }
        }

    }


    const volScalarField& p0 = MEPDFFields()[0].p();
    const volScalarField& p1 = MEPDFFields()[1].p();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        const volScalarField& pi = MEPDFFields()[nf].p();

        //Info << "Field : " << nf << ", max pMEPDF = " << max(pi).value() << ", min pMEPDF = " << min(pi).value() << endl;

        //Info << "Solving Z for Field : " << nf << endl;

        volScalarField& pZi = MEPDFFields()[nf].pZ();
        volScalarField& Zi = MEPDFFields()[nf].Z();

        fvScalarMatrix ZEqn
        (
            fvm::ddt(rho(), pZi)
          + mvConvection->fvmDiv(phi, pZi)
          - fvm::laplacian(diffTurbSpecies, pZi)
        );

        //Info << "PRE baZ" << endl;

        /*
        volScalarField ba1 = coeffsMEPDF[nf] * (p0 * caZ[0]+ p1 * caZ[1]);

        forAll(ba1, celli)
        {
            if(Z()[celli] < 1e-3)
            {
                ba1[celli] = 0;
            }
            else if
            (
                mag(deltaZ[celli])/(Z()[celli]+SMALL) < Cbvar_
            )
            {
                ba1[celli] = 0;
            }
            else
            {
                if
                (
                    mag(deltaZ[celli])/(Z()[celli]+SMALL) < Cbvar_
                )
                {
                    ba1[celli] = 0;
                }
                else
                {
                    ba1[celli] /= deltaZ[celli];
                }
            }
        }
        */

        //volScalarField ba2 = 0.5 * Cphi_ * rho().oldTime() * invTauT * pi * (MEPDFZ_) ;

        //volScalarField ba = 0.0*ba1 + ba2;
        //volScalarField ba = ba2;

        //Info << "max baZ = " << max(ba).value() << ", min baZ = " << min(ba).value() << endl;

        //ZEqn -= ba;

        //ZEqn += fvm::Sp(0.5 * Cphi_ * rho().oldTime() * invTauT, pZi);

        if(includeSpray_)
        {
            if(nf == sprayField_)
            {
                ZEqn -= parcels.Srho();
            }
        }

        ZEqn.relax();

        ZEqn.solve("Yi");

        pZi.max(0.0);

        //Info << "Field " << nf << ", pZ : max = " << max(pZi).value() << ", min = " << min(pZi).value() << endl;

        forAll(rho(), celli)
        {
            if(pi[celli] > minpMEPDF_)
            {
                Zi[celli] = pZi[celli] / pi[celli];
            }
        }

        //Info << "Field " << nf << ", updated Z , max = " << max(Zi).value() << ", min = " << min(Zi).value() << endl;

        Zi.correctBoundaryConditions();
        pZi.correctBoundaryConditions();

    }

    const volScalarField& Z0 = MEPDFFields()[0].Z();
    const volScalarField& Z1 = MEPDFFields()[1].Z();

    MEPDFZ_ = p0*Z0 + p1*Z1;

    MEPDFZ2_ = p0*sqr(Z0-MEPDFZ_) + p1*sqr(Z1-MEPDFZ_);

    MEPDFZ2_.correctBoundaryConditions();

    volScalarField deltah = MEPDFFields()[0].h().oldTime() - MEPDFFields()[1].h().oldTime();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        #include "setCombustionModel.H"

        volScalarField pYt(0.0*MEPDFFields_[nf].Y()[0]);

        PtrList<volScalarField>& pY = MEPDFFields_[nf].pY();
        PtrList<volScalarField>& Yf = MEPDFFields_[nf].Y();
        const volScalarField& pi = MEPDFFields_[nf].p();

        forAll(pY, i)
        {

            const volScalarField& Y0 = MEPDFFields_[0].Y()[i];
            const volScalarField& Y1 = MEPDFFields_[1].Y()[i];

            if (i != inertIndex())
            {

                //Info << "Solving specie " << Y()[i].name() << " for Field : " << nf << endl;

                if(verbose_)
                {
                    Info << "Specie " << Y()[i].name() << ", RR max = " << max(MEPDFFields()[nf].RR()[i]).value() << ", RR min = " << min(MEPDFFields()[nf].RR()[i]).value() << endl;
                }

                volScalarField& pYi = MEPDFFields_[nf].pY()[i];

                fvScalarMatrix YEqn
                (
                    fvm::ddt(rho(), pYi)
                  + mvConvection->fvmDiv(phi, pYi)
                  - fvm::laplacian(diffTurbSpecies, pYi)
                  - MEPDFFields()[nf].p().oldTime()*MEPDFFields()[nf].RR()[i]
                );

                volScalarField deltaYTransDiff =
                                                    - mvConvection->fvcDiv(phi, pYi)
                                                    + fvc::laplacian(diffSpecies, pYi);


                volScalarField deltaY = Y0.oldTime() - Y1.oldTime();


                if(includeSpray_)
                {
                    if(nf == sprayField_)
                    {
                        YEqn -= parcels.Srho(i);
                    }
                }

                YEqn.relax();

                YEqn.solve("Yi");

                pYi.max(0.0);
                pYt += pYi;

                //Info << "Field " << nf << ", specie: " << Y()[i].name() << ", max = " << max(pYi).value() << ", min = " << min(pYi).value() << endl;

            }

        }

        pY[inertIndex()] = pi - pYt;
        pY[inertIndex()].max(0.0);

        Info << "Field " << nf << ", updating composition" << endl;

        forAll(rho(), celli)
        {
            {
                scalar Yt = 0.0;

                forAll(Yf, i)
                {
                    if(i != inertIndex())
                    {
                        if( MEPDFFields()[nf].p()[celli] > SMALL)
                        {
                            Yf[i][celli] = pY[i][celli] / MEPDFFields()[nf].p()[celli];
                        }
                        Yt += Yf[i][celli];
                    }
                }

                Yf[inertIndex()][celli] = 1.0 - Yt;
            }
        }

        Info << "Field " << nf << ", updated composition" << endl;

        forAll(Yf, i)
        {
            Yf[i].correctBoundaryConditions();
            pY[i].correctBoundaryConditions();
        }

        volScalarField& pMhi = MEPDFFields()[nf].ph();
        volScalarField& hi = MEPDFFields()[nf].h();


        fvScalarMatrix EEqn
        (
            fvm::ddt(rho(), pMhi) + mvConvection->fvmDiv(phi, pMhi)
          + thermophysicalTransport().divq(pMhi)
          - pi*DpDt
        );

        volScalarField deltaHTransDiff =
                                            - mvConvection->fvcDiv(phi, pMhi)
                                            + fvc::laplacian(thermophysicalTransport().alphaEff(), pMhi)
                                            + pi*DpDt;


        if(includeSpray_)
        {
            if(nf == sprayField_)
            {
                if(!includeSprayEvaporation_)
                {
                    volScalarField ShMom
                    (
                        IOobject
                        (
                            "ShMom",
                            h().mesh().time().timeName(),
                            h().mesh(),
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        h().mesh(),
                        dimensionedScalar("zero", dimEnergy/dimVolume/dimTime, 0.0),
                        zeroGradientFvPatchScalarField::typeName
                    );

                    volScalarField::Internal& ShMomI = ShMom;

                    //Info << "PRE ShMom, max = " << max(ShMom).value()  << ", min = " << min(ShMom).value() << endl;

                    forAll(Y(), i)
                    {
                        //ShMomI += parcels.Srho(i)()*dimensionedScalar("Hs", dimEnergy/dimMass, gasProperties_[i].Hs(1e5, TFuel_));
                        ShMomI += parcels.Srho(i)()*dimensionedScalar("Hs", dimEnergy/dimMass, gasProperties_[i].Ha(1e5, TFuel_));
                    }

                    //Info << "POST ShMom, max = " << max(ShMom).value()  << ", min = " << min(ShMom).value() << endl;

                    EEqn -= ShMom;

                }
                else
                {
                    EEqn -= parcels.STotEnthalpy();
                }

            }
        }

        EEqn.relax();

        EEqn.solve("h");

        //Info << "Field " << nf << ", ph : max = " << max(pMhi).value() << ", min = " << min(pMhi).value() << endl;

        forAll(rho(), celli)
        {
            if( pi[celli] > SMALL)
            {
                hi[celli] = pMhi[celli] / pi[celli];
            }
        }

        //Info << "Field " << nf << ", updated h , max = " << max(pMhi).value() << ", min = " << min(pMhi).value() << endl;

        hi.correctBoundaryConditions();
        pMhi.correctBoundaryConditions();

    }

    #include "mixing.H"

    #include "varianceGeneration.H"

    correctThermo();
    updateAverageFields();

}

void Foam::MEPDF2F::updateAverageFields()
{

    forAll(Y(), ns)
    {
        Y()[ns] =  MEPDFFields_[0].p() * MEPDFFields_[0].Y()[ns] + MEPDFFields_[1].p() * MEPDFFields_[1].Y()[ns];
        Y()[ns].correctBoundaryConditions();
        Info << "Specie " << Y()[ns].name() << ", max = " << max(Y()[ns]).value() << ", min = " << min(Y()[ns]).value() << endl;
    }

    //Info << "pre H max = " << max(h()).value() << ", pre H min = " << min(h()).value() << endl;

    h() =  MEPDFFields_[0].p() * MEPDFFields_[0].h() + MEPDFFields_[1].p() * MEPDFFields_[1].h();

    //Info << "post H max = " << max(h()).value() << ", post H min = " << min(h()).value() << endl;

    forAll(h(), celli)
    {
        forAll(Y(), ns)
        {
            h()[celli] -= Y()[ns][celli]*gasProperties_[ns].Hf();
        }
    }

    //Info << "correct H max = " << max(h()).value() << ", correct H min = " << min(h()).value() << endl;

    h().correctBoundaryConditions();

    //Info << "correct bc H max = " << max(h()).value() << ", correct bc H min = " << min(h()).value() << endl;

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {
        forAll(Y(), ns)
        {
            Info << "Field : " << nf << ", species : " << Y()[ns].name() << ", max = " << max(Y()[ns]).value() << ", min = " << min(Y()[ns]).value() << endl;
        }

        Info << "Field : " << nf << ", max T = " << max(MEPDFFields_[nf].T()).value() << ", min = " << min(MEPDFFields_[nf].T()).value() << endl;

    }

    MEPDFZ_ =  MEPDFFields_[0].p() * MEPDFFields_[0].Z() + MEPDFFields_[1].p() * MEPDFFields_[1].Z();
    MEPDFZ_.correctBoundaryConditions();
}



// ************************************************************************* //

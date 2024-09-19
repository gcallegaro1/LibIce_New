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


    tmp<fv::convectionScheme<scalar> > mepdfmvConvection
    (
        fv::convectionScheme<scalar>::New
        (
            rho().mesh(),
            MEPDFfields_,
            phi,
            rho().mesh().divScheme("div(MEPDF)")
        )
    );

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
              + mepdfmvConvection->fvmDiv(phi, pi)
              //+ fvm::div(phi, pi, "div(phi,MEPDF)")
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

            pi.min(1.0);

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

    #include "computeCa.H"

    const volScalarField& Z0 = MEPDFFields()[0].Z();
    const volScalarField& Z1 = MEPDFFields()[1].Z();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        const volScalarField& pi = MEPDFFields()[nf].p();

        volScalarField& pZi = MEPDFFields()[nf].pZ();
        volScalarField& Zi = MEPDFFields()[nf].Z();

        #include "computeBz.H"

        fvScalarMatrix ZEqn
        (
            fvm::ddt(rho(), pi, Zi)
          + mepdfmvConvection->fvmDiv(phi*fvc::interpolate(pi),  Zi)
          //+ fvm::div(phi*fvc::interpolate(pi),  Zi, "div(phi,MEPDF)")
          - fvm::laplacian(diffTurbSpecies*pi, Zi)
          ==
            ba1Z
          + 0.5*pi*rho()*Cphi_*invTauT*Z()
          - fvm::SuSp(0.5*pi*rho()*Cphi_*invTauT,Zi)
        );


        if(includeSpray_)
        {
            if(nf == sprayField_)
            {
                ZEqn -= parcels.Srho();
            }
        }

        ZEqn.relax();

        ZEqn.solve("Yi");

        Zi.max(0.0);
        Zi.min(1.0);
        Zi.correctBoundaryConditions();

    }


    MEPDFZ_ = p0*Z0 + p1*Z1;

    MEPDFZ2_ = p0*sqr(Z0-MEPDFZ_) + p1*sqr(Z1-MEPDFZ_);

    MEPDFZ2_.correctBoundaryConditions();

    volScalarField deltah = MEPDFFields()[0].h().oldTime() - MEPDFFields()[1].h().oldTime();

    for(label nf = 0; nf < nMEPDFFields; nf++)
    {

        #include "setCombustionModel.H"

        volScalarField pYt(0.0*MEPDFFields_[nf].Y()[0]);

        PtrList<volScalarField>& Yf = MEPDFFields_[nf].Y();
        const volScalarField& pi = MEPDFFields_[nf].p();

        forAll(Y(), i)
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
                volScalarField& Yi = MEPDFFields_[nf].Y()[i];

                #include "computeBy.H"

                if(verbose_)
                {
                    Info << "Field : " << nf << ", specie " << Y()[i].name() << ", ba1Y max = " << max(ba1Y.internalField()).value() << ", ba1Y min = " << min(ba1Y.internalField()).value() << endl;
                }


                Info << "PRE EQN: Specie " << Yi.name() << ", max = " << max(Yi).value() << ", min = " << min(Yi).value() << endl;

                fvScalarMatrix YEqn
                (
                    fvm::ddt(rho(), pi, Yi)
                  + mepdfmvConvection->fvmDiv(phi*fvc::interpolate(pi), Yi)
                  //+ fvm::div(phi*fvc::interpolate(pi), Yi, "div(phi,MEPDF)")
                  - fvm::laplacian(diffTurbSpecies*pi, Yi)
                  //- MEPDFFields()[nf].p().oldTime()*MEPDFFields()[nf].RR()[i]
                  - pi*MEPDFFields()[nf].RR()[i]
                  ==
                    ba1Y
                  + 0.5*pi*rho()*Cphi_*invTauT*Y()[i]
                  - fvm::SuSp(0.5*pi*rho()*Cphi_*invTauT,Yi)
                );
                

                if(includeSpray_)
                {
                    if(nf == sprayField_)
                    {
                        YEqn -= parcels.Srho(i);
                    }
                }

                YEqn.relax();

                YEqn.solve("Yi");
                
                /*
                const volScalarField::Internal& rhoi = MEPDFFields_[nf].rho().internalField();
                volScalarField::Internal& Yii = Yi;
                
                forAll(Yii, celli)
                {
                    Yii[celli] +=  pi[celli]*MEPDFFields()[nf].RR()[i][celli]/rhoi[celli] * Yi.mesh().time().deltaTValue();
                }
                */
                
                Yi.min(1.0);
                Yi.max(0.0);

                Info << "POST EQN: Specie " << Yi.name() << ", max = " << max(Yi).value() << ", min = " << min(Yi).value() << endl;

            }

        }

        Info << "Field " << nf << ", updating composition" << endl;

        forAll(rho(), celli)
        {
            {
                scalar Yt = 0.0;

                forAll(Yf, i)
                {
                    if(i != inertIndex())
                    {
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
        }

        volScalarField& hi = MEPDFFields()[nf].h();

        volScalarField& ph0 = MEPDFFields()[0].ph();
        volScalarField& ph1 = MEPDFFields()[1].ph();

        volScalarField& h0 = MEPDFFields()[0].h();
        volScalarField& h1 = MEPDFFields()[1].h();

        volScalarField& T0 = MEPDFFields()[0].T();
        volScalarField& T1 = MEPDFFields()[1].T();

        volScalarField deltaTemp = mag(T0 - T1);

        #include "computeBh.H"

        if(verbose_)
        {
            Info << "Field : " << nf << ", H, ba1h max = " << max(ba1h.internalField()).value() << ", ba1h min = " << min(ba1h.internalField()).value() << endl;
        }

        fvScalarMatrix EEqn
        (
            fvm::ddt(rho(), pi, hi)
          + mepdfmvConvection->fvmDiv(phi*fvc::interpolate(pi), hi)
          //+ fvm::div(phi*fvc::interpolate(pi), hi, "div(phi,MEPDF)")
          - fvm::laplacian(pi*thermophysicalTransport().alphaEff(), hi)
          - pi*DpDt
          ==
            ba1h
          + 0.5*pi*rho()*Cphi_*invTauT*hForMix
          - fvm::SuSp(0.5*pi*rho()*Cphi_*invTauT,hi)
        );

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

        hi.correctBoundaryConditions();

    }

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

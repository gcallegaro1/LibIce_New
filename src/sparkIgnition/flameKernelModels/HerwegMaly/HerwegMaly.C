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

#include "HerwegMaly.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(HerwegMaly, 0);

    addToRunTimeSelectionTable
    (
        flameKernelModel,
        HerwegMaly,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::HerwegMaly::HerwegMaly
(
	const Time& runTime,
	const label kernelI,
	const dictionary& dict,
	dictionary& dictRestart,
    const ignitionSite& ignSite,
    const scalar& deltaLTherm,
    const scalar& Mac,
    const scalar& uprime,
    const scalar& k,
    const scalar& epsilon,
    const scalar& lTurb,
    const scalar& muu,
    const scalar& rhou,
    const scalar& rhob,
    const scalar& Tu,
    const scalar& Tb,
    const vector& flameKernelU,
    const scalar& Su,
    const scalar& XiEqStar
)
:
    flameKernelModel(runTime, kernelI, dict, dictRestart, ignSite, deltaLTherm, Mac, uprime, k, epsilon, lTurb, muu, rhou, rhob, Tu, Tb, flameKernelU, Su, XiEqStar),
    
    coeffsDict_(dict.subDict(typeName + "Coeffs")),
    CTay_(readScalar(coeffsDict_.lookup("CTay"))),
    TayLength_(0.0), 
    laminarStretch_(1.0),
    turbulentStretch_(1.0),
    includeTurbulentStretch_(true),
    turbulentStretchModel_(coeffsDict_.lookupOrDefault<word>("turbulentStretchModelType", "Bray")),
    AI0Bray_(0.117),
    BI0Bray_(-0.784),
    fullOutput_(false)
{
    Info << "Features of " << typeName << " 1D flame kernel model:" << endl;
    
    //- nSubCycles
    if(coeffsDict_.found("nSubCycles"))
    {
        nSubCycles_ = readLabel(coeffsDict_.lookup("nSubCycles"));
        Info << "nSubCycles = " << nSubCycles_ << endl;
    }
    else
    {
        Info << "nSubCycles = " << nSubCycles_ << " (default)" << endl;
    }
    
    
    //- AI0Bray
    if(coeffsDict_.found("AI0Bray"))
    {
        AI0Bray_ = readScalar(coeffsDict_.lookup("AI0Bray"));
        Info << "AI0Bray = " << AI0Bray_ << endl;
    }
    else
    {
        Info << "AI0Bray = " << AI0Bray_ << " (default)" << endl;
    }
    
    
    //- BI0Bray
    if(coeffsDict_.found("BI0Bray"))
    {
        BI0Bray_ = readScalar(coeffsDict_.lookup("BI0Bray"));
        Info << "BI0Bray = " << BI0Bray_ << endl;
    }
    else
    {
        Info << "BI0Bray = " << BI0Bray_ << " (default)" << endl;
    }
    
    
    //- includeTurbulentStretch
    if(coeffsDict_.found("includeTurbulentStretch"))
    {
        includeTurbulentStretch_ = Switch(coeffsDict_.lookup("includeTurbulentStretch"));
        Info << "includeTurbulentStretch = " << includeTurbulentStretch_ << endl;
    }
    else
    {
        Info << "includeTurbulentStretch = " << includeTurbulentStretch_ << " (default)" << endl;
    }
    
    
    //- turbulentStretchModel
    if (!(turbulentStretchModel_.match("Bray")) && !(turbulentStretchModel_.match("HerwegMaly")))
    {
        FatalErrorIn("HerwegMaly::HerwegMaly(const Time&, ... , scalar&)")
            << "Unknown turbulentStretchModel type "
            << turbulentStretchModel_ << nl << nl
            << "Valid turbulentStretchModel types are:" << nl
            << "Bray" << nl
	    << "HerwegMaly"
            << abort(FatalError);
    }     
    
    if(coeffsDict_.found("turbulentStretchModelType"))
    {
        Info << "turbulentStretchModel = " << turbulentStretchModel_ << endl;
    }
    else
    {
        Info << "turbulentStretchModel = " << turbulentStretchModel_ << " (default)" << endl;
    }
    
    
    //- fullOutput
    if(coeffsDict_.found("fullOutput"))
    {
        fullOutput_ = Switch(coeffsDict_.lookup("fullOutput"));
        Info << "fullOutput = " << fullOutput_ << endl;
    }
    else
    {
        Info << "fullOutput = " << fullOutput_ << " (default)" << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::HerwegMaly::~HerwegMaly()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::HerwegMaly::updateTayLength()
{
    TayLength_ = ::sqrt(10.0*muu_/rhou_*k_/epsilon_);
    
    if(fullOutput_)
    {
        Info << "1D kernel: Integral length = " << lTurb_*1000 << " [mm], user Taylor length = " << CTay_*TayLength_*1000 << " [mm], Taylor length = " << TayLength_*1000 << " [mm]" << endl;
    }

	return;    
}


bool Foam::HerwegMaly::TayIgnitionStart()
{   
    scalar userTayLength = CTay_*TayLength_;
    
    
    if(flameRadius_ > userTayLength)
    {
        if(!setTayIgnition_)
        {
            setTayIgnition_ = true;
            
            //- Modify the ignition time to model the laminar-to-turbulent 
            //  transition only when the flame kernel radius is greater than
            //  the user defined Taylor length scale.
            tIgnition_ = runTime_.value() - ignSite_.time();
            
            Info << "START laminar-to-turbulent transition of the 1D flame kernel model from Herweg and Maly" << endl;
            Info << "   Kernel radius: " << flameRadius_*1000 << " [mm], user Taylor length: " << userTayLength*1000 << " [mm], Taylor length: " << TayLength_*1000 << " [mm]" << endl;
            Info << "   User spark-advance: " << ignSite_.time() << ", current time: " << tIgnition_ << endl;
        }
    }

	return setTayIgnition_;    
}


void Foam::HerwegMaly::updateLaminarStretch()
{
    laminarStretch_ = 1.0 - Mac_*deltaLTherm_/Su_*2.0*drdtSub_/flameRadius_;
    
    if(fullOutput_)
    {
        Info << "1D kernel: I0Lam = " << laminarStretch_ << endl;
    }

	return;    
}

void Foam::HerwegMaly::updateTurbulentStretch()
{
    if(includeTurbulentStretch_)
    {    
        if(turbulentStretchModel_.match("Bray"))
        {
            turbulentStretch_ = BrayStretch();
        }
        else if(turbulentStretchModel_.match("HerwegMaly"))
        {
            turbulentStretch_ = HerwegMalyStretch();
        }
        else
        {
            FatalErrorIn("HerwegMaly::updateTurbulentStretch()")
            << "Not recognized turbulentStretchModel type "
            << turbulentStretchModel_ << nl << abort(FatalError);
        }
    }
    else
    {   
        turbulentStretch_ = 1.0;
    }
    
    if(fullOutput_)
    {
        Info << "1D kernel: I0Turb = " << turbulentStretch_ << endl;
    }

	return;    
}


scalar Foam::HerwegMaly::BrayStretch()
{    
    scalar tauI0 = Tb_/Tu_ - 1.0;

    scalar ReLIgn = uprime_*lTurb_/(muu_/rhou_);
    scalar Ka = 0.145*::sqr(uprime_/Su_)/::sqrt(ReLIgn);

    scalar I0Bray = min(1.0, AI0Bray_/(1.0+tauI0)*::pow(Ka, BI0Bray_));

	return I0Bray;    
}


scalar Foam::HerwegMaly::HerwegMalyStretch()
{    
    scalar I0HM = 
    min
    (
        1.0,
        1.0
        -
        ::sqrt
        (
            deltaLTherm_/(15.0*lTurb_)
        )
        *
        ::pow
        (
            uprime_/Su_
            ,
            1.5
        )
        - 2.0 * deltaLTherm_/flameRadius_*rhou_/rhob_
    );

	return I0HM;    
}


void Foam::HerwegMaly::updateKernelGrowthRate()
{
    scalar deltaR = flameRadius_-flameRadiusOld_;
    
    drdt_ = deltaR/runTime_.deltaTValue();
    
    if(fullOutput_)
    {
        Info << "1D kernel: drdt = " << drdt_ << endl;
    }

	return;    
}


void Foam::HerwegMaly::evolve()
{
    flameRadiusOld_ = flameRadius_;
    
    updateTayLength();
    
    updateTurbulentStretch();
    
    scalar dtRad = runTime_.deltaTValue()/nSubCycles_;   
    
    for(label i = 0; i < nSubCycles_; i++)
    {
        scalar curT = runTime_.value() - ignSite_.time() + scalar(i+1)*dtRad;
        
        updateLaminarStretch(); 
        
        if(TayIgnitionStart()) //- Model the laminar-to-turbulent transition of 1D flame kernel
        {

            scalar velForIgnition = ::sqrt
                                    (
                                        ::sqr(uprime_)
                                        +
                                        ::sqr(mag(flameKernelU_))
                                    );
                                    
//              scalar Adrk = ::pow(uprime_/(uprime_ + Su_), 0.5);
            scalar Adrk = ::pow(velForIgnition/(velForIgnition + Su_), 0.5);

            scalar Bdrk = ::pow
                            (
                                1.0 - ::exp
                                (
                                    -(flameRadius_-CTay_*TayLength_)/(lTurb_)
                                )
                                ,
                                0.5
                            );

            scalar Cdrk = ::pow
                            (
                                1.0 - ::exp
                                (
//                                        -(uprime_+Su_)/(lTurb_)*(curT-tIgnition_)
                                    -(velForIgnition+Su_)/(lTurb_)*(curT-tIgnition_)
                                )
                                ,
                                0.5
                            );

            if(laminarStretch_ < turbulentStretch_) //- Use laminar stretch if stronger than turbulent one
            {
                scalar Ddrk = 2.0*Mac_*deltaLTherm_/(flameRadius_*Su_);

                scalar Edrk = (rhob_/rhou_)/Su_+Ddrk;

                scalar Fdrk = 1.0 / Edrk;
                scalar Gdrk = 0;

                Gdrk = Adrk*Bdrk*Cdrk*(XiEqStar_-1)/Edrk;

                scalar AA = ::sqr(1.0/Gdrk);
                scalar BB = Ddrk - 2.0 * Fdrk/::sqr(Gdrk);
                scalar CC = ::sqr(Fdrk/Gdrk)-1;

                scalar DD = ::sqrt(::sqr(BB) - 4.0 * AA*CC);

                scalar sol1 = (-BB - DD)/(2.0*AA);
                scalar sol2 = (-BB + DD)/(2.0*AA);

                drdtSub_ = max(0,max(sol1,sol2));

            }
            else //- Use turbulent stretch
            {
                drdtSub_ =  (turbulentStretch_ + ::sqrt(turbulentStretch_)*Adrk*Bdrk*Cdrk*(XiEqStar_-1))*(rhou_/rhob_)*Su_ ;
            }

        }
        else //- Model the laminar-only 1D flame kernel evolution
        {
            scalar Adrk = rhou_/rhob_;
            scalar Bdrk = Su_;
            scalar Cdrk = 1.0+2.0*Adrk*Mac_*deltaLTherm_/(flameRadius_);
            drdtSub_ = Adrk*Bdrk/Cdrk;
        }

        flameRadius_ += drdtSub_*dtRad;
        
        if(fullOutput_)
        {
            Info << "1D kernel: flame radius = " << flameRadius_*1000 << " [mm], drdtSub = " << drdtSub_ << endl;
        }

/*
        Info << "delta R = " << flameRadius_-flameRadiusOld_
            << ", u' = " << uprime_
            << ", Li = " << lTurb_
            << ", drdtSub = " << drdtSub_
            << ", Sl0 = " << rhou_/rhob_*Su_
            << ", Sl0 = " << Su_
            << ", radius = " << flameRadius_ << endl;
*/
    }
    
    updateKernelGrowthRate();

	return;    
}


// ************************************************************************* //

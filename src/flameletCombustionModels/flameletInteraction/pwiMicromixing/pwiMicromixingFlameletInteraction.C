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

#include "pwiMicromixingFlameletInteraction.H"
#include "fvMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "autoPtr.H"
#include "pdfFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(pwiMicromixingFlameletInteraction, 0);

addToRunTimeSelectionTable
(
    flameletInteractionModel,
    pwiMicromixingFlameletInteraction,
    dictionary
);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

pwiMicromixingFlameletInteraction::pwiMicromixingFlameletInteraction
(
    const dictionary& dict,
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets,
    const PtrList<volScalarField>& Fi,
    const volScalarField& rho,
    const volScalarField& Z,
    const volScalarField& Z2,
    const scalar& stoichiometricMixtureFraction
)
:
    flameletInteractionModel(dict, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction),
    Q_(flamelets.size()),
    tau_(flamelets.size()),
    Cmix_(readScalar(dict.lookup("Cmix")))

{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

pwiMicromixingFlameletInteraction::~pwiMicromixingFlameletInteraction()
{}

void pwiMicromixingFlameletInteraction::computeInteraction
(
    const volScalarField& k, 
    const volScalarField& epsilon, 
    const volScalarField& mu,
    const labelList& flameletInjectorIndexing
)
{
    label nf = flamelets_.size();
    
    scalarField VMesh = Z_.mesh().V();
    
    List<scalarField> pdfValue(Z_.size());
    
    forAll(pdfValue, x)
    {
        pdfValue[x] = flamelets_[0]->Y()[0] * 0.0;
    }
    
    volVectorField Cmesh = flamelets_[0]->Y()[0].mesh().C();
    
    scalarField zi = Cmesh.component(0);
        
    forAll(Z_, CFDcelli)
    {

        const scalar& Zi = Z_[CFDcelli];
        
        const scalar Z2i = Z2_[CFDcelli];
        
        scalar alpha = Beta1(Zi, Z2i+SMALL);

        scalar beta = Beta2(Zi, Z2i+SMALL);
        
        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            Zi > minZ_
        )
        {
            
            scalar fMax = 1.0 / (1.0 + (beta - 1.0)/(alpha - 1.0));

            if(alpha > 500.0)
            {
                alpha = 500;
                beta = ((alpha - 1.0) - fMax * (alpha - 2.0))/fMax;
            }

            if(beta > 500.0)
            {
                beta = 500;
                alpha = (1.0 + fMax * (beta - 2.0))/(1.0 - fMax);
            }
            
            forAll(pdfValue[CFDcelli], RIFcelli)
            {
                pdfValue[CFDcelli][RIFcelli] = pdf(alpha, beta, zi[RIFcelli]);
            }
            
        }
    
    }
    
    List<scalarField> mk(nf);
    
    forAll(mk, i)
    {
        mk[i] = zi * 0.0;
    }
    
    for(label i = 0; i < nf; i++)
    {
        
        for(label z = 1; z < zi.size(); z++)
        {
            scalarField pdfZ(Z_.size(), 0.0);
            scalar sumPDF = 0.0;
            
            forAll(pdfZ, jj)
            {
                pdfZ[jj] = pdfValue[jj][z];
                sumPDF += pdfZ[jj] * (zi[z] - zi[z-1]);
            }
            
            mk[i][z] = sum(Fi_[i] * rho_.internalField() * pdfZ * (zi[z] - zi[z-1]) * VMesh);
            
            mk[i][z] /= (sumPDF + VSMALL);
            
        }
        
        Info << "max mk[i] = " << max(mk[i]) << endl;
    }
    
    scalarField nu = mu.internalField() / rho_.internalField();
    
    scalarField microMixingRate = pow(epsilon.internalField() / nu, 0.5);

    for(label i = 0; i < nf; i++)
    {
        for(label j = 0; j < nf; j++)
        {
            scalar num = 2.0 * sum(Fi_[i] * Fi_[j] * rho_.internalField() * VMesh);
            scalar den = sum((sqr(Fi_[i]) + sqr(Fi_[j])) * rho_.internalField() * VMesh);
            Q_[i][j] = num/(den+VSMALL);

            scalar numTau = sum
            (
                Fi_[i] * Fi_[j] * rho_.internalField() * VMesh
                *
                microMixingRate
            );

            tau_[i][j] = Cmix_ * den/(numTau+VSMALL);
            
            if(j != i && flamelets_[i]->isActive(Fi_[i]) && flamelets_[j]->isActive(Fi_[j]))
            {
                Info << "Interaction coefficient of flamelet " << i << " with flamelet " << j << " is " << Q_[i][j] 
                    << ", turbulent mixing time is " << tau_[i][j] << endl;
            }
        }
    }

    List<PtrList<scalarField> > Ystart(nf);
    forAll(Ystart, i)
    {
        label ns = flamelets_[i]->Y().size();
        Ystart[i].setSize(ns);
        forAll(Ystart[i], j)
        {
            Ystart[i].set
            (
                j,
                new scalarField(flamelets_[i]().Y()[j].internalField())
            );
        }
    }

    
    List<scalarField> hStart(nf);
    forAll(hStart, i)
    {
        hStart[i] = flamelets_[i]->thermo().he().internalField();
    }

    scalar deltaT = rho_.time().deltaTValue();

    // update species mass fractions
    
    forAll(flamelets_, ll)
    {
        if(flamelets_[ll]->isActive(Fi_[ll]))
        {
        
            PtrList<volScalarField>& Yf = flamelets_[ll]->Y();
            forAll(Yf, ns)
            {
            
                scalarField num(Ystart[ll][ns].size(), 0.0);
                scalarField den(Ystart[ll][ns].size(), 0.0);
            
                for(label kk = 0; kk < nf; kk++)
                {
                    num += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (mk[kk] * Ystart[kk][ns] - mk[ll] * Ystart[ll][ns]) * deltaT;
                    den += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (mk[kk] - mk[ll]) * deltaT;
                }
                
                num += mk[ll] * Ystart[ll][ns];
                den += mk[ll];
                
                for(label kk = 1; kk < Yf[ns].size(); kk++)
                {
                    Yf[ns][kk] = num[kk] / (den[kk] + SMALL);
                } 
                
                //Yf[ns].internalField() = num / (den + SMALL);
            
            }
            
        }
            
    }
        
    // update enthalpy
    
    forAll(flamelets_, ll)
    {
        if(flamelets_[ll]->isActive(Fi_[ll]))
        {

            volScalarField& hf = flamelets_[ll]->thermo().he();
        
            scalarField num(hf.size(), 0.0);
            scalarField den(hf.size(), 0.0);

            for(label kk = 0; kk < nf; kk++)
            {
               num += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (mk[kk] * hStart[kk] - mk[ll] * hStart[ll]) * deltaT;
               den += Q_[ll][kk]/(tau_[ll][kk]+SMALL) * (mk[kk] - mk[ll]) * deltaT;
            }
            
            num += mk[ll] * hStart[ll];
            den += mk[ll];
            
            for(label kk = 1; kk < hf.size(); kk++)
            {
               hf[kk] = num[kk] / (den[kk] + SMALL);
            }

            //hf.internalField() = num / (den + SMALL);
                
            flamelets_[ll]->thermo().correct();
            
        }
            
    }

}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

Application
    engineSwirl

Description
    Generates a swirling flow for engine calculations.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "mathematicalConstants.H"
#include "pdfFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "readChemistryProperties.H" 

    forAll(zValues, iz)
    {
                    
        forAll(segZ2Values, iz2i)
        {
            scalar zi = zValues[iz];
            scalar z2i = zi * (1.0 - zi) * segZ2Values[iz2i];
            
            //Info << "zi = " << zi << ", z2i = " << z2i << endl;            
                        
            scalar alpha = Beta1(zi, z2i);
            
            //Info << "alpha = " << alpha << endl;
            
            scalar beta = Beta2(zi, z2i);

            //Info << "beta = " << beta << endl;

            
            scalar zTest = 0.0;        
            scalar pdfIntegral = 0.0;
            forAll(mesh.C(), celli)
            {
                scalar curZ = mesh.C()[celli].x();
                //Info << "curZ = " << curZ << endl; 
                scalar curPdf = pdf(alpha, beta, curZ);
                //Info << "curPdf = " << curPdf << endl; 
                zTest += curZ * curPdf * mesh.V()[celli];

                
                pdfIntegral +=  curPdf * mesh.V()[celli];        
            }
            
            zTest /= pdfIntegral;
            
            Info << "curz = " << zi << ", segZ = " << segZ2Values[iz2i] << ", zTest = " << zTest << ", zErr = " << mag(zi-zTest)/zi * 100 << " %" << endl;
            
            // integrating the beta-pdf using trapezoid rule
            
            scalar nInterpolationLevels = 10;
            scalar epsilonPdfInterp = ::pow(10.0, -nInterpolationLevels);
            scalar NPdfInterp = 20;
            scalar MPdfInterp = 50;
            scalar maxMeshError = 1e-3; 


            scalarField nInterp(2*nInterpolationLevels);

            for(label i = 0; i < nInterpolationLevels; i++)
            {
                nInterp[i] = epsilonPdfInterp * ::pow(10.0, scalar(i));
            }

            label reverseIndex = 0;
            for(label i = 2*nInterpolationLevels-1; i >= nInterpolationLevels; i--)
            {
                nInterp[i] = 1.0 - nInterp[reverseIndex];
                reverseIndex++;
            }

            scalarField deltaInterp(nInterp.size()-1);

            for(label i = 0; i < nInterp.size()-1; i++)
            {

                scalar nIntervals = NPdfInterp;

                if(mag(nInterp[i+1]-0.9) < SMALL && mag(nInterp[i]-0.1) < SMALL)
                {   
                    nIntervals = MPdfInterp;
                }

                deltaInterp[i] = (nInterp[i+1]-nInterp[i])/nIntervals;

            }

            scalar curZIndex = 1;

            scalarField zArrayInterp(curZIndex);
            zArrayInterp[0] = epsilonPdfInterp;

            for(label i = 0; i < deltaInterp.size(); i++)
            {

                scalar curDelta = deltaInterp[i];
                //Info << "curDelta = " << curDelta << ", deltaInterp = " << deltaInterp[i] << endl;
                label nIntervals = NPdfInterp;

                if
                (
                    (nInterp[i+1] > 0.9 - SMALL)
                    &&
                    (nInterp[i+1] < 0.9 + SMALL)

                )
                {
                    nIntervals = MPdfInterp;
                }

                for(label kk = 0; kk < nIntervals; kk++)
                {
                    zArrayInterp.setSize(curZIndex+1);
                    zArrayInterp[curZIndex] = zArrayInterp[curZIndex-1] + curDelta;
                    curZIndex++;
                }

            }

            scalarField deltaZArrayInterp(zArrayInterp.size() - 1);

            forAll(deltaZArrayInterp, i)
            {
                deltaZArrayInterp[i] = zArrayInterp[i+1] - zArrayInterp[i];
            }
            
            //ssInfo << "zArrayInterp = " << zArrayInterp << endl;
                        
            scalar zTestInterp = 0.0;
            scalar sumPDFInterp = 0.0;
            
            for(label zai = 0; zai < zArrayInterp.size() - 1; zai++)
            {
                scalar zPlus = zArrayInterp[zai+1];
                scalar zMinus = zArrayInterp[zai];
                scalar pdfPlus = pdf(alpha, beta, zPlus);
                scalar pdfMinus = pdf(alpha, beta, zMinus);
                zTestInterp += 0.5*(zPlus*pdfPlus + zMinus*pdfMinus)*deltaZArrayInterp[zai];
                sumPDFInterp += 0.5*(pdfPlus + pdfMinus)*deltaZArrayInterp[zai];
            }
            
            zTestInterp /= sumPDFInterp;
            
            Info << "curz = " << zi << ", segZ = " << segZ2Values[iz2i] << ", zTestInterpzTestInterp = " << zTestInterp << ", zErr = " << mag(zi-zTestInterp)/zi * 100 << " %" << endl;

        }
    }
                        

    Info<< "\n end\n";

    return 0;
}


// ************************************************************************* //

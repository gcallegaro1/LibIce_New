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

#include "TRIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "pdfFunctions.H"
#include "interpolateXY.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

label TRIF::fuelIndexCFD() const
{
    return fuelIndexCFD_;
}

label TRIF::co2IndexCFD() const
{
    return co2IndexCFD_;
}
label TRIF::h2oIndexCFD() const
{
    return h2oIndexCFD_;
}
label TRIF::o2IndexCFD() const
{
    return o2IndexCFD_;
}
label TRIF::n2IndexCFD() const
{
    return n2IndexCFD_;
}
label TRIF::coIndexCFD() const
{
    return coIndexCFD_;
}
label TRIF::h2IndexCFD() const
{
    return h2IndexCFD_;
}
label TRIF::fuelIndex() const
{
    return fuelIndex_;
}
label TRIF::co2Index() const
{
    return co2Index_;
}
label TRIF::h2oIndex() const
{
    return h2oIndex_;
}
label TRIF::o2Index() const
{
    return o2Index_;
}
label TRIF::n2Index() const
{
    return n2Index_;
}
label TRIF::coIndex() const
{
    return coIndex_;
}
label TRIF::h2Index() const
{
    return h2Index_;
}

const labelList& TRIF::RRSpeciesIndexes() const
{
    return RRSpeciesIndexes_;
}

const labelList& TRIF::outputSpeciesIndexes() const
{
    return outputSpeciesIndexes_;
}

const bool& TRIF::computedVirtualSpeciesDistribution() const
{
    return computedVirtualSpeciesDistribution_;
}

bool& TRIF::computedVirtualSpeciesDistribution()
{
    return computedVirtualSpeciesDistribution_;
}

Switch TRIF::includeFuelEvaporationOnRR() const
{
    return includeFuelEvaporationOnRR_;
}
Switch TRIF::useApproximatedPow() const
{
    return useApproximatedPow_;
}

Switch TRIF::deltaPDF() const
{
    return deltaPDF_;
}

scalar TRIF::maxAlpha() const
{
    return maxAlpha_;
}
scalar TRIF::maxBeta() const
{
    return maxBeta_;
}
scalar TRIF::minSegZ() const
{
    return minSegZ_;
}

scalar TRIF::errMaxBetaPDF() const
{
    return errMaxBetaPDF_;
}

Switch TRIF::integrateSootInBetaPDF() const
{
    return integrateSootInBetaPDF_;
}
Switch TRIF::writeBetaPDFStats() const
{
    return writeBetaPDFStats_;
}
Switch TRIF::useInterpolationForBetaPDFIntegration() const
{
    return useInterpolationForBetaPDFIntegration_;
}
Switch TRIF::correctMeshError() const
{
    return correctMeshError_;
}

label TRIF::nInterpolationLevels() const
{
    return nInterpolationLevels_;
}
scalar TRIF::epsilonPdfInterp() const
{
    return epsilonPdfInterp_;
}

label TRIF::NPdfInterp() const
{
    return NPdfInterp_;
}
label TRIF::MPdfInterp() const
{
    return MPdfInterp_;
}

scalar TRIF::maxMeshError() const
{
    return maxMeshError_;
}

const scalarField& TRIF::nInterp() const
{
    return nInterp_;
}
const scalarField& TRIF::deltaInterp() const
{
    return deltaInterp_;
}

const scalarField& TRIF::zArrayInterp() const
{
    return zArrayInterp_;
}
const scalarField& TRIF::deltaZArrayInterp() const
{
    return deltaZArrayInterp_;
}

// parallel vectors

label TRIF::globalMeshSize() const
{
    return globalMeshSize_;
}
const PtrList<scalarField>& TRIF::Ypar() const
{
    return Ypar_;
}

const scalarField& TRIF::Zpar() const
{
    return Zpar_;
}
const scalarField& TRIF::volPar() const
{
    return volPar_;
}
const scalarField& TRIF::rhoPar() const
{
    return rhoPar_;
}

const scalarField& TRIF::sootPar() const
{
    return sootPar_;
}
const scalarField& TRIF::nsootPar() const
{
    return nsootPar_;
}
const scalarField& TRIF::fvPar() const
{
    return fvPar_;
}

const PtrList<scalarField>& TRIF::YOutputPar() const
{
    return YOutputPar_;
}

const scalarField& TRIF::virtualFuelZPar() const
{
    return virtualFuelZPar_;
}
const scalarField& TRIF::virtualCO2ZPar() const
{
    return virtualCO2ZPar_;
}
const scalarField& TRIF::virtualCOZPar() const
{
    return virtualCOZPar_;
}
const scalarField& TRIF::virtualH2OZPar() const
{
    return virtualH2OZPar_;
}
const scalarField& TRIF::virtualO2ZPar() const
{
    return virtualO2ZPar_;
}
const scalarField& TRIF::virtualN2ZPar() const
{
    return virtualN2ZPar_;
}
const scalarField& TRIF::virtualH2ZPar() const
{
    return virtualH2ZPar_;
}

const scalarField& TRIF::RRNOPar() const
{
    return RRNOPar_;
}
const scalarField& TRIF::RRNO2Par() const
{
    return RRNO2Par_;
}
const scalarField& TRIF::RRN2OPar() const
{
    return RRN2OPar_;
}

// vectors for interpolation

const SortableList<scalar>& TRIF::Zsort() const
{
    return Zsort_;
}

const scalarField& TRIF::zInterp() const
{
    return zInterp_;
}
const scalarField& TRIF::virtualFuelZInterp() const
{
    return virtualFuelZInterp_;
}
const scalarField& TRIF::virtualCO2ZInterp() const
{
    return virtualCO2ZInterp_;
}
const scalarField& TRIF::virtualCOZInterp() const
{
    return virtualCOZInterp_;
}
const scalarField& TRIF::virtualH2OZInterp() const
{
    return virtualH2OZInterp_;
}
const scalarField& TRIF::virtualO2ZInterp() const
{
    return virtualO2ZInterp_;
}
const scalarField& TRIF::virtualN2ZInterp() const
{
    return virtualN2ZInterp_;
}
const scalarField& TRIF::virtualH2ZInterp() const
{
    return virtualH2ZInterp_;
}


const PtrList<scalarField>& TRIF::YOutputInterp() const
{
    return YOutputInterp_;
}
const PtrList<scalarField>& TRIF::YInterp() const
{
    return YInterp_;
}
const scalarField& TRIF::RRNOInterp() const
{
    return RRNOInterp_;
}
const scalarField& TRIF::RRNO2Interp() const
{
    return RRNO2Interp_;
}
const scalarField& TRIF::RRN2OInterp() const
{
    return RRN2OInterp_;
}

const scalarField& TRIF::sootInterp() const
{
    return sootInterp_;
}
const scalarField& TRIF::nsootInterp() const
{
    return nsootInterp_;
}
const scalarField& TRIF::fvInterp() const
{
    return fvInterp_;
}

// vectors for beta-pdf integration using interpolation

const scalarField& TRIF::virtualFuelZForPDF() const
{
    return virtualFuelZForPDF_;
}
const scalarField& TRIF::virtualCO2ZForPDF() const
{
    return virtualCO2ZForPDF_;
}
const scalarField& TRIF::virtualCOZForPDF() const
{
    return virtualCOZForPDF_;
}
const scalarField& TRIF::virtualH2OZForPDF() const
{
    return virtualH2OZForPDF_;
}
const scalarField& TRIF::virtualO2ZForPDF() const
{
    return virtualO2ZForPDF_;
}
const scalarField& TRIF::virtualN2ZForPDF() const
{
    return virtualN2ZForPDF_;
}
const scalarField& TRIF::virtualH2ZForPDF() const
{
    return virtualH2ZForPDF_;
}

const PtrList<scalarField>& TRIF::YOutputForPDF() const
{
    return YOutputForPDF_;
}
const PtrList<scalarField>& TRIF::YForPDF() const
{
    return YForPDF_;
}

const scalarField& TRIF::RRNOForPDF() const
{
    return RRNOForPDF_;
}
const scalarField& TRIF::RRNO2ForPDF() const
{
    return RRNO2ForPDF_;
}
const scalarField& TRIF::RRN2OForPDF() const
{
    return RRN2OForPDF_;
}

const scalarField& TRIF::sootForPDF() const
{
    return sootForPDF_;
}
const scalarField& TRIF::nsootForPDF() const
{
    return nsootForPDF_;
}
const scalarField& TRIF::fvForPDF() const
{
    return fvForPDF_;
}

scalar TRIF::segZ2Min() const
{
    return segZ2Min_;
}
scalar TRIF::segZ2Max() const
{
    return segZ2Max_;
}
scalar TRIF::maxAlphaBetaValue() const
{
    return maxAlphaBetaValue_;
}

Switch TRIF::coarseFuelInterpolation() const
{
    return coarseFuelInterpolation_;
}

scalar TRIF::coeffZStoichForVirtualSpecies() const
{
    return coeffZStoichForVirtualSpecies_;
}
Switch TRIF::useCpCvRatioInVirtualSpecies() const
{
    return useCpCvRatioInVirtualSpecies_;
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //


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

#include "RIF.H"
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

label RIF::fuelIndexCFD() const
{
    return fuelIndexCFD_;
}

label RIF::co2IndexCFD() const
{
    return co2IndexCFD_;
}
label RIF::h2oIndexCFD() const
{
    return h2oIndexCFD_;
}
label RIF::o2IndexCFD() const
{
    return o2IndexCFD_;
}
label RIF::n2IndexCFD() const
{
    return n2IndexCFD_;
}
label RIF::coIndexCFD() const
{
    return coIndexCFD_;
}
label RIF::h2IndexCFD() const
{
    return h2IndexCFD_;
}
label RIF::fuelIndex() const
{
    return fuelIndex_;
}
label RIF::co2Index() const
{
    return co2Index_;
}
label RIF::h2oIndex() const
{
    return h2oIndex_;
}
label RIF::o2Index() const
{
    return o2Index_;
}
label RIF::n2Index() const
{
    return n2Index_;
}
label RIF::coIndex() const
{
    return coIndex_;
}
label RIF::h2Index() const
{
    return h2Index_;
}

const labelList& RIF::outputSpeciesIndexes() const
{
    return outputSpeciesIndexes_;
}

const labelList& RIF::RRSpeciesIndexes() const
{
    return RRSpeciesIndexes_;
}

const bool& RIF::computedVirtualSpeciesDistribution() const
{
    return computedVirtualSpeciesDistribution_;
}

bool& RIF::computedVirtualSpeciesDistribution()
{
    return computedVirtualSpeciesDistribution_;
}

Switch RIF::includeFuelEvaporationOnRR() const
{
    return includeFuelEvaporationOnRR_;
}
Switch RIF::useApproximatedPow() const
{
    return useApproximatedPow_;
}

Switch RIF::deltaPDF() const
{
    return deltaPDF_;
}

scalar RIF::maxAlpha() const
{
    return maxAlpha_;
}
scalar RIF::maxBeta() const
{
    return maxBeta_;
}
scalar RIF::minSegZ() const
{
    return minSegZ_;
}

scalar RIF::errMaxBetaPDF() const
{
    return errMaxBetaPDF_;
}

Switch RIF::integrateSootInBetaPDF() const
{
    return integrateSootInBetaPDF_;
}
Switch RIF::writeBetaPDFStats() const
{
    return writeBetaPDFStats_;
}
Switch RIF::useInterpolationForBetaPDFIntegration() const
{
    return useInterpolationForBetaPDFIntegration_;
}
Switch RIF::correctMeshError() const
{
    return correctMeshError_;
}

label RIF::nInterpolationLevels() const
{
    return nInterpolationLevels_;
}
scalar RIF::epsilonPdfInterp() const
{
    return epsilonPdfInterp_;
}

label RIF::NPdfInterp() const
{
    return NPdfInterp_;
}
label RIF::MPdfInterp() const
{
    return MPdfInterp_;
}

scalar RIF::maxMeshError() const
{
    return maxMeshError_;
}

const scalarField& RIF::nInterp() const
{
    return nInterp_;
}
const scalarField& RIF::deltaInterp() const
{
    return deltaInterp_;
}

const scalarField& RIF::zArrayInterp() const
{
    return zArrayInterp_;
}
const scalarField& RIF::deltaZArrayInterp() const
{
    return deltaZArrayInterp_;
}

// parallel vectors

label RIF::globalMeshSize() const
{
    return globalMeshSize_;
}

const PtrList<scalarField>& RIF::Ypar() const
{
    return Ypar_;
}

const PtrList<scalarField>& RIF::RRSpeciesPar() const
{
    return RRSpeciesPar_;
}

const scalarField& RIF::Zpar() const
{
    return Zpar_;
}
const scalarField& RIF::volPar() const
{
    return volPar_;
}
const scalarField& RIF::rhoPar() const
{
    return rhoPar_;
}

const scalarField& RIF::sootPar() const
{
    return sootPar_;
}
const scalarField& RIF::nsootPar() const
{
    return nsootPar_;
}
const scalarField& RIF::fvPar() const
{
    return fvPar_;
}

const PtrList<scalarField>& RIF::YOutputPar() const
{
    return YOutputPar_;
}

const scalarField& RIF::virtualFuelZPar() const
{
    return virtualFuelZPar_;
}
const scalarField& RIF::virtualCO2ZPar() const
{
    return virtualCO2ZPar_;
}
const scalarField& RIF::virtualCOZPar() const
{
    return virtualCOZPar_;
}
const scalarField& RIF::virtualH2OZPar() const
{
    return virtualH2OZPar_;
}
const scalarField& RIF::virtualO2ZPar() const
{
    return virtualO2ZPar_;
}
const scalarField& RIF::virtualN2ZPar() const
{
    return virtualN2ZPar_;
}
const scalarField& RIF::virtualH2ZPar() const
{
    return virtualH2ZPar_;
}

const scalarField& RIF::RRNOPar() const
{
    return RRNOPar_;
}
const scalarField& RIF::RRNO2Par() const
{
    return RRNO2Par_;
}
const scalarField& RIF::RRN2OPar() const
{
    return RRN2OPar_;
}

// vectors for interpolation

const SortableList<scalar>& RIF::Zsort() const
{
    return Zsort_;
}

const scalarField& RIF::zInterp() const
{
    return zInterp_;
}
const scalarField& RIF::virtualFuelZInterp() const
{
    return virtualFuelZInterp_;
}
const scalarField& RIF::virtualCO2ZInterp() const
{
    return virtualCO2ZInterp_;
}
const scalarField& RIF::virtualCOZInterp() const
{
    return virtualCOZInterp_;
}
const scalarField& RIF::virtualH2OZInterp() const
{
    return virtualH2OZInterp_;
}
const scalarField& RIF::virtualO2ZInterp() const
{
    return virtualO2ZInterp_;
}
const scalarField& RIF::virtualN2ZInterp() const
{
    return virtualN2ZInterp_;
}
const scalarField& RIF::virtualH2ZInterp() const
{
    return virtualH2ZInterp_;
}


const PtrList<scalarField>& RIF::YOutputInterp() const
{
    return YOutputInterp_;
}
const PtrList<scalarField>& RIF::YInterp() const
{
    return YInterp_;
}

const PtrList<scalarField>& RIF::RRSpeciesInterp() const
{
    return RRSpeciesInterp_;
}

const scalarField& RIF::RRNOInterp() const
{
    return RRNOInterp_;
}
const scalarField& RIF::RRNO2Interp() const
{
    return RRNO2Interp_;
}
const scalarField& RIF::RRN2OInterp() const
{
    return RRN2OInterp_;
}

const scalarField& RIF::sootInterp() const
{
    return sootInterp_;
}
const scalarField& RIF::nsootInterp() const
{
    return nsootInterp_;
}
const scalarField& RIF::fvInterp() const
{
    return fvInterp_;
}

// vectors for beta-pdf integration using interpolation

const scalarField& RIF::virtualFuelZForPDF() const
{
    return virtualFuelZForPDF_;
}
const scalarField& RIF::virtualCO2ZForPDF() const
{
    return virtualCO2ZForPDF_;
}
const scalarField& RIF::virtualCOZForPDF() const
{
    return virtualCOZForPDF_;
}
const scalarField& RIF::virtualH2OZForPDF() const
{
    return virtualH2OZForPDF_;
}
const scalarField& RIF::virtualO2ZForPDF() const
{
    return virtualO2ZForPDF_;
}
const scalarField& RIF::virtualN2ZForPDF() const
{
    return virtualN2ZForPDF_;
}
const scalarField& RIF::virtualH2ZForPDF() const
{
    return virtualH2ZForPDF_;
}

const PtrList<scalarField>& RIF::YOutputForPDF() const
{
    return YOutputForPDF_;
}
const PtrList<scalarField>& RIF::YForPDF() const
{
    return YForPDF_;
}

const PtrList<scalarField>& RIF::RRSpeciesForPDF() const
{
    return RRSpeciesForPDF_;
}

const scalarField& RIF::RRNOForPDF() const
{
    return RRNOForPDF_;
}
const scalarField& RIF::RRNO2ForPDF() const
{
    return RRNO2ForPDF_;
}
const scalarField& RIF::RRN2OForPDF() const
{
    return RRN2OForPDF_;
}

const scalarField& RIF::sootForPDF() const
{
    return sootForPDF_;
}
const scalarField& RIF::nsootForPDF() const
{
    return nsootForPDF_;
}
const scalarField& RIF::fvForPDF() const
{
    return fvForPDF_;
}

scalar RIF::segZ2Min() const
{
    return segZ2Min_;
}
scalar RIF::segZ2Max() const
{
    return segZ2Max_;
}
scalar RIF::maxAlphaBetaValue() const
{
    return maxAlphaBetaValue_;
}

Switch RIF::coarseFuelInterpolation() const
{
    return coarseFuelInterpolation_;
}

scalar RIF::coeffZStoichForVirtualSpecies() const
{
    return coeffZStoichForVirtualSpecies_;
}
Switch RIF::useCpCvRatioInVirtualSpecies() const
{
    return useCpCvRatioInVirtualSpecies_;
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //


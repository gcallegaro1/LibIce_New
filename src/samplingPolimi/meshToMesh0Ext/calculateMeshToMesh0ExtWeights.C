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

\*---------------------------------------------------------------------------*/

#include "meshToMesh0Ext.H"
#include "tetOverlapVolume.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::meshToMesh0Ext::calculateInverseDistanceWeights() const
{

    Info << "Foam::meshToMesh0Ext::calculateInverseDistanceWeights() START" << endl;

    if (debug)
    {
        InfoInFunction
            << "Calculating inverse distance weighting factors" << endl;
    }

    if (inverseDistanceWeightsPtr_)
    {
        FatalErrorInFunction
            << "weighting factors already calculated"
            << exit(FatalError);
    }

    //- Initialise overlap volume to zero
    V_ = 0.0;

    inverseDistanceWeightsPtr_ = new scalarListList(toMesh_.nCells());
    scalarListList& invDistCoeffs = *inverseDistanceWeightsPtr_;

    // get reference to source mesh data
    const labelListList& cc = fromMesh_.cellCells();
    const vectorField& centreFrom = fromMesh_.C();
    const vectorField& centreTo = toMesh_.C();


    forAll(cellAddressing_, celli)
    {

        //if (cellAddressing_[celli] != -1)
        if (cellAddressing_[celli] != -1 && cellAddressing_[celli] < (fromMesh_.C().internalField().size()))
        {

            bool set1 = false;
            bool set2 = false;
            bool set3 = false;
            bool set4 = false;
            bool set5 = false;


            const vector& target = centreTo[celli];
            scalar m = mag(target - centreFrom[cellAddressing_[celli]]);

            const labelList& neighbours = cc[cellAddressing_[celli]];

            // if the nearest cell is a boundary cell or there is a direct hit,
            // pick up the value
            label directCelli = -1;
            if (m < directHitTol || neighbours.empty())
            {
                directCelli = celli;
                set1 = true;
            }
            else
            {
                forAll(neighbours, ni)
                {
                    scalar nm = mag(target - centreFrom[neighbours[ni]]);
                    if (nm < directHitTol)
                    {
                        set2 = true;
                        directCelli = neighbours[ni];
                        break;
                    }
                }
            }

            if(directCelli >= cellAddressing_.size())
            {
                Info << "directCelli >= cellAddressing_.size(), directCelli = " << directCelli << ", cellAddressing.size = " << cellAddressing_.size()  << endl;
                if(set1) Info << "set 1" << endl;
                if(set2) Info << "set 2" << endl;
            } 

            if 
            (
                directCelli != -1
                &&
                directCelli < cellAddressing_.size()
            )
            {
                // Direct hit
                invDistCoeffs[celli].setSize(1);
                invDistCoeffs[celli][0] = 1.0;

                if(cellAddressing_[directCelli] < (fromMesh_.C().internalField().size()))
                {
                    //Info << "start V+" << endl;
                    //Info << "directCelli = " << directCelli << endl;
                    //Info << "cellAddressing_[directCelli] = " << cellAddressing_[directCelli] << endl;
                    //Info << "fromMesh_.V().size() = " << fromMesh_.V().size() << endl;
                    //Info << "fromMesh_.V()[cellAddressing_[directCelli]] = " << fromMesh_.V()[cellAddressing_[directCelli]] << endl;

                    //Info << "cellAddressing.size() << " << cellAddressing_.size() << endl;
                    V_ += fromMesh_.V()[cellAddressing_[directCelli]];

                    //Info << "end V+" << endl;
                }
                set3 = true;
            }
            else
            {

                set4 = true;

                invDistCoeffs[celli].setSize(neighbours.size() + 1);

                // The first coefficient corresponds to the centre cell.
                // The rest is ordered in the same way as the cellCells list.
                scalar invDist = 1.0/m;
                invDistCoeffs[celli][0] = invDist;
                scalar sumInvDist = invDist;

                // now add the neighbours
                forAll(neighbours, ni)
                {
                    invDist = 1.0/mag(target - centreFrom[neighbours[ni]]);
                    invDistCoeffs[celli][ni + 1] = invDist;
                    sumInvDist += invDist;
                }

                // divide by the total inverse-distance
                forAll(invDistCoeffs[celli], i)
                {
                    invDistCoeffs[celli][i] /= sumInvDist;
                }

                V_ +=
                    invDistCoeffs[celli][0]
                   *fromMesh_.V()[cellAddressing_[celli]];
                for (label i = 1; i < invDistCoeffs[celli].size(); i++)
                {
                    V_ +=
                        invDistCoeffs[celli][i]*fromMesh_.V()[neighbours[i-1]];
                }


            }

            if(invDistCoeffs[celli].size() < 1)
            {
                Info << "Found cell " << celli << " with zero size " << endl;
                Info << "directCelli = " << directCelli << endl;
                Info << "neighbours = " << neighbours.size() << endl;
                Info << "Set 1 = " << set1  << endl;
                Info << "Set 2 = " << set2  << endl;
                Info << "Set 3 = " << set3  << endl;
                Info << "Set 4 = " << set4  << endl;
                Info << "Set 5 = " << set5  << endl;
            }


        }
    }


/*
    forAll(cellAddressing_, celli)
    {
//        if (cellAddressing_[celli] != -1 )
        if (cellAddressing_[celli] != -1 && cellAddressing_[celli] < (fromMesh_.C().internalField().size()))
        {
            const vector& target = centreTo[celli];
            scalar m = mag(target - centreFrom[cellAddressing_[celli]]);

            const labelList& neighbours = cc[cellAddressing_[celli]];

            // if the nearest cell is a boundary cell or there is a direct hit,
            // pick up the value
            if
            (
                m < directHitTol                            // Direct hit
             || neighbours.empty()
            )
            {
                invDistCoeffs[celli].setSize(1);
                invDistCoeffs[celli][0] = 1.0;
            }
            else
            {
                invDistCoeffs[celli].setSize(neighbours.size() + 1);

                // The first coefficient corresponds to the centre cell.
                // The rest is ordered in the same way as the cellCells list.
                scalar invDist = 1.0/m;
                invDistCoeffs[celli][0] = invDist;
                scalar sumInvDist = invDist;

                // now add the neighbours
                forAll(neighbours, ni)
                {
                    invDist = 1.0/mag(target - centreFrom[neighbours[ni]]);
                    invDistCoeffs[celli][ni + 1] = invDist;
                    sumInvDist += invDist;
                }

                // divide by the total inverse-distance
                forAll(invDistCoeffs[celli], i)
                {
                    invDistCoeffs[celli][i] /= sumInvDist;
                }
            }
        }
    }
*/


    forAll(invDistCoeffs, coeffi)
    {
        if(invDistCoeffs[coeffi].size() < 1)
        {
            if(mapToMeshSubset_)
            {
                if(!(toMeshCellSubset_[coeffi] < 1))
                {
                    Info << "Celli = " << coeffi << ", weight has zero size = " << invDistCoeffs[coeffi].size() << ", cellAddressing = " << cellAddressing_[coeffi] << endl;
                }
            }
            else
            {
                Info << "Celli = " << coeffi << ", weight has zero size = " << invDistCoeffs[coeffi].size() << ", cellAddressing = " << cellAddressing_[coeffi] << endl;
            }
        }
    }

    Info << "Foam::meshToMesh0Ext::calculateInverseDistanceWeights() END" << endl;

}


void Foam::meshToMesh0Ext::calculateInverseVolumeWeights() const
{
    if (debug)
    {
        InfoInFunction
            << "Calculating inverse volume weighting factors" << endl;
    }

    if (inverseVolumeWeightsPtr_)
    {
        FatalErrorInFunction
            << "weighting factors already calculated"
            << exit(FatalError);
    }

    //- Initialise overlap volume to zero
    V_ = 0.0;

    inverseVolumeWeightsPtr_ = new scalarListList(toMesh_.nCells());
    scalarListList& invVolCoeffs = *inverseVolumeWeightsPtr_;

    const labelListList& cellToCell = cellToCellAddressing();

    tetOverlapVolume overlapEngine;

    forAll(cellToCell, celli)
    {
        const labelList& overlapCells = cellToCell[celli];

        if (overlapCells.size() > 0)
        {
            invVolCoeffs[celli].setSize(overlapCells.size());

            forAll(overlapCells, j)
            {
                label cellFrom = overlapCells[j];
                treeBoundBox bbFromMesh
                (
                    pointField
                    (
                        fromMesh_.points(),
                        fromMesh_.cellPoints()[cellFrom]
                    )
                );

                scalar v = overlapEngine.cellCellOverlapVolumeMinDecomp
                (
                    toMesh_,
                    celli,

                    fromMesh_,
                    cellFrom,
                    bbFromMesh
                );
                invVolCoeffs[celli][j] = v/toMesh_.V()[celli];

                V_ += v;
            }
        }
    }
}


void Foam::meshToMesh0Ext::calculateCellToCellAddressing() const
{
    if (debug)
    {
        InfoInFunction
            << "Calculating cell to cell addressing" << endl;
    }

    if (cellToCellAddressingPtr_)
    {
        FatalErrorInFunction
            << "addressing already calculated"
            << exit(FatalError);
    }

    //- Initialise overlap volume to zero
    V_ = 0.0;

    tetOverlapVolume overlapEngine;

    cellToCellAddressingPtr_ = new labelListList(toMesh_.nCells());
    labelListList& cellToCell = *cellToCellAddressingPtr_;


    forAll(cellToCell, iTo)
    {
        const labelList overLapCells =
            overlapEngine.overlappingCells(fromMesh_, toMesh_, iTo);
        if (overLapCells.size() > 0)
        {
            cellToCell[iTo].setSize(overLapCells.size());
            forAll(overLapCells, j)
            {
                cellToCell[iTo][j] = overLapCells[j];
                V_ += fromMesh_.V()[overLapCells[j]];
            }
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const Foam::scalarListList& Foam::meshToMesh0Ext::inverseDistanceWeights() const
{
    if (!inverseDistanceWeightsPtr_)
    {
        calculateInverseDistanceWeights();
    }

    return *inverseDistanceWeightsPtr_;
}


const Foam::scalarListList& Foam::meshToMesh0Ext::inverseVolumeWeights() const
{
    if (!inverseVolumeWeightsPtr_)
    {
        calculateInverseVolumeWeights();
    }

    return *inverseVolumeWeightsPtr_;
}


const Foam::labelListList& Foam::meshToMesh0Ext::cellToCellAddressing() const
{
    if (!cellToCellAddressingPtr_)
    {
        calculateCellToCellAddressing();
    }

    return *cellToCellAddressingPtr_;
}


// ************************************************************************* //

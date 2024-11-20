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

Description
    private member of meshToMesh0Ext.
    Calculates mesh to mesh addressing pattern (for each cell from one mesh
    find the closest cell centre in the other mesh).

\*---------------------------------------------------------------------------*/

#include "meshToMesh0Ext.H"
#include "SubField.H"

#include "indexedOctree.H"
#include "treeDataCell.H"
#include "treeDataFace.H"
#include "meshSearch.H"


const Foam::scalar Foam::meshToMesh0Ext::cellCentreDistanceTol = 1e-2;

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::meshToMesh0Ext::calcAddressing()
{
    if (debug)
    {
        InfoInFunction
            << "Calculating mesh-to-mesh cell addressing" << endl;
    }

    // set reference to cells
    const cellList& fromCells = fromMesh_.cells();
    const pointField& fromPoints = fromMesh_.points();

    // In an attempt to preserve the efficiency of linear search and prevent
    // failure, a RESCUE mechanism will be set up. Here, we shall mark all
    // cells next to the solid boundaries. If such a cell is found as the
    // closest, the relationship between the origin and cell will be examined.
    // If the origin is outside the cell, a global n-squared search is
    // triggered.

    // SETTING UP RESCUE

    // visit all boundaries and mark the cell next to the boundary.

    if (debug)
    {
        InfoInFunction << "Setting up rescue" << endl;
    }

    List<bool> boundaryCell(fromCells.size(), false);

    // set reference to boundary
    const polyPatchList& patchesFrom = fromMesh_.boundaryMesh();

    forAll(patchesFrom, patchi)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesFrom[patchi].faceCells();

        forAll(bCells, facei)
        {
            boundaryCell[bCells[facei]] = true;
        }
    }

    treeBoundBox meshBb(fromPoints);

    scalar typDim = meshBb.avgDim()/(2.0*cbrt(scalar(fromCells.size())));

    treeBoundBox shiftedBb
    (
        meshBb.min(),
        meshBb.max() + vector(typDim, typDim, typDim)
    );

    if (debug)
    {
        Info<< "\nMesh" << endl;
        Info<< "   bounding box           : " << meshBb << endl;
        Info<< "   bounding box (shifted) : " << shiftedBb << endl;
        Info<< "   typical dimension      :" << shiftedBb.typDim() << endl;
    }

    indexedOctree<treeDataCell> oc
    (
        treeDataCell(false, fromMesh_, polyMesh::CELL_TETS),
        //treeDataCell(false, fromMesh_, polyMesh::FACEDIAGTETS),
        shiftedBb,      // overall bounding box
        8,              // maxLevel
        10,             // leafsize
        6.0             // duplicity
    );

    if (debug)
    {
        oc.print(Pout, false, 0);
    }

    cellAddresses
    (
        cellAddressing_,
        toMesh_.cellCentres(),
        fromMesh_,
        boundaryCell,
        oc
    );

    forAll(toMesh_.boundaryMesh(), patchi)
    {
        const polyPatch& toPatch = toMesh_.boundaryMesh()[patchi];

        if (cuttingPatches_.found(toPatch.name()))
        {
            boundaryAddressing_[patchi].setSize(toPatch.size());

            cellAddresses
            (
                boundaryAddressing_[patchi],
                toPatch.faceCentres(),
                fromMesh_,
                boundaryCell,
                oc
            );
        }
        else if
        (
            patchMap_.found(toPatch.name())
         && fromMeshPatches_.found(patchMap_.find(toPatch.name())())
        )
        {
            const polyPatch& fromPatch = fromMesh_.boundaryMesh()
            [
                fromMeshPatches_.find(patchMap_.find(toPatch.name())())()
            ];

            if (fromPatch.empty())
            {
                WarningInFunction
                    << "Source patch " << fromPatch.name()
                    << " has no faces. Not performing mapping for it."
                    << endl;
                boundaryAddressing_[patchi].setSize(toPatch.size());
                boundaryAddressing_[patchi] = -1;
            }
            else
            {
                treeBoundBox wallBb(fromPatch.localPoints());
                scalar typDim =
                    wallBb.avgDim()/(2.0*sqrt(scalar(fromPatch.size())));

                treeBoundBox shiftedBb
                (
                    wallBb.min(),
                    wallBb.max() + vector(typDim, typDim, typDim)
                );

/*
                // Note: allow more levels than in meshSearch. Assume patch
                // is not as big as all boundary faces
                indexedOctree<treeDataFace> oc
                (
                    treeDataFace(false, fromPatch),
                    shiftedBb,  // overall search domain
                    12,         // maxLevel
                    10,         // leafsize
                    6.0         // duplicity
                );
*/

                // Note: allow more levels than in meshSearch. Assume patch
                // is not as big as all boundary faces
                indexedOctree<treeDataFace> oc
                (
                    treeDataFace(false, fromPatch),
                    shiftedBb,  // overall search domain
                    8,         // maxLevel
                    10,         // leafsize
                    3.0         // duplicity
                );


                const vectorField::subField centresToBoundary =
                    toPatch.faceCentres();

                boundaryAddressing_[patchi].setSize(toPatch.size());

                //scalar distSqr = sqr(wallBb.mag());
                scalar distSqr = sqr(GREAT);

                forAll(toPatch, toi)
                {
                    boundaryAddressing_[patchi][toi] = oc.findNearest
                    (
                        centresToBoundary[toi],
                        distSqr
                    ).index();
                }
            }
        }
    }

    if (debug)
    {
        InfoInFunction
            << "Finished calculating mesh-to-mesh cell addressing" << endl;
    }

}


void Foam::meshToMesh0Ext::cellAddresses
(
    labelList& cellAddressing_,
    const pointField& points,
    const fvMesh& fromMesh,
    const List<bool>& boundaryCell,
    const indexedOctree<treeDataCell>& oc,
    bool forceFind
) const
{


    Info << "Cell addresses" << endl;


    meshSearch ms(fromMesh);

    volScalarField outOfAddressing
    (
       IOobject
        (
            "outOfAddressing",
            toMesh_.time().timeName(),
            toMesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        toMesh_,
        dimensionedScalar("zero", dimless, 0.0)
    );

    labelList cellOutOfAddressing(0);

    List<bool> boundaryCellTarget(toMesh_.cells().size(), false);

    // set reference to boundary
    const polyPatchList& patchesTarget = toMesh_.boundaryMesh();

    forAll(patchesTarget, patchI)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesTarget[patchI].faceCells();

        forAll(bCells, faceI)
        {
            boundaryCellTarget[bCells[faceI]] = true;
        }
    }


    label nCellsOutsideAddressing = 0;

    // the implemented search method is a simple neighbour array search.
    // It starts from a cell zero, searches its neighbours and finds one
    // which is nearer to the target point than the current position.
    // The location of the "current position" is reset to that cell and
    // search through the neighbours continues. The search is finished
    // when all the neighbours of the cell are farther from the target
    // point than the current cell

    // set curCell label to zero (start)
    label curCell = 0;

    // set reference to cell to cell addressing
    const vectorField& centresFrom = fromMesh.cellCentres();
    const labelListList& cc = fromMesh.cellCells();

    if(mapToMeshSubset_) //REMOVE!!!<<<<<
    {
         Info << "Check if points size " << points.size()
         << " is equal to cell labels of target mesh size  " << toMeshCellSubset_.size() << endl;
    }   ///<<<<<<<<

    label nCellsMappedInSubset = 0;


    forAll(points, toI)
    {
        bool isPointToMap = true;

        if
        (
            mapToMeshSubset_
            &&
            (toMeshCellSubset_[toI] < 1)
        )
        {
            isPointToMap = false;
        }

        if(isPointToMap)
        {
            scalar localTol = cellCentreDistanceTol;

            bool isBoundary = false;

            // pick up target position
            const vector& p = points[toI];

            // set the sqr-distance
            scalar distSqr = magSqr(p - centresFrom[curCell]);

            bool closer;

            do
            {
                closer = false;

                // set the current list of neighbouring cells
                const labelList& neighbours = cc[curCell];

                forAll(neighbours, nI)
                {
                    scalar curDistSqr =
                        magSqr(p - centresFrom[neighbours[nI]]);

                    // search through all the neighbours.
                    // If the cell is closer, reset current cell and distance
                    if (curDistSqr < (1 - small)*distSqr)
                    {
                        curCell = neighbours[nI];
                        distSqr = curDistSqr;
                        closer = true;    // a closer neighbour has been found
                    }
                }
            } while (closer);

            cellAddressing_[toI] = -1;

            // Check point is actually in the nearest cell
            //if (fromMesh.pointInCell(p, curCell))
            if (fromMesh.primitiveMesh::pointInCell(p, curCell))
            {
                cellAddressing_[toI] = curCell;
            }
            else
            {
                // If curCell is a boundary cell then the point maybe either outside
                // the domain or in an other region of the doamin, either way use
                // the octree search to find it.
                if (boundaryCell[curCell])
                {
                    //cellAddressing_[toI] = oc.findInside(p);


                    isBoundary = true;

                    label corrShape = -1;

                    labelBits index = oc.findNode(0, p);

                    labelBits contentIndex = oc.nodes()[oc.getNode(index)].subNodes_[oc.getOctant(index)];

                    // Need to check for the presence of content, in-case the node is empty
                    if (oc.isContent(contentIndex))
                    {
                        labelList indices = oc.contents()[oc.getContent(contentIndex)];

                        forAll(indices, elemI)
                        {
                            label shapeI = indices[elemI];

                            if (oc.shapes().mesh().primitiveMesh::pointInCell(p, shapeI))
                            {
                                corrShape = shapeI;
                            }
                        }
                    }

                    cellAddressing_[toI] = corrShape;

                    if(cellAddressing_[toI] < 0)
                    {
    //                    Info << "boundary cell, cellAddressing < 0" << endl;
                    }

                }
                else
                {
                    // If not on the boundary search the neighbours
                    bool found = false;

                    // set the current list of neighbouring cells
                    const labelList& neighbours = cc[curCell];

                    forAll(neighbours, nI)
                    {
                        // search through all the neighbours.
                        // If point is in neighbour reset current cell
                        if (fromMesh.pointInCell(p, neighbours[nI]))
                        {
                            cellAddressing_[toI] = neighbours[nI];
                            found = true;
                            break;
                        }
                    }

                    if (!found)
                    {

                        cellOutOfAddressing.append(toI);

                    /*

                        // If still not found search the neighbour-neighbours

                        // set the current list of neighbouring cells
                        const labelList& neighbours = cc[curCell];

                        forAll(neighbours, nI)
                        {
                            // set the current list of neighbour-neighbouring cells
                            const labelList& nn = cc[neighbours[nI]];

                            forAll(nn, nI)
                            {
                                // search through all the neighbours.
                                // If point is in neighbour reset current cell
                                if (fromMesh.pointInCell(p, nn[nI]))
                                {
                                    cellAddressing_[toI] = nn[nI];
                                    found = true;
                                    break;
                                }
                            }
                            if (found) break;
                        }

                    */

    //                    Info << "PRE oc.findInside(p) 2" << endl;
                        // Still not found so us the octree
    //                    cellAddressing_[toI] = oc.findInside(p);

                        // START

                        label corrShape = -1;

                        labelBits index = oc.findNode(0, p);

        //                const node& nod = oc.nodes()[oc.getNode(index)];

                        labelBits contentIndex = oc.nodes()[oc.getNode(index)].subNodes_[oc.getOctant(index)];

                        // Need to check for the presence of content, in-case the node is empty
                        if (oc.isContent(contentIndex))
                        {
                            labelList indices = oc.contents()[oc.getContent(contentIndex)];

                            forAll(indices, elemI)
                            {
                                label shapeI = indices[elemI];

        //                        if (oc.shapes().contains(shapeI, p))
                                if (oc.shapes().mesh().primitiveMesh::pointInCell(p, shapeI))
                                {
                                    corrShape = shapeI;
                                }
                            }
                        }

                        // END

                        cellAddressing_[toI] = corrShape;

    //                    Info << "oc.findInside(p) 2" << endl;


                    }


                    if(cellAddressing_[toI] < 0)
                    {

                        cellAddressing_[toI] = fromMesh_.primitiveMesh::findCell(p);
    //                    Info << "fromMesh_.findCell(p)" << endl;
                    }

                    if(cellAddressing_[toI] < 0)
                    {
                        //                    Info << "looping over all cells and finding the closest one" << endl;
                        scalar minDistance = GREAT;
                        label cellAtMinDist = -1;
                        forAll(fromMesh.C(), fci)
                        {
                            scalar distance = mag(p - fromMesh.C()[fci]);
                            if(distance < minDistance)
                            {
                                minDistance = distance;
                                cellAtMinDist = fci;
                            }
                        }

                        //                    Info << "minDistance = " << minDistance << endl;
                        cellAddressing_[toI] = cellAtMinDist;
                        //                    Info << "found cell " << cellAtMinDist << " in the target mesh, location = " << fromMesh.C()[cellAtMinDist] << ", original point = " << p << endl;
                        if(fromMesh_.primitiveMesh::pointInCell(p, cellAtMinDist))
                        {
                            cellAddressing_[toI] = cellAtMinDist;
                        }
                        scalar tol = 1e-6;
                        bool foundBB = false;
                        while(!foundBB)
                        {
                            if(fromMesh_.pointInCellBB(p, cellAtMinDist, tol))
                            {
                                foundBB = true;
                                //      Info << "cell found in BB with tolerance = " << tol << endl;
                                cellAddressing_[toI] = cellAtMinDist;
                            }
                            else
                            {
                                tol *= 1.1;
                            }
                            if(tol > GREAT)
                            {
                                break;
                            }

                        }

                    }

                    if(cellAddressing_[toI] < 0)
                    {
                        //                    Info << "not found inside" << endl;
                    }
                }

                if(cellAddressing_[toI] < 0)
                {
    //                Info << "cellAddressing_[toI] < 0" << endl;

    //                cellAddressing_[toI] = curCell;

                    nCellsOutsideAddressing++;
                    cellsOutOfAddressing_.append(toI);

                    outOfAddressing[toI] = 1.0;

                    if(isBoundary && forceFind)
                    {
                        // if still not found, get the closest cell within the specified tolerance
    //                    forAll(fromMesh.C(), celli)
                        forAll(fromMesh.boundary(), patchi)
                        {
                            const fvPatch& patch = fromMesh.boundary()[patchi];

                            word name = patch.name();

                            label patchID = toMesh_.boundaryMesh().findPatchID(name);

                            label sizePatch = 0;
                            if(patchID > -1)
                            {
                                sizePatch = toMesh_.boundary()[patchID].size();
                            }

                            if
                            (
                                sizePatch > 0
                            )
                            {
                                forAll(patch, facei)
                                {
                                    label celli = patch.faceCells()[facei];

                                    const vector& centre = fromMesh.C()[celli];
                                    if(mag(points[toI] - centre) < localTol)
                                    {
                                        localTol = mag(points[toI] - centre);
                                        cellAddressing_[toI] = celli;
                                    }

                                }
                            }

                        }
                    }
                }

                if(cellAddressing_[toI] < 0)
                {
                    cellAddressing_[toI] = ms.findNearestCell(p);
                }

                if(cellAddressing_[toI] < 0)
                {
                    scalar minDistance = GREAT;
                    vector toCentre = points[toI];
                    label sourceCellIndexAtMinDistance = -1;
                    forAll(fromMesh.C(), fromCelli)
                    {
                        scalar curDist = mag(toCentre-fromMesh.C()[fromCelli]);

                        if(curDist < minDistance)
                        {
                            minDistance = curDist;
                            sourceCellIndexAtMinDistance = fromCelli;
                        }
                    }

                    Info << "Addressing for cell " << toI << " = " << toCentre
                    << " not found, min distance from sourceMesh is " << minDistance
                    << " is boundary = " << boundaryCellTarget[toI]
                    << " is boundary source = " << boundaryCell[sourceCellIndexAtMinDistance]
                    << endl;
                }


    /*
                    if (!found)
                    {
                        // Still not found so us the octree
                        cellAddressing_[toI] = oc.findInside(p);
                    }
    */
            }

            nCellsMappedInSubset++;
        }
        else
        {
            cellAddressing_[toI] = -1;
        }
    }

    forAll(cellAddressing_, celli)
    {
        if(cellAddressing_[celli] < 0)
        {
            if(mapToMeshSubset_)
            {
                if(toMeshCellSubset_[celli] < 1)
                {
                    outOfAddressing[celli] = 0;
                }
                else
                {
                    outOfAddressing[celli] = 1;
                }
            }
            else
            {
                outOfAddressing[celli] = 1;
            }
        }
        else
        {
            outOfAddressing[celli] = 0;
        }
    }

    forAll(cellOutOfAddressing, ci)
    {
        outOfAddressing[cellOutOfAddressing[ci]] = 1;
    }

    outOfAddressing.write();

    if (nCellsOutsideAddressing > 0)
    {
         Info<< "Found " << nCellsOutsideAddressing
             << " cells outside of the addressing" << nl
             << "Cell addressing size = " << cellAddressing_.size() << endl;
    }


}


// ************************************************************************* //

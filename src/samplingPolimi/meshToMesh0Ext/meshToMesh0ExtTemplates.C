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
#include "volFields.H"
#include "interpolationCellPoint.H"
#include "interpolationCellPointFace.H"
#include "interpolationCellPointWallModifiedPolimi.H"
#include "interpolationCellPointFacePolimi.H"
#include "interpolationCellPointPolimi.H"
#include "SubField.H"
#include "mixedFvPatchField.H"
#include "interpolationPointMVC.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::mapField
(
    Field<Type>& toF,
    const Field<Type>& fromVf,
    const labelList& adr,
    const CombineOp& cop
) const
{
    // Direct mapping of nearest-cell values

    forAll(toF, celli)
    {
        if (adr[celli] != -1)
        {
            cop(toF[celli], fromVf[adr[celli]]);
        }
    }

    // toF.map(fromVf, adr);
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolateField
(
    Field<Type>& toF,
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    const labelListList& adr,
    const scalarListList& weights,
    const CombineOp& cop
) const
{

    Info << "Foam::meshToMesh0Ext::interpolateField, 1" << endl;

    // Inverse volume weighted interpolation
    forAll(toF, celli)
    {
        const labelList& overlapCells = adr[celli];
        const scalarList& w = weights[celli];

        Type f = Zero;
        forAll(overlapCells, i)
        {
            label fromCelli = overlapCells[i];
            f += fromVf[fromCelli]*w[i];
            cop(toF[celli], f);
        }
    }
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolateField
(
    Field<Type>& toF,
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    const labelList& adr,
    const scalarListList& weights,
    const CombineOp& cop
) const
{

    Info << "Foam::meshToMesh0Ext::interpolateField, 2" << endl;

    // Inverse distance weighted interpolation

    // get reference to cellCells
    const labelListList& cc = fromMesh_.cellCells();

    forAll(toF, celli)
    {

        //Info << "celli = " << celli << ", toF.size() = " << toF.size() << endl;

        if (adr[celli] != -1)
        {
            const labelList& neighbours = cc[adr[celli]];
            const scalarList& w = weights[celli];

            //Info << "adr[celli] = " << adr[celli] << endl;
            //Info << "neighbours = " <<  cc[adr[celli]] << endl;

            //Info << "fromVf.size() = " << fromVf.size() << ", adr[celli] = " << adr[celli] << ", w.size() " << w.size() << endl;

            Type f = fromVf[adr[celli]]*w[0];

            for (label ni = 1; ni < w.size(); ni++)
            {
                //if( (fromVf.size() - 1) < (neighbours[ni - 1]) )
                /*
                {
                    Info << "fromVf.size() = " << fromVf.size() << ", neighbours[ni - 1] = " << neighbours[ni - 1] << endl;
                    Info << "ni = " << ni << ", w.size() = " << w.size() << endl;
                }
                */

                f += fromVf[neighbours[ni - 1]]*w[ni];
            }

            cop(toF[celli], f);
        }

        //Info << "celli = " << celli << ", adr = " << adr[celli] << ", end interpolation" << endl;
    }
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolateField
(
    Field<Type>& toF,
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    const labelList& adr,
    const vectorField& centres,
    const CombineOp& cop
) const
{

    Info << "Foam::meshToMesh0Ext::interpolateField, 3; cellsOutOfAddressing_ = " << cellsOutOfAddressing_.size() << endl;

    //interpolationCellPoint<Type> interpolator(fromVf);

    //interpolationCellPointFacePolimi<Type> interpolator(fromVf);
    //interpolationCellPointWallModifiedPolimi<Type> interpolator(fromVf);
    //interpolationCellPointPolimi<Type> interpolator(fromVf);
    //interpolationPointMVC<Type> interpolator(fromVf);


    //interpolationCellPoint<Type> interpolator(fromVf);
    
    // working
    interpolationCellPointPolimi<Type> interpolator(fromVf);

    forAll(toF, celli)
    {
        if (adr[celli] != -1)
        {
            cop
            (
                toF[celli],
                interpolator.interpolate
                (
                    centres[celli],
                    adr[celli]
                )
            );
        }
    }

    forAll(cellsOutOfAddressing_, ci)
    {
        label celli = cellsOutOfAddressing_[ci];
        {
            cop(toF[celli], fromVf[adr[celli]]);
            //if(fromVf.name() == "N2")
            //{
            //    Info << "celli = "  << celli << ", adr = " << adr[celli] << ", size = " << fromVf.size() << ", value = " << fromVf[adr[celli]] << ", mapped = " << toF[celli] << endl;
            //}
        }
    }


    /*
    forAll(cellsOutOfAddressing_, ci)
    {
        label celli = cellsOutOfAddressing_[ci];
        {
            cop(toF[celli], fromVf[adr[celli]]);
            //if(fromVf.name() == "N2")
            //{
            //    Info << "celli = "  << celli << ", adr = " << adr[celli] << ", size = " << fromVf.size() << ", value = " << fromVf[adr[celli]] << ", mapped = " << toF[celli] << endl;
            //}
        }
    }

    forAll(cellsOutOfAddressing_, ci)
    {
        label celli = cellsOutOfAddressing_[ci];
        forAll(toMesh().cellCells()[celli], cci)
        {
            label neiCell = toMesh().cellCells()[celli][cci];
            cop(toF[neiCell], fromVf[adr[neiCell]]);
            
            forAll(toMesh().cellCells()[neiCell], ccci)
            {
                label neineiCell = toMesh().cellCells()[celli][ccci];
                cop(toF[neineiCell], fromVf[adr[neineiCell]]);
            }
        }
    }

    label nBoundaryCells = 0;
    label nBoundaryCellsFrom = 0;
    label totCells = toMesh_.cells().size();

    List<bool> boundaryCell(toMesh_.cells().size(), false);

    // set reference to boundary
    const polyPatchList& patchesTo = toMesh_.boundaryMesh();

    forAll(patchesTo, patchI)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesTo[patchI].faceCells();

        forAll(bCells, faceI)
        {
            boundaryCell[bCells[faceI]] = true;
            nBoundaryCells++;
        }
    }

    List<bool> boundaryCellFrom(fromMesh_.cells().size(), false);

    // set reference to boundary
    const polyPatchList& patchesFrom = fromMesh_.boundaryMesh();

    forAll(patchesFrom, patchI)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesFrom[patchI].faceCells();

        forAll(bCells, faceI)
        {
            boundaryCellFrom[bCells[faceI]] = true;
            nBoundaryCells++;
        }
    }
    
    forAll(toF, celli)
    {
        if(boundaryCellFrom[adr[celli]])
        {
            toF[celli] = fromVf[adr[celli]];
        }
    }

    */

/*

    label nBoundaryCells = 0;
    label nBoundaryCellsFrom = 0;
    label totCells = toMesh_.cells().size();

    List<bool> boundaryCell(toMesh_.cells().size(), false);

    // set reference to boundary
    const polyPatchList& patchesTo = toMesh_.boundaryMesh();

    forAll(patchesTo, patchI)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesTo[patchI].faceCells();

        forAll(bCells, faceI)
        {
            boundaryCell[bCells[faceI]] = true;
            nBoundaryCells++;
        }
    }

    List<bool> boundaryCellFrom(fromMesh_.cells().size(), false);

    // set reference to boundary
    const polyPatchList& patchesFrom = fromMesh_.boundaryMesh();

    forAll(patchesFrom, patchI)
    {
        // get reference to cells next to the boundary
        const labelUList& bCells = patchesFrom[patchI].faceCells();

        forAll(bCells, faceI)
        {
            boundaryCellFrom[bCells[faceI]] = true;
            nBoundaryCells++;
        }
    }

    Info << "TotCells = " << totCells << ", boundary cells 1/2 = " << nBoundaryCells << endl;

    const labelListList& cc = toMesh_.cellCells();

    Info << "cc.size() = " << cc.size() << endl;


    Info << "TotCells = " << totCells << ", boundary cells 2/2 = " << nBoundaryCells << endl;


    // Cell-Point interpolation
    interpolationCellPoint<Type> interpolator(fromVf);
    //interpolationCellPointFace<Type> interpolator(fromVf);

    label nNotBounded = 0;

    forAll(toF, celli)
    {
        if (adr[celli] != -1)
        {
            if(!boundaryCell[celli])
            {
                toF[celli] = interpolator.interpolate
                (
                    centres[celli],
                    adr[celli]
                );
            }
            else
            {
                toF[celli] = fromVf[adr[celli]];
            }

            if(boundaryCellFrom[adr[celli]])
            {
                toF[celli] = fromVf[adr[celli]];
            }

            if(fromVf().mesh().primitiveMesh::pointInCell(toF.mesh, adr[celli])

        }
    }


*/


}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolateInternalField
(
    Field<Type>& toF,
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    if (fromVf.mesh() != fromMesh_)
    {
        FatalErrorInFunction
            << "the argument field does not correspond to the right mesh. "
            << "Field size: " << fromVf.size()
            << " mesh size: " << fromMesh_.nCells()
            << exit(FatalError);
    }

    if (toF.size() != toMesh_.nCells())
    {
        FatalErrorInFunction
            << "the argument field does not correspond to the right mesh. "
            << "Field size: " << toF.size()
            << " mesh size: " << toMesh_.nCells()
            << exit(FatalError);
    }

    switch(ord)
    {
        case MAP:
            mapField(toF, fromVf, cellAddressing_, cop);
        break;

        case INTERPOLATE:
        {

            //Info << "case INTERPOLATE 2:" << endl;

            interpolateField
            (
                toF,
                fromVf,
                cellAddressing_,
                inverseDistanceWeights(),
                cop
            );
            
            /*            
            if(typeid(toF) == typeid(volScalarField))
            {
                Info << fromVf.name() << "is a scalarField" << endl;
                const volScalarField& fromF = dynamic_cast<const volScalarField&>(fromVf);

            }
            */
            
            break;
        }
        case CELL_POINT_INTERPOLATE:
        {
            interpolateField
            (
                toF,
                fromVf,
                cellAddressing_,
                toMesh_.cellCentres(),
                cop
            );

            break;
        }
        case CELL_VOLUME_WEIGHT:
        {
            const labelListList& cellToCell = cellToCellAddressing();
            const scalarListList& invVolWeights = inverseVolumeWeights();

            interpolateField
            (
                toF,
                fromVf,
                cellToCell,
                invVolWeights,
                cop
            );
            break;
        }
        default:
            FatalErrorInFunction
                << "unknown interpolation scheme " << ord
                << exit(FatalError);
    }
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolateInternalField
(
    Field<Type>& toF,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tfromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    interpolateInternalField(toF, tfromVf(), ord, cop);
    tfromVf.clear();
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolate
(
    GeometricField<Type, fvPatchField, volMesh>& toVf,
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    interpolateInternalField(toVf, fromVf, ord, cop);

    typename GeometricField<Type, fvPatchField, volMesh>::
        Boundary& toVfBf = toVf.boundaryFieldRef();

    forAll(toMesh_.boundaryMesh(), patchi)
    {
        const fvPatch& toPatch = toMesh_.boundary()[patchi];

        if (cuttingPatches_.found(toPatch.name()))
        {
            switch(ord)
            {
                case MAP:
                {
                    mapField
                    (
                        toVfBf[patchi],
                        fromVf,
                        boundaryAddressing_[patchi],
                        cop
                    );
                    break;
                }

                case INTERPOLATE:
                {

                    //Info << "case INTERPOLATE 1:" << endl;

                    interpolateField
                    (
                        toVfBf[patchi],
                        fromVf,
                        boundaryAddressing_[patchi],
                        toPatch.Cf(),
                        cop
                    );
                    break;
                }

                case CELL_POINT_INTERPOLATE:
                {
                    interpolateField
                    (
                        toVfBf[patchi],
                        fromVf,
                        boundaryAddressing_[patchi],
                        toPatch.Cf(),
                        cop
                    );
                    break;
                }
                case CELL_VOLUME_WEIGHT:
                {
                    break;
                }

                default:
                    FatalErrorInFunction
                        << "unknown interpolation scheme " << ord
                        << exit(FatalError);
            }

            if (isA<mixedFvPatchField<Type>>(toVfBf[patchi]))
            {
                refCast<mixedFvPatchField<Type>>
                (
                    toVfBf[patchi]
                ).refValue() = toVfBf[patchi];
            }
        }
        else if
        (
            patchMap_.found(toPatch.name())
         && fromMeshPatches_.found(patchMap_.find(toPatch.name())())
        )
        {
            mapField
            (
                toVfBf[patchi],
                fromVf.boundaryField()
                [
                    fromMeshPatches_.find(patchMap_.find(toPatch.name())())()
                ],
                boundaryAddressing_[patchi],
                cop
            );
        }
    }
}


template<class Type, class CombineOp>
void Foam::meshToMesh0Ext::interpolate
(
    GeometricField<Type, fvPatchField, volMesh>& toVf,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tfromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    interpolate(toVf, tfromVf(), ord, cop);
    tfromVf.clear();
}


template<class Type, class CombineOp>
Foam::tmp<Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>>
Foam::meshToMesh0Ext::interpolate
(
    const GeometricField<Type, fvPatchField, volMesh>& fromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    // Create and map the internal-field values
    Field<Type> internalField(toMesh_.nCells());
    interpolateInternalField(internalField, fromVf, ord, cop);

    // check whether both meshes have got the same number
    // of boundary patches
    if (fromMesh_.boundary().size() != toMesh_.boundary().size())
    {
        FatalErrorInFunction
            << "Incompatible meshes: different number of boundaries, "
               "only internal field may be interpolated"
            << exit(FatalError);
    }

    // Create and map the patch field values
    PtrList<fvPatchField<Type>> patchFields
    (
        boundaryAddressing_.size()
    );

    forAll(boundaryAddressing_, patchi)
    {
        patchFields.set
        (
            patchi,
            fvPatchField<Type>::New
            (
                fromVf.boundaryField()[patchi],
                toMesh_.boundary()[patchi],
                DimensionedField<Type, volMesh>::null(),
                patchFieldInterpolator
                (
                    boundaryAddressing_[patchi]
                )
            )
        );
    }


    // Create the complete field from the pieces
    tmp<GeometricField<Type, fvPatchField, volMesh>> ttoF
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            IOobject
            (
                "interpolated(" + fromVf.name() + ')',
                toMesh_.time().timeName(),
                toMesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            toMesh_,
            fromVf.dimensions(),
            internalField,
            patchFields
        )
    );

    return ttoF;
}


template<class Type, class CombineOp>
Foam::tmp<Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>>
Foam::meshToMesh0Ext::interpolate
(
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tfromVf,
    meshToMesh0Ext::order ord,
    const CombineOp& cop
) const
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> tint =
        interpolate(tfromVf(), ord, cop);
    tfromVf.clear();

    return tint;
}


// ************************************************************************* //

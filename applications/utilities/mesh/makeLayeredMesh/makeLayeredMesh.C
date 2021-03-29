/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

Application
    magU

Description
    Calculates and writes the scalar magnitude of the gradient of the velocity
    field U for each time

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OFstream.H"
#include "Vector.H"
#include "VectorSpace.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

class twoDCylinderCoords
{
    public:
    enum axes {X, Y};
};

class cylinderAddressing
{
    public:
    enum labels {A0, A1, A2, B0, B1, C0, C1, C2, C3, D0, D1, D2};
};

class cylMeshRes
{
    public:
    enum labels {CX0, CX3, CX4, CX5, CX6};
};

bool newArc(label a, label b, List<labelList>& arcs)
{
    forAll(arcs, arci)
    {
        if(arcs[arci][0] == a && arcs[arci][1] == b)
        {
            return false;
        }
        if(arcs[arci][1] == a && arcs[arci][0] == b)
        {
            return false;
        }
    }
    return true;
}

class basePts
{
    public:
    enum labels {P0, P1, P2, P3, P4, P5, END};
};


int main(int argc, char *argv[])
{

#   include "addTimeOptions.H"
#   include "setRootCase.H"

#   include "createTime.H"

#   include "readGeometryAndMeshData.H"

#   include "editBowlData.H"

/*
#   include "createPrechamberPoints.H"

    fileName path = runTime.caseName();

    Info << "path " << path << endl;

    //OFstream levelInfo(path+"/../"+"levelInfo.txt");
    OFstream levelInfo("./levelInfo.txt");

    forAll(pointLevels, livi)
    {
        forAll(pointLevels[livi], indi)
        {
            levelInfo << "level = " << livi << ", point = " << pointLevels[livi][indi] << ", coord = " << ptsPrechamber[pointLevels[livi][indi]] << endl;
        }
    }

#   include "createPrechamberBlocks.H"
#   include "readCylinderBlockData.H"

#   include "createCylinderPoints.H"
#   include "createCylinderBlocks.H"

#   include "readLinerAndCrevicesData.H"
#   include "createLinerPoints.H"
#   include "createLinerBlocks.H"

#   include "writePoints.H"
#   include "writeBlocks.H"
#   include "writeArcs.H"
*/

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //

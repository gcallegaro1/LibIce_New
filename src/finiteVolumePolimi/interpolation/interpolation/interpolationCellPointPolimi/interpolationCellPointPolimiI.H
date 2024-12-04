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

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
inline Type Foam::interpolationCellPointPolimi<Type>::interpolate
(
    const cellPointWeight& cpw
) const
{
    const barycentric& weights = cpw.weights();
    const triFace& faceVertices = cpw.faceVertices();

    Type t = this->psi_[cpw.cell()]*weights[0];
    t += psip_[faceVertices[0]]*weights[1];
    t += psip_[faceVertices[1]]*weights[2];
    t += psip_[faceVertices[2]]*weights[3];
    
    //static label nBoundedT = 0;
    scalar tol = 1e-6;
    
    if
    (   
        (mag(weights[0]) > (1.0-tol))
        || 
        (mag(weights[1]) > (1.0-tol))
        ||
        (mag(weights[2]) > (1.0-tol))
        ||
        (mag(weights[3]) > (1.0-tol))
        ||
        (weights[0] < 0.0)
        || 
        (weights[1] < 0.0)
        ||
        (weights[2] < 0.0)
        ||
        (weights[3] < 0.0)
    )
    {
        t = this->psi_[cpw.cell()];
        
        /*
        if(this->psi_.name() == "T")
        {
            nBoundedT++;
            Info << "Enter in " << nBoundedT << " bounding! --> field = " << t << endl;            
        }
        */
    }
    
/*
    static label nIter = 0;
        
    if(typeid(this->psi_) == typeid(volScalarField))
    {
        
        const volScalarField& psi = dynamic_cast<const volScalarField&>(this->psi_);
        const pointScalarField& psip = dynamic_cast<const pointScalarField&>(psip_);

        if(psi.name() == "T")
        {
            //Info << "psi name = T" << endl;
            scalar interpVal = psi[cpw.cell()]*weights[0];
            interpVal += psip[faceVertices[0]]*weights[1];
            interpVal += psip[faceVertices[1]]*weights[2];
            interpVal += psip[faceVertices[2]]*weights[3];
            
            if(interpVal < 0)
            {
                Info << "T val = " << interpVal << endl;
                Info << "w0 = " << weights[0] << endl;
                Info << "w1 = " << weights[1] << endl;
                Info << "w2 = " << weights[2] << endl;
                Info << "w3 = " << weights[3] << endl;
                
                Info << "cpw.cell() = " << cpw.cell() << endl;
                Info << "this->psi_.size() = " << this->psi_.size() << endl;
                Info << "this->psi_[cpw.cell()] = " << this->psi_[cpw.cell()] << endl;
            }
            
            if(nIter < 2)
            {
                
                Info << "w0 iter = " << weights[0] << endl;
                Info << "w1 iter = " << weights[1] << endl;
                Info << "w2 iter = " << weights[2] << endl;
                Info << "w3 iter = " << weights[3] << endl;
                nIter++;
            }
            
        }        

    }
*/

    return t;
}


template<class Type>
inline Type Foam::interpolationCellPointPolimi<Type>::interpolate
(
    const vector& position,
    const label celli,
    const label facei
) const
{
    return interpolate(cellPointWeight(this->pMesh_, position, celli, facei));
}


template<class Type>
inline Type Foam::interpolationCellPointPolimi<Type>::interpolate
(
    const barycentric& coordinates,
    const tetIndices& tetIs,
    const label facei
) const
{
    // Assumes that the position is consistent with the supplied
    // tetIndices.  Does not pay attention to whether or not facei is
    // supplied or not - the result will be essentially the same.
    // Performs a consistency check, however.

    if (facei >= 0)
    {
        if (facei != tetIs.face())
        {
            FatalErrorInFunction
                << "specified face " << facei << " inconsistent with the face "
                << "stored by tetIndices: " << tetIs.face()
                << exit(FatalError);
        }
    }

    const triFace triIs = tetIs.faceTriIs(this->pMesh_);

    return
        this->psi_[tetIs.cell()]*coordinates[0]
      + psip_[triIs[0]]*coordinates[1]
      + psip_[triIs[1]]*coordinates[2]
      + psip_[triIs[2]]*coordinates[3];
}


// ************************************************************************* //

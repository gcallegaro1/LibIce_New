/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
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

#include "WiebeSource.H"
#include "fvMesh.H"
#include "fvMatrices.H"
#include "DimensionedField.H"
#include "mathematicalConstants.H"
#include "fvmSup.H"
//#include "basicThermo.H"
#include "psiThermo.H"
#include "IFstream.H"
#include "addToRunTimeSelectionTable.H"
#include "cyclicFvPatch.H"
#include "wedgeFvPatch.H"


namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(WiebeSource, 0);
    addToRunTimeSelectionTable
    (
        option,
        WiebeSource,
        dictionary
    );
}
}
// * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * * //



// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //




void Foam::fv::WiebeSource::setFieldData(const dictionary& dict)
{
    fieldNames_.setSize(dict.toc().size());

    applied_.setSize(fieldNames_.size(), false);

    label i = 0;
    forAllConstIter(dictionary, dict, iter)
    {
        fieldNames_[i] = iter().keyword();
        i++;
    }
}





// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::WiebeSource::WiebeSource
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    option(name, modelType, dict, mesh),
    rhoName_(dict.lookupOrDefault<word>("rhoName", "rho")),
    cName_(dict.lookupOrDefault<word>("cName", "c")),
    cellZoneName_(dict.lookup("cellZoneName")),
    thetaStart_(readScalar(dict.lookup("thetaStart"))),
    thetaEnd_(readScalar(dict.lookup("thetaEnd"))),
    a_(readScalar(dict.lookup("a"))),
    m_(readScalar(dict.lookup("m")))

{
    read(dict);

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fv::WiebeSource::~WiebeSource()
{}
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //



//template<class Type>
void Foam::fv::WiebeSource::addSup
(
    fvMatrix<scalar>& eqn,
    const label fieldI
)
{
    if (debug)
    {
        Info<< "WiebeSource::addSup for source " << name_ << endl;
    }

  //  const GeometricField<Type, fvPatchField, volMesh>& psi = eqn.psi();

    const volScalarField& c0 =
        mesh_.lookupObject<volScalarField>("c0");

    const volScalarField& cMax =
        mesh_.lookupObject<volScalarField>("cMax");
    
    const volScalarField& c =
        mesh_.lookupObject<volScalarField>(cName_);
    
    const volScalarField& rho =
        mesh_.lookupObject<volScalarField>(rhoName_);


    label cellZoneID = mesh_.cellZones().findZoneID(cellZoneName_);

    if(cellZoneID < 0)
    {
        FatalErrorIn("cellZone called") << cellZoneName_ << " not found" << abort(FatalError);
    }


    scalar averageC0 = 0;
    scalar averageCMax = 0;
    scalar averageC = 0;

    scalar vZoneTot = 0;
    scalar zoneMassTot = 0;

    const cellZone& cellsZ = mesh_.cellZones()[cellZoneID];

    forAll(cellsZ, czi)
    {
        label celli = cellsZ[czi];
        vZoneTot += mesh_.V()[celli];
        averageC0 += mesh_.V()[celli] * c0[celli];
        averageCMax += mesh_.V()[celli] * cMax[celli];
        averageC += mesh_.V()[celli] * c[celli];
        zoneMassTot += rho[celli] * mesh_.V()[celli];
    }

    reduce(vZoneTot, sumOp<scalar>());
    reduce(averageC0, sumOp<scalar>());
    reduce(averageCMax, sumOp<scalar>());
    reduce(averageC, sumOp<scalar>());
    reduce(zoneMassTot, sumOp<scalar>());

    averageC0 = averageC0/vZoneTot ;
    averageCMax = averageCMax/vZoneTot ;
    averageC = averageC/vZoneTot ;

    scalar averageRhoZone = zoneMassTot/vZoneTot;


    DimensionedField<scalar, volMesh> Su
    (
        IOobject
        (
            name_ + fieldNames_[fieldI] + "Su",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensioned<scalar>
        (
            "zero",
            eqn.dimensions()/dimVolume,
            pTraits<scalar>::zero
        ),
        false
    );
    
    Info << "Field = " << fieldNames_[fieldI] << ", eq dimensions = " << eqn.dimensions() << endl;
    
    const scalar t = mesh_.time().value();
    Info << "user-Time : " << t << endl;

    const psiThermo& thermo =
        mesh_.lookupObject<psiThermo>("thermophysicalProperties");

    if(fieldNames_[fieldI] == cName_)
    {

        const scalar t = mesh_.time().value();        
        const scalar dt = mesh_.time().deltaTValue();
        
        const scalar ts = mesh_.time().userTimeToTime(thetaStart_);
        const scalar te = mesh_.time().userTimeToTime(thetaEnd_);
        
        Info << "t = " << t << ", ts = " << ts << ", te = " << te << endl;
                
        if(t > ts)
        {
            scalar dxbdt = a_ * (m_ + 1.0) / (te - ts) * pow((t-ts)/(te-ts), m_ ) * exp(-a_ *  pow((t-ts)/(te-ts), m_ + 1.0));
            //dxbdt *= (averageCMax - averageC0);      
            
            scalar xb = 1.0 - exp(-a_ * pow((t-ts)/(te-ts), m_ + 1.0));

            scalar xb1 = 1.0 - exp(-a_ * pow((t+1e-10-ts)/(te-ts), m_ + 1.0));
            scalar xb2 = 1.0 - exp(-a_ * pow((t-1e-10-ts)/(te-ts), m_ + 1.0));
            
            scalar dxbdtNum = (xb1 - xb2)/2/1e-10;
            
            Info << "xb = " << xb << ", theta = " << mesh_.time().timeName() << ", theta = " << (mesh_.time().value()) << ", dTheta =  " << (mesh_.time().value()) - thetaStart_ << endl;
            Info << "dxbdtNum = " << dxbdtNum << ", dxbdt = " << dxbdt << endl;
                        
            forAll(cellsZ, czi)
            {
                label celli = cellsZ[czi];            
                //Su[celli] = rho[celli]*dxbdt*(cMax[celli] - c0[celli])/mesh_.V()[celli];
                Su[celli] = rho[celli]*dxbdt*(cMax[celli] - c0[celli]);
                //Su[celli] = rho[celli]*dxbdt*(cMax[celli] - c0[celli])/mesh_.V()[celli];
            }
        }
        
        Info << "Solving field: " << fieldNames_[fieldI] << endl;
        eqn += Su;
        Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
    }
    


}

void Foam::fv::WiebeSource::addSup
(
    fvMatrix<vector>& eqn,
    const label fieldI
)
{

    if (debug)
    {
        Info<< "WiebeSource::addSup for source " << name_ << endl;
    }


    DimensionedField<vector, volMesh> Su
    (
        IOobject
        (
            name_ + fieldNames_[fieldI] + "Su",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensioned<vector>
        (
            "zero",
            eqn.dimensions()/dimVolume,
            pTraits<vector>::zero
        ),
        false
    );
    const scalar t = mesh_.time().value();
    Info << "user-Time : " << t << endl;



}

void Foam::fv::WiebeSource::writeData(Ostream& os) const
{
    os  << indent << name_ << endl;
    dict_.write(os);
}


bool Foam::fv::WiebeSource::read(const dictionary& dict)
{
    if (option::read(dict))
    {
        setFieldData(coeffs_.subDict("involvedFields"));
        return true;
    }
    else
    {
        return false;
    }
}

// ************************************************************************* //

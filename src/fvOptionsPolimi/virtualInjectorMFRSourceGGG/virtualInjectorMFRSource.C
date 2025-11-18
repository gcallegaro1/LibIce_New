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

#include "virtualInjectorMFRSource.H"
#include "fvMesh.H"
#include "fvMatrices.H"
#include "DimensionedField.H"
#include "mathematicalConstants.H"
#include "fvmSup.H"
//#include "basicThermo.H"
#include "psiThermo.H"
#include "IFstream.H"
#include "addToRunTimeSelectionTable.H"


namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(virtualInjectorMFRSource, 0);
    addToRunTimeSelectionTable
    (
        option,
        virtualInjectorMFRSource,
        dictionary
    );
}
}
// * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * * //



// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //




void Foam::fv::virtualInjectorMFRSource::setFieldData(const dictionary& dict)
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


Foam::scalar Foam::fv::virtualInjectorMFRSource::getTableValue
(
    const List<pair>& table,
    const scalar value
) const
{
    // iterator
    label i = 0;

    // max items
    label maxRow = table.size() - 1;

    // check lower bound
    if (value < table[0][0])
    {
        return table[0][1];
    }
    // check upper bound
    else if (value > table[maxRow][0])
    {
        return table[maxRow][1];
    }
    // interpolate intermediate value
    else
    {
        while
        (
            (i < maxRow-1) && (table[i+1][0] < value)
        )
        {
            i++;
        }
        // value sits bewteen table[i][0] and table[i+1][0]
        return
               table[i][1] 
               + (value-table[i][0])/(table[i+1][0]-table[i][0])
               * (table[i+1][1]-table[i][1]);
    }
}

Foam::scalar Foam::fv::virtualInjectorMFRSource::integrateTable
(
    const List<pair>& table
) const
{
    scalar integratedTable = 0.0;
    for (label i=0; i < table.size() - 1; i++)
    {
        scalar deltaH = table[i+1][1] + table[i][1];
        scalar deltaT = table[i+1][0] - table[i][0];
        integratedTable += 0.5*deltaH*deltaT;
    }

    return integratedTable;
}


Foam::scalar Foam::fv::virtualInjectorMFRSource::turbulentIntensity 
(
    const scalar dh,
    const scalar rho,
    const scalar mu,
    const scalar magU
)
{
    scalar Re = rho * magU * dh / mu;
    return 0.16 * pow(Re, -0.125);
}

Foam::scalar Foam::fv::virtualInjectorMFRSource::turbulentLengthScale 
(
    const scalar dh
)
{
    return 0.07 * dh;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::virtualInjectorMFRSource::virtualInjectorMFRSource
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    UName_(dict.lookupOrDefault<word>("UName", "U")),
    rhoName_(dict.lookupOrDefault<word>("rhoName", "rho")),
    VDash_(V_),
    Cd_(readScalar((dict.lookup("Cd")))),
    intensity_(dict.lookupOrDefault("intensity", 0.0)),
    mass_(readScalar((dict.lookup("mass")))),
    SOI_(readScalar((dict.lookup("SOI")))),
    delay_(readScalar(dict.lookup("hydraulicDelay"))),
    massFlowRateProfile_(coeffs_.lookup("massFlowRateProfile")),
    fuel_(dict.lookup("fuel")),
    temperature_(readScalar((dict.lookup("temperature")))),
    direction_(dict.lookup("direction")),
    d_(readScalar(dict.lookup("diameter"))),
    dh_(dict.lookupOrDefault("hydraulicDiameter", 0.0))
{
    read(dict);
    if(dict.found("correctInjectedMassWithLHV"))
    {
        Switch correctInjectedMassWithLHV(dict.lookup("correctInjectedMassWithLHV"));
        if(correctInjectedMassWithLHV)
        {
            scalar refLHV_ = readScalar(dict.lookup("refLHV"));
            scalar curLHV_ = readScalar(dict.lookup("curLHV"));

            scalar oldInjectedMass = mass_;

            mass_ = oldInjectedMass * (refLHV_/curLHV_);

            scalar oldCd = Cd_;

            Cd_ = oldCd * (mass_ / oldInjectedMass);

            //Info << "Correcting injected fuel mass, m old = " << oldInjectedMass << ", m new = " << mass_
            //<< ", refLHV = " << refLHV_ << ", curLHV = " << curLHV_
            //<< ", Cd old = " << oldCd << ", Cd new = " << Cd_ << endl;

        }
    }
    scalar integratedMFR = integrateTable(massFlowRateProfile_);
    //Info << "correct mass flow rate " << integratedMFR << endl;
    forAll (massFlowRateProfile_, i)
    {
        // correct the massFlowRateProfile to match the injected mass
        massFlowRateProfile_[i][1] *= mass_/integratedMFR;
    }
    
    SOI_ =  mesh_.time().userTimeToTime(SOI_);

    scalar delta = SOI_ + delay_;

    //Info << "Real start of injection is " << mesh_.time().timeToUserTime(delta) << endl; 
    
    forAll(massFlowRateProfile_, i)
    {
         massFlowRateProfile_[i][0] = massFlowRateProfile_[i][0] + delta;   
    }
    
    forAll(massFlowRateProfile_, i)
    {
        //Info << "t = " << massFlowRateProfile_[i][0] << ", m' = " << massFlowRateProfile_[i][1] << endl;
    }
    
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fv::virtualInjectorMFRSource::~virtualInjectorMFRSource()
{}
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //



//template<class Type>
void Foam::fv::virtualInjectorMFRSource::addSup
(
    const volScalarField&, 
    fvMatrix<scalar>& eqn,
    const label fieldI
)
{
    if (debug)
    {
        Info<< "virtualInjectorMFRSource::addSup for source " << name_ << endl;
    }

  //  const GeometricField<Type, fvPatchField, volMesh>& psi = eqn.psi();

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
    const scalar t = mesh_.time().value();
    //Info << "user-Time : " << t << endl;

    scalar MassDotValue = getTableValue(massFlowRateProfile_, t);
    //Info << "massFlowRate at: " << t << "s " << mesh_.time().timeToUserTime(t) << "deg" << " is: " << MassDotValue <<endl;
    
    const psiThermo& thermo =
        mesh_.lookupObject<psiThermo>("thermophysicalProperties");
        
    scalarField hcCells(thermo.hc(), cells_);
    scalarField TCells(cells_.size(), temperature_);
    scalarField pCells(thermo.p(), cells_);

    scalarField hsCells = thermo.he(TCells, cells_);
    scalarField haCells = hsCells;
   
    //Info << "field names = " << fieldNames_ << ", name = " << fieldNames_[fieldI] << endl;

    Info << "Injection zone volume : " << VDash_ << endl;
    
    // update volume
    
    scalar VDashStar = 0;
    
    label czi = mesh_.cellZones().findZoneID(cellSetName_);  
    
    forAll(mesh_.cellZones()[czi], ici)
    {
        label celli = mesh_.cellZones()[czi][ici];
        VDashStar += mesh_.V()[celli];
    } 
    
    reduce(VDashStar, sumOp<scalar>());

    if(fieldNames_[fieldI] != "U")
    {
        if(fieldNames_[fieldI] == "h")
        {

            forAll(cells_, i)
            {
                Su[cells_[i]] = MassDotValue * hsCells[i] / VDashStar;
            }
            eqn += Su;
            //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
        }
        else if((fieldNames_[fieldI] == "enthalpy"))
        {    
            //Info << "adding source term to the total enthalpy equation." << endl;
            forAll(cells_, i)
            {
                 haCells[i] += hcCells[i];
                 Su[cells_[i]] = MassDotValue * haCells[i] / VDashStar;
            }
            //Info << "Solving field: " << fieldNames_[fieldI] << endl;
            eqn += Su;
            //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
        }
        else if((fieldNames_[fieldI] == "hu"))
        {

            //Info << "read chemistryTableProperties" << endl;
            const IOdictionary libraryDict =
                mesh_.lookupObject<IOdictionary>("chemistryTableProperties");
            //Info << "finish read chemistryTableProperties" << endl;   
            fileName masterDir(fileName(libraryDict.lookup("masterDir")).expand());
            word tableName(libraryDict.lookup("tableName"));
            fileName libraryPath (fileName(masterDir/tableName));
  
            IFstream settingsFile(libraryPath/"tableProperties");
            dictionary settingsDict(settingsFile);
            Switch assumeMixingLine(settingsDict.lookup("assumeMixingLine"));
            if (!assumeMixingLine)
            {  
                //Info << "assumeMixingLine is not used, applying total enthalpy" << endl;
                forAll(cells_, i)
                {
                     Pout << "hsCells: " << haCells[i] << endl;
                     haCells[i] += hcCells[i];
                     Pout << "haCells: " << haCells[i] << endl;
                     Su[cells_[i]] = MassDotValue * haCells[i] / VDashStar;
                }
            }
            else
            {
                //Info << "assumeMixingLine is used" << endl;
                const volScalarField& hu =
                    mesh_.lookupObject<volScalarField>("hu");
                forAll(cells_, i)
                {
                    Su[cells_[i]] = MassDotValue * hu[cells_[i]]  / VDashStar;
                }
            }
            

            //Info << "Solving field: " << fieldNames_[fieldI] << endl;
            eqn += Su;
            //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
        }
        else if((fieldNames_[fieldI] == "Z") || (fieldNames_[fieldI] == "rho") || (fieldNames_[fieldI] == fuel_)||(fieldNames_[fieldI] == "Fi_nf0") || (fieldNames_[fieldI] == "ZFuel1") || (fieldNames_[fieldI] == "ZFuel2")) 
        {
                    
            UIndirectList<scalar>(Su, cells_) = MassDotValue/VDashStar;
            
            //Info << "SU field = " << MassDotValue/VDashStar << ", Su size = " << Su.size() << endl;
                        
            //Info << "Solving field: " << fieldNames_[fieldI] << endl;
            eqn += Su;
            //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;

        }
        else if((fieldNames_[fieldI] == "k")||(fieldNames_[fieldI] == "epsilon"))
        {
            if (dh_ == 0.0)
            {
                dh_ = d_;
            }
            scalar lengthScale = turbulentLengthScale(dh_);
    
            const volScalarField& rho =
                mesh_.lookupObject<volScalarField>(rhoName_);
        
            const volVectorField& U =
                mesh_.lookupObject<volVectorField>(UName_);
                
            const volScalarField& k =
                mesh_.lookupObject<volScalarField>("k");
                
            const volScalarField& epsilon =
                mesh_.lookupObject<volScalarField>("epsilon");
                
                
         //estimating the k and epsilon source term from the current flow state
            scalarField tintensity(cells_.size(), 0);
            scalarField tke(cells_.size(), 0);
            scalarField tkeDissipation(cells_.size(), 0);
           // scalar intensity = 0;

            const volScalarField& mu = thermo.mu();

            forAll(cells_, i)
            {   
                scalar Ui = mag(U[cells_[i]]);
                scalar rhoi = rho[cells_[i]];
                scalar mui = mu[cells_[i]];
                if (intensity_)
                {
                    tintensity[i] = intensity_;
                }
                else
                {
                    tintensity[i] = turbulentIntensity(dh_, rhoi, mui, Ui);    
                }
                
                tke[i] = 1.5 * magSqr(U[cells_[i]]) * sqr(tintensity[i]);
                tkeDissipation[i] = pow(0.09, 0.75) * pow(tke[i], 1.5) / lengthScale;
            }

                        
            if(fieldNames_[fieldI] == "k")
            {
                forAll(cells_, i)
                {
                    Su[cells_[i]] = MassDotValue * tke[i] / VDashStar;
                }
                eqn += Su;
                //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
            }
            
            if(fieldNames_[fieldI] == "epsilon")
            {
                forAll(cells_, i)
                {
                    Su[cells_[i]] = MassDotValue * tkeDissipation[i] / VDashStar;
                }
                eqn += Su;
                //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
            }
            

        }
        else
        {
            FatalErrorIn("virtualInjectorMFRSource::addSup ()")
                    << "virtualInjectorMFRSource cannot be applied to " << fieldNames_[fieldI] << endl
                    << exit(FatalError);
        }
    }
}

void Foam::fv::virtualInjectorMFRSource::addSup
(
    const volScalarField&, 
    fvMatrix<vector>& eqn,
    const label fieldI
)
{
    if (debug)
    {
        Info<< "virtualInjectorMFRSource::addSup for source " << name_ << endl;
    }

    scalar VDashStar = 0;
    
    label czi = mesh_.cellZones().findZoneID(cellSetName_);  
    
    forAll(mesh_.cellZones()[czi], ici)
    {
        label celli = mesh_.cellZones()[czi][ici];
        VDashStar += mesh_.V()[celli];
    } 
    
    reduce(VDashStar, sumOp<scalar>());

  //  const GeometricField<Type, fvPatchField, volMesh>& psi = eqn.psi();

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

    const volScalarField& rho =
        mesh_.lookupObject<volScalarField>(rhoName_);

    scalar MassDotValue = getTableValue(massFlowRateProfile_, t);

    Info << "Mass dot value: " << MassDotValue << endl; //GGG

    scalar A = 0.25 * constant::mathematical::pi * pow(d_, 2.0);

    scalar rhoAve = 0;
    forAll(cells_, i)
    {
        rhoAve += rho[cells_[i]] * mesh_.V()[cells_[i]];        
    }
    reduce(rhoAve, sumOp<scalar>() );
    rhoAve /= VDashStar;

    Info << "Average density: " << rhoAve << endl; //GGG
    
    scalar magUAve = (MassDotValue / rhoAve / A / Cd_);
    //direction_ /=  mag(direction_);
 
    if(fieldNames_[fieldI] == "U")
    {
        Info << "velocity source term :" << magUAve << endl;
        UIndirectList<vector>(Su, cells_) = MassDotValue * magUAve * direction_/mag(direction_) / VDashStar;
        //Info << "velocity source term :" << magUAve << endl;
        eqn += Su;
        //Info << "add sourceterm to field: " << fieldNames_[fieldI] << endl;
    }



}

void Foam::fv::virtualInjectorMFRSource::writeData(Ostream& os) const
{
    os  << indent << name_ << endl;
    dict_.write(os);
}


bool Foam::fv::virtualInjectorMFRSource::read(const dictionary& dict)
{
    if (option::read(dict))
    {
        //setFieldData(coeffs_.subDict("involvedFields"));
        coeffs_.lookup("involvedFields") >> fieldNames_;
        applied_.setSize(fieldNames_.size(), false);

        return true;
    }
    else
    {
        return false;
    }
}

// ************************************************************************* //

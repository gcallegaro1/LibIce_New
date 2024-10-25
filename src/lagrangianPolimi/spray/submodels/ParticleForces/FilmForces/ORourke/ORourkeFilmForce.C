/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

#include "ORourkeFilmForce.H"
#include "momentumTransportModel.H"

// * * * * * * * * * * * * *  Static Member Functions  * * * * * * * * * * * //

template<class CloudType>
Foam::scalar Foam::ORourkeFilmForce<CloudType>::CdRe(const scalar Re)
{
    
    //Pout << "Reynolds = " << Re << endl;
    
    if (Re > 1000.0)
    {
        return 0.424*Re;
    }
    else
    {
        return 24.0*(1.0 + 1.0/6.0*pow(Re, 2.0/3.0));
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeFilmForce<CloudType>::ORourkeFilmForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, false)
{}


template<class CloudType>
Foam::ORourkeFilmForce<CloudType>::ORourkeFilmForce
(
    const ORourkeFilmForce<CloudType>& df
)
:
    ParticleForce<CloudType>(df)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ORourkeFilmForce<CloudType>::~ORourkeFilmForce()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
template<class CloudType>
Foam::scalar Foam::ORourkeFilmForce<CloudType>::wallFuncCoeffs
(
    const typename CloudType::parcelType& p,
    const label pI,
	const label fI
) const
{
	const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );
    
    // Mass transfer Coefficient
	scalar tauW = 0;
	
    if (!obr.foundObject<momentumTransportModel>(turbName))
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);
    }
    else
    {
        const momentumTransportModel& turbModel =
            obr.lookupObject<momentumTransportModel>(turbName);

		// Turbulent kinetic energy
		const tmp<volScalarField> tk = turbModel.k();
		const volScalarField& k = tk();
		const scalarField& kwc = k.boundaryField()[pI].patchInternalField();
		const scalar kwcFI = kwc[fI];
		
		// Laminar viscosity
		const tmp<scalarField> tnuw = turbModel.nu(pI);
		const scalarField& nuw = tnuw();
		
		const tmp<scalarField> tmuw = turbModel.mu(pI);
		const scalarField& muw = tmuw();

		// Turbulent viscosity
		const tmp<scalarField> tnutw = turbModel.nut(pI);
		const scalarField& nutw = tnutw();
		
		const tmp<scalarField> tmutw = turbModel.mut(pI);
		const scalarField& mutw = tmutw();
		
		// Velocity
		const tmp<volVectorField> tU = turbModel.U();
		const volVectorField& U = tU();
		const vectorField& Uc = U.boundaryField()[pI].patchInternalField();
		const vectorField& Uw = U.boundaryField()[pI];
		const scalar Udiff = mag(Uc[fI] - Uw[fI]);
		
		// Density
        const volScalarField& rho = obr.lookupObject<volScalarField>("rho");
		const scalarField& rhoc = rho.boundaryField()[pI].patchInternalField();
		const scalar rhoFI = rhoc[fI];
		
	    //Cmu coeff
	    const dictionary& turbCoeff = turbModel.coeffDict();
	    const scalar Cmu = turbCoeff.lookup<scalar>("Cmu");
	    
		//yPlus
		const scalarField& y = turbModel.y()[pI];
		const scalar yPlusFI = pow025(Cmu)*y[fI]*sqrt(max(0,kwcFI))/nuw[fI];

	    const scalar yPlusCrit = 11.05;
	    
	    const scalar num = rhoFI*pow025(Cmu)*sqrt(max(kwcFI,0));

		const scalar yRatio = yPlusFI/yPlusCrit;
		
	    if (yPlusFI > yPlusCrit)
	    {
	    	tauW = num*Udiff/(1.0/0.433*log(yPlusFI) + 5.5);
	    }
	    else
	    {
	    	tauW = num*Udiff/yPlusFI;
    	}
	    
	}
	return tauW;
}

template<class CloudType>
Foam::forceSuSp Foam::ORourkeFilmForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
	vector acc = Zero;
	scalar Sp = Zero;
	if (p.film())
	{
		const objectRegistry& mesh = this->owner().mesh();
		const vectorField nf = this->owner().mesh().boundary()[p.pI()].nf();
		const vector nfI = nf[p.fI()];

		//Face mass impingement heat source
		const volScalarField& mDotImp = 
			mesh.lookupObject<volScalarField>(this->owner().name() + ":oldMassImpingementRate");
		
		const scalar mDotFace = mDotImp.boundaryField()[p.pI()][p.fI()];

		//Face mass impingement heat source
		const volVectorField& pDotImp = 
			mesh.lookupObject<volVectorField>(this->owner().name() + ":oldMomentumImpingementRate");
		
		const vector pDotFace = pDotImp.boundaryField()[p.pI()][p.fI()];
			
		//Face film height	
		const volScalarField& hFilm = 
			mesh.lookupObject<volScalarField>(this->owner().name() + ":filmHeight");

		const scalar hFilmFace = hFilm.boundaryField()[p.pI()][p.fI()];

		// Velocity
		const volVectorField& U = mesh.lookupObject<volVectorField>("U");
		
		const vectorField& Uc = U.boundaryField()[p.pI()].patchInternalField();
		
		const vectorField& Uw = U.boundaryField()[p.pI()];
		
		const vector UwfI = Uw[p.fI()];
		
		const vector UcfI = Uc[p.fI()];
		
		const vector Ut = UcfI - (UcfI&nfI)*nfI;
		
		const vector tfI  = Ut/mag(Ut);
		
		// Viscosity coefficient
		const scalar A = 2.0*p.mu()/hFilmFace;
		
		const vector pDotFacet = pDotFace - (pDotFace & nfI)*nfI;
		
		// tauW
		const scalar tauw =  wallFuncCoeffs(p, p.pI(), p.fI());
		
		const vector num = tauw*tfI + A*UwfI + pDotFacet + mDotFace*((UwfI & nfI)*nfI);
		
		const vector Uf = num / (A + mDotFace);
		
		scalar dt = this->owner().time().deltaT().value();
		
		acc = (Uf - p.UOld())/dt;
		
		acc = acc - (acc & nfI)*nfI;
		Info << p.origId() << "acc: " << acc << " Up: " << p.U() << endl;
	}
	else
	{
		Sp = mass*0.75*muc*CdRe(Re)/(p.rho()*sqr(p.d()));
	}
    //Pout << "muc = " << muc << ", Re = " << Re << ", rho = " << p.rho() << ", d = " << p.d() << endl;
    return forceSuSp(mass*acc, Sp);
}


// ************************************************************************* //

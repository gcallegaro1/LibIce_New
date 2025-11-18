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

#include "FbBreakup.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::FbBreakup<CloudType>::FbBreakup
(
    const dictionary& dict,
    CloudType& owner
)
:
    EffervescentBreakupModel<CloudType>(dict, owner, typeName),
	kb_(1.0),
	kv_(1.0),
	kvb_(1.0)
{
	if (!this->defaultCoeffs(true))
    {
        this->coeffDict().lookup("kb") >> kb_;
        this->coeffDict().lookup("kv") >> kv_;
        this->coeffDict().lookup("kvb") >> kvb_;
    }
}



template<class CloudType>
Foam::FbBreakup<CloudType>::FbBreakup(const FbBreakup<CloudType>& bum)
:
    EffervescentBreakupModel<CloudType>(bum),
    kb_(bum.kb_),
    kv_(bum.kv_),
    kvb_(bum.kvb_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::FbBreakup<CloudType>::~FbBreakup()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
bool Foam::FbBreakup<CloudType>::active() const
{
    return true;
}


template<class CloudType>
bool Foam::FbBreakup<CloudType>::update
(
    const scalar dt,
    scalar& d,
    scalar& tcEb,
    scalar& nParticle,
    const scalar d0,
    const scalar rho,
    const scalar mu,
    const scalar sigma,
    vector& U,
	const scalar rhoc,
    const scalar muc,
    const scalar& injectorDiameter,
    const scalar pAmbient,
    Random& rndGen,
    const scalar rhoAmbient,
    const scalar muAmbient,
    const scalar Usound,
    scalar& Ri,
    vector& Ur,
    scalar& kbt,
    scalar& Vo,
    const scalar pSatu,
    const scalar rhoGi,
    const scalar rhoGo,
    const scalar eta0,
    scalar& Ro
)
{
	scalar semiMass = nParticle*pow3(d);

    tcEb += dt;

    if ((tcEb >= 0) && (pSatu>pAmbient))
    {	
    	scalar Vb = 0;

	    if (pSatu>pAmbient)
	    {
		    Vb = kvb_*sqrt(2*(pSatu-pAmbient)/3/rho);
		}

	    scalar RiOld = Ri;

	    Ri += Vb*dt;


	    // cell-air density

	    const scalar rhoO = rhoc;

	    // liquid droplet density

	    const scalar rhol = rho;

	    // droplet radius... new and old ones!

	    scalar RoOld = Ro;

	    scalar deltaOld = RiOld/RoOld;

	    Vo = Vb * pow(deltaOld,2);

	    Ro = RoOld +Vo*dt;

	    // radius ratio

	    scalar delta = Ro / Ri;

	    //  Liquid Weber
	    scalar WeO = rhol * pow(Vo, 2) * Ri / sigma;
	    
	    // Bubble Weber
	    scalar WeI = rhol * pow(Vb, 2) * Ri / sigma;
	   
	    // Mach Number
	    scalar Ma = Vb / Usound;
	    
	    // ratio bubble liquid density
	    scalar PsiI = rhoGo / rho;

	    // ratio air liquid density
	    scalar PsiO = rhoGi / rho;

	    // third order instability equation coefficients

	    scalar a_coeff = (delta - pow(delta, 2) - PsiO * delta);

	    scalar b_coeff = (3 * delta * sqrt(WeI)
	    - pow(delta, 2) * 3 * sqrt(WeI) - PsiO * 3 * sqrt(WeI)
	    - sqrt(WeO) + pow(delta, 4) * sqrt(WeO)
	    + PsiO * sqrt(WeO));

	    scalar c_coeff = 
	                    -3 * sqrt(WeI) * sqrt(WeO)
						+ pow(delta, 4) * 3 * sqrt(WeI) * sqrt(WeO)
                        + PsiO * 3 * sqrt(WeI) * sqrt(WeO) + 2 * pow(delta, 2)
	    + 2 * pow(delta, -2) - 3 * PsiI * pow(delta, 2) * WeI *pow(Ma, -2);

	    scalar d_coeff = 2 * pow(delta, 2) * 3 * sqrt(WeI)
	    + 2 * pow(delta, -2) * 3 * sqrt(WeI);

	    scalar A_coeff = b_coeff/a_coeff;

	    scalar B_coeff = c_coeff/a_coeff;

	    scalar C_coeff = d_coeff/a_coeff;


	    scalar p_coeff = B_coeff - (pow(A_coeff,2)/3);

	    scalar q_coeff = (2*pow(A_coeff,3)/27)-(A_coeff*B_coeff/3)+C_coeff;

	    scalar Disc = (pow(q_coeff,2)/4)+(pow(p_coeff,3)/27);

	    scalar omega_ =0;

	    if (Disc > 0) {

		    omega_ = cbrt(-0.5*q_coeff+sqrt(Disc))+cbrt(-0.5*q_coeff-sqrt(Disc))- (A_coeff/3);

	    }

	    if (Disc == 0)
	    {

		    scalar x1 = -2*cbrt(0.5*q_coeff)- (A_coeff/3);

		    scalar x23 = cbrt(0.5*q_coeff)- (A_coeff/3);

		    omega_ = max(x1, x23);
	    }
	    if (Disc<0)
	    {

		    scalar  alpha = ((3*q_coeff*0.5/p_coeff)*sqrt(-3/p_coeff));

		    alpha = acos(fmax(-1,fmin(alpha,1)));

		    scalar     x1 = 2* sqrt(-p_coeff/3)*cos(alpha/3) - (A_coeff/3);

		    scalar     x2 = 2* sqrt(-p_coeff/3)*cos((alpha+2*constant::mathematical::pi)/3) - (A_coeff/3);

		    scalar     x3 = 2* sqrt(-p_coeff/3)*cos((alpha+4*constant::mathematical::pi)/3) - (A_coeff/3);

		    omega_ = max(x1, x2);

		    omega_ = max(omega_, x3);

	    }

	    scalar omega = omega_*sqrt(sigma / (rhol*pow(Ri,3)));

	    // breakup criterion

	    kbt = (eta0 * exp(omega * tcEb))/(Ro - Ri);

	    if (kb_ < kbt)
	    {

		    if (Ro < Ri)
		    {
			    Ri = RiOld;
		    }
		    scalar Vc = (3 * pow(Ri, 2) * Vb * (Ro - Ri))
					    / (pow(Ro, 3) - pow(Ri, 3));

		    scalar rPart1 = 0.5 * (pow(Ro, 2) + pow(Ri, 2))
					    / (pow(Ro, 3) - pow(Ri, 3));

		    scalar rPart2 = 1.5 * pow(Ri, 4)
		    * (pow(Ri, -1) - pow(Ro, -1)) * pow(Vb, 2)
		    / (pow(Ro, 3) - pow(Ri, 3));

		    scalar rPart3 = 0.5 * pow(Vc, 2);

		    scalar r = rPart1 + (rPart2 - rPart3) * rho / 3 / sigma;

		    d = 2 / r;

		    // update the nParticle count to conserve mass
		    nParticle = semiMass/pow3(d);

		    tcEb = -GREAT;

		    scalar theta = Foam::constant::mathematical::twoPi*rndGen.sample01<scalar>();

		    scalar signRandom = 2.0*rndGen.sample01<scalar>()-1;

            scalar a_norm =U.x();

            scalar b_norm =U.y();

            scalar c_norm =U.z();

            scalar den = (1.0 +pow(tan(theta),-2)+pow(a_norm+b_norm/tan(theta),2)/pow(c_norm,2));

            Ur.x() =  signRandom*sqrt(pow(kv_*Vc,2)/den);

            Ur.y() = Ur.x()/tan(theta);

            Ur.z() = -Ur.x()*(a_norm+b_norm/tan(theta))/c_norm;

		    U.x() += Ur.x();

		    U.y() += Ur.y();

		    U.z() += Ur.z();
	    }

    }

    return false;

}


// ************************************************************************* //

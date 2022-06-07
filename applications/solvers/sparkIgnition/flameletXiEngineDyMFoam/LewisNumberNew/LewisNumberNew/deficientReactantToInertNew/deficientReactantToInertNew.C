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

#include "deficientReactantToInertNew.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deficientReactantToInertNew, 0);

    addToRunTimeSelectionTable
    (
        LewisNumberNew,
        deficientReactantToInertNew,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deficientReactantToInertNew::deficientReactantToInertNew
(
    const dictionary& dict,
    const dictionary& thermoDict
)
:
    LewisNumberNew(dict, thermoDict),

	omegaDCoeffs_(LewisNumbDict_.subDict("omegaDCoeffs")),
	A_(readScalar(omegaDCoeffs_.lookup("A"))),
	B_(readScalar(omegaDCoeffs_.lookup("B"))),
	C_(readScalar(omegaDCoeffs_.lookup("C"))),
	D_(readScalar(omegaDCoeffs_.lookup("D"))),
	E_(readScalar(omegaDCoeffs_.lookup("E"))),
	F_(readScalar(omegaDCoeffs_.lookup("F"))),
	G_(readScalar(omegaDCoeffs_.lookup("G"))),
	H_(readScalar(omegaDCoeffs_.lookup("H"))),

	sigmaDict_(LewisNumbDict_.subDict("LenardJonesPotentials").subDict("sigmaCoeffs")),
	sigmaFuel_(readScalar(sigmaDict_.subDict(fuelType_).lookup("fuel"))),
	sigmaN2_(readScalar(sigmaDict_.lookup("N2"))),
	sigmaO2_(readScalar(sigmaDict_.lookup("O2"))),

	epsilonKappaDict_(LewisNumbDict_.subDict("LenardJonesPotentials").subDict("epsilonKappaCoeffs")),
	epsilonKappaFuel_(readScalar(epsilonKappaDict_.subDict(fuelType_).lookup("fuel"))),
	epsilonKappaN2_(readScalar(epsilonKappaDict_.lookup("N2"))),
	epsilonKappaO2_(readScalar(epsilonKappaDict_.lookup("O2")))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::deficientReactantToInertNew::~deficientReactantToInertNew()
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

Foam::scalar Foam::deficientReactantToInertNew::DfuelN2
(
	const scalar& p,
	const scalar& T
)
{
	scalar DfuelN2_ = 0.0;
	scalar pBar = p/pow(10, 5);

	scalar fuelN2W_ = 2*pow(((1/(fuelMolWeight_+SMALL)) + (1/(N2MolWeight_+SMALL))), -1);
	scalar sigmaFuelN2_ = (sigmaFuel_ + sigmaN2_)/2;
	scalar eKFuelN2_ = pow((epsilonKappaFuel_*epsilonKappaN2_), 0.5);
	scalar TstarFuelN2_ = T/(eKFuelN2_+SMALL);
	scalar omegaFuelN2_ = (A_/(pow(TstarFuelN2_, B_)+SMALL)) + (C_/(exp(D_*TstarFuelN2_)+SMALL)) + (E_/(exp(F_*TstarFuelN2_)+SMALL)) + (G_/(exp(H_*TstarFuelN2_)+SMALL));

	DfuelN2_ = ((3.03 - (0.98/(pow(fuelN2W_, 0.5)+SMALL)))/pow(10, 3)*pow(T, 1.5))/((pBar*pow(fuelN2W_, 0.5)*pow(sigmaFuelN2_, 2)*omegaFuelN2_)+SMALL);	// [cm2/s]
	DfuelN2_ = DfuelN2_/pow(10, 4);	// [m2/s]

//	Info<< "pBar = " << pBar << ", T = " << T << ", MMfuelN2 = " << fuelN2W_ << ", SigmafuelN2 = " << sigmaFuelN2_ << ", eKfuelN2 = " << eKFuelN2_ 
//		<< ", TstarfuelN2 = " << TstarFuelN2_ << ", OmegafuelN2 = " << omegaFuelN2_ << ", DiffFuelN2 = " << DfuelN2_ << endl;

	return DfuelN2_;
}

Foam::scalar Foam::deficientReactantToInertNew::DO2N2
(
	const scalar& p,
	const scalar& T
)
{
	scalar DO2N2_ = 0.0;
	scalar pBar = p/pow(10, 5);

	scalar O2N2W_ = 2*pow(((1/(O2MolWeight_+SMALL)) + (1/(N2MolWeight_+SMALL))), -1);
	scalar sigmaO2N2_ = (sigmaO2_ + sigmaN2_)/2;
	scalar eKO2N2_ = pow((epsilonKappaO2_*epsilonKappaN2_), 0.5);
	scalar TstarO2N2_ = T/(eKO2N2_+SMALL);
	scalar omegaO2N2_ = (A_/(pow(TstarO2N2_, B_)+SMALL)) + (C_/(exp(D_*TstarO2N2_)+SMALL)) + (E_/(exp(F_*TstarO2N2_)+SMALL)) + (G_/(exp(H_*TstarO2N2_)+SMALL));

	DO2N2_ = ((3.03 - (0.98/(pow(O2N2W_, 0.5)+SMALL)))/pow(10, 3)*pow(T, 1.5))/((pBar*pow(O2N2W_, 0.5)*pow(sigmaO2N2_, 2)*omegaO2N2_)+SMALL);	// [cm2/s]
	DO2N2_ = DO2N2_/pow(10, 4);	// [m2/s]

//	Info<< "pBar = " << pBar << ", T = " << T << ", MMO2N2 = " << O2N2W_ << ", SigmaO2N2 = " << sigmaO2N2_ << ", eKO2N2 = " << eKO2N2_ 
//		<< ", TstarO2N2 = " << TstarO2N2_ << ", OmegaO2N2 = " << omegaO2N2_ << ", DiffO2N2 = " << DO2N2_ << endl;

	return DO2N2_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::deficientReactantToInertNew::calcLewisNumber
(
	const scalar& alpha_,
	const scalar& p_,
	const scalar& T_,
	const scalar& Tact_,
	const scalar& EqT_,
	const scalar& Tu_,
	const scalar& Eqvr_
)
{
	scalar DiffFuelN2 = 0.0;
	scalar DiffO2N2 = 0.0;

	//- Fuel-N2 diffusivity
	DiffFuelN2 = DfuelN2(p_, T_);

	//- O2-N2 diffusivity
	DiffO2N2 = DO2N2(p_, T_);



	// * * Lewis number calculation * * //

	scalar LeDeficient = 0.0;
	scalar LeAbundant = 0.0;

	if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)		
	{
		LeDeficient = alpha_/(DiffFuelN2+SMALL);
		LeAbundant = alpha_/(DiffO2N2+SMALL);

		if (fuelType_.match("Propane"))
		{
			n_ = 1.65;
			m_ = 0.1; 
		}

		if (fuelType_.match("Acetylene"))
		{
			n_ = 1.25;
			m_ = 0.5; 
		}

		if (fuelType_.match("IsoOctane"))
		{
			n_ = 1.5;
			m_ = 0.25; 
		}

		if (fuelType_.match("Methane"))
		{
			n_ = 1.3;
			m_ = -0.3; 
		}
	} 
	else
	{
		LeDeficient = alpha_/(DiffO2N2+SMALL);
		LeAbundant = alpha_/(DiffFuelN2+SMALL);

		if (fuelType_.match("Propane"))
		{
			n_ = 0.1;
			m_ = 1.65; 
		}

		if (fuelType_.match("Acetylene"))
		{
			n_ = 0.5;
			m_ = 1.25; 
		}

		if (fuelType_.match("IsoOctane"))
		{
			n_ = 0.25;
			m_ = 1.5; 
		}

		if (fuelType_.match("Methane"))
		{
			n_ = -0.3;
			m_ = 1.3; 
		}
	}


	scalar beta_ = 0.0;
	scalar A_ = 0.0;
	scalar H_ = 0.0;

	beta_ = Tact_ * ((EqT_ - Tu_)/(pow(EqT_, 2)+SMALL));

	if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)		
	{
		A_ = (beta_/(LeAbundant+SMALL)) * ((1.0/(Eqvr_+SMALL)) - 1.0);
	} 
	else
	{
		A_ = (beta_/(LeAbundant+SMALL)) * (Eqvr_ - 1.0);
	}


	scalarList Glist(2, 0.0);	
	scalar nIndex = n_-1.0;
	scalar mIndex = m_;


	for (label i = 0; i <= 1; i++) // in case values of Gn and GnLess1 depend on n_ or m_ values (for other fuels extension)
	{
		scalar G = 0.0;

		// * * * * * * * Propane * * * * * * * //

		if (fuelType_.match("Propane"))
		{

			if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)
			{

				if (i == 0)		// Lean mixture, GnLess1 -> (nIndex == 0.65 && mIndex == 0.1)
				{
					scalar x_ = 11.0/10.0;
					scalar a_ = -13.0/20.0;
					scalar b_ = -3.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Lean mixture, Gn -> (nIndex == 1.65 && mIndex == 0.1)
				{
					scalar x_ = 11.0/10.0;
					scalar a_ = -33.0/20.0;
					scalar b_ = -7.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				} 

			}
			else
			{

				if (i == 0)		// Rich mixture, GnLess1 -> (nIndex == -0.9 && mIndex == 1.65)
				{
					scalar x_ = 53.0/20.0;
					scalar a_ = 9.0/10.0;
					scalar b_ = -3.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Rich mixture, Gn -> (nIndex == 0.1 && mIndex == 1.65)
				{
					scalar x_ = 53.0/20.0;
					scalar a_ = -1.0/10.0;
					scalar b_ = -7.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				} 

			}

		}

		// * * * * * * * Acetylene * * * * * * * //

		if (fuelType_.match("Acetylene"))
		{

			if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)
			{

				if(i == 0)		// Lean mixture, GnLess1 -> (nIndex == 0.25 && mIndex == 0.5)
				{
					scalar x_ = 1.0/2.0 * pow(constant::mathematical::pi, 0.5);
					scalar a_ = -1.0/4.0;
					scalar b_ = -3.0/4.0;

					scalar kU = kummerU(a_, b_, A_);

					G = x_ * kU;
				}
				else			// Lean mixture, Gn -> (nIndex == 1.25 && mIndex == 0.5)
				{
					scalar x_ = 1.0/2.0 * pow(constant::mathematical::pi, 0.5);
					scalar a_ = -5.0/4.0;
					scalar b_ = -7.0/4.0;

					scalar kU = kummerU(a_, b_, A_);

					G = x_ * kU;
				}

			}
			else
			{

				if(i == 0)		// Rich mixture, GnLess1 -> (nIndex == -0.5 && mIndex == 1.25)
				{
					scalar x_ = 9.0/4.0;
					scalar a_ = 1.0/2.0;
					scalar b_ = -3.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Rich mixture, Gn -> (nIndex == 0.5 && mIndex == 1.25)
				{
					scalar x_ = 9.0/4.0;
					scalar a_ = -1.0/2.0;
					scalar b_ = -7.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}	

			}

		}

		// * * * * * * * IsoOctane * * * * * * * //

		if (fuelType_.match("IsoOctane"))
		{

			if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)
			{

				if (i == 0)		// Lean mixture, GnLess1 -> (nIndex == 0.5 && mIndex == 0.25)
				{
					scalar x_ = 5.0/4.0;
					scalar a_ = -1.0/2.0;
					scalar b_ = -3.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Lean mixture, Gn -> (nIndex == 1.5 && mIndex == 0.25)
				{
					scalar x_ = 5.0/4.0;
					scalar a_ = -3.0/2.0;
					scalar b_ = -7.0/4.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				} 

			}
			else
			{

				if (i == 0)		// Rich mixture, GnLess1 -> (nIndex == -0.75 && mIndex == 1.5)
				{
					scalar x_ = 3.0/4.0 * pow(constant::mathematical::pi, 0.5);
					scalar a_ = 3.0/4.0;
					scalar b_ = -3.0/4.0;

					scalar kU = kummerU(a_, b_, A_);

					G = x_ * kU;
				}
				else			// Rich mixture, Gn -> (nIndex == 0.25 && mIndex == 1.5)
				{
					scalar x_ = 3.0/4.0 * pow(constant::mathematical::pi, 0.5);
					scalar a_ = -1.0/4.0;
					scalar b_ = -7.0/4.0;

					scalar kU = kummerU(a_, b_, A_);

					G = x_ * kU;
				} 

			}

		}

		// * * * * * * * Methane * * * * * * * //

		if (fuelType_.match("Methane"))
		{

			if (Eqvr_ >= 0.0 && Eqvr_ <= 1.0)
			{

				if (i == 0)		// Lean mixture, GnLess1 -> (nIndex == 0.3 && mIndex == -0.3)
				{
					scalar x_ = 7.0/10.0;
					scalar a_ = -3.0/10.0;
					scalar b_ = 0.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Lean mixture, Gn -> (nIndex == 1.3 && mIndex == -0.3)
				{
					scalar x_ = 7.0/10.0;
					scalar a_ = -13.0/10.0;
					scalar b_ = -1.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				} 

			}
			else
			{

				if (i == 0)		// Rich mixture, GnLess1 -> (nIndex == -1.3 && mIndex == 1.3)
				{
					scalar x_ = 23.0/10.0;
					scalar a_ = 13.0/10.0;
					scalar b_ = 0.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				}
				else			// Rich mixture, Gn -> (nIndex == -0.3 && mIndex == 1.3)
				{
					scalar x_ = 23.0/10.0;
					scalar a_ = 3.0/10.0;
					scalar b_ = -1.0;

					scalar gamma = gammaFunction(x_);
					scalar kU = kummerU(a_, b_, A_);

					G = gamma * kU;
				} 

			}

		}

		// * * * * * * * * * * * * * * * * * * * //
 
		Glist[i] = G;

		nIndex = nIndex + 1.0;  
	}


	if (n_ == 0.0)		
    {
		H_ = 0.0;
    } 
	else
	{
		H_ = n_ * (Glist[GnLess1]/(Glist[Gn] + SMALL));
	}


	Le_ = LeDeficient + H_*(LeAbundant - LeDeficient);
	
//	Info << "Le = " << Le_ << ", Eqvr = " << Eqvr_  << ", kappa = " << freshMixture_.kappa(p_, T_) 
//	<< ", mu = " << freshMixture_.mu(p_, T_) << ", mu H2O = " << gasProperties[h2oIndex].mu(p_, T_) 
//	<< ", alpha = " << alpha_ << ", DiffFuelN2 = " << DiffFuelN2 << ", DiffO2N2 = " << DiffO2N2 << ", TadF = " << EqT_
//	<< ", Tact = " << Tact_ << ", beta = " << beta_ << ", A = " << A_ << ", G(n-1) = " << Glist[GnLess1] << ", G(n) = " << Glist[Gn] 
//	<< ", H = " << H_ << ", LeDeficient = " << LeDeficient << ", LeAbundant = " << LeAbundant << endl;
	
//	Info << "Le = " << Le_ << nl << endl;

	return Le_;
}

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class


Description

Author

\*----------------------------------------------------------------------------*/

#include "eqFunctions.H"
#include "simpleMatrix.H"

const Foam::scalar Foam::eqFunctions::eqTempTol_ = 1e-3;

Foam::eqFunctions::eqFunctions
(
    const scalar& T,
    const scalar& p,
    const scalar& eqvr,
    const scalar& EGR,
	const word& EGRtype,
    const gasThermo& O2prop,
    const gasThermo& N2prop,
    const gasThermo& Arprop,
    const gasThermo& CO2prop,
    const gasThermo& H2Oprop,
    const gasThermo& Hprop,
    const gasThermo& H2prop,
    const gasThermo& Nprop,
    const gasThermo& NOprop,
    const gasThermo& Oprop,
    const gasThermo& OHprop,
    const gasThermo& COprop,
    const gasThermo& Fuelprop,
    const scalar& nFuel,
    const scalar& mFuel,
    const scalar& oFuel,
    const scalar& niFuel,
	const scalar& xO2,
	const scalar& xN2,
 	const scalar& xAr,
	const scalar& xH2O
)
:
T_(T),
p_(p),
eqvr_(eqvr),
EGR_(EGR),
EGRtype_(EGRtype),
molPerfectCombustionProducts_(13, 0.0),
yStart_(13, 0.0),
O2_(O2prop),
N2_(N2prop),
Ar_(Arprop),
CO2_(CO2prop),
H2O_(H2Oprop),
H_(Hprop),
H2_(H2prop),
N_(Nprop),
NO_(NOprop),
O_(Oprop),
OH_(OHprop),
CO_(COprop),
Fuel_(Fuelprop),
nFuel_(nFuel),
mFuel_(mFuel),
oFuel_(oFuel),
niFuel_(niFuel),
xO2_(xO2),
xN2_(xN2),
xAr_(xAr),
xH2O_(xH2O),
bm_(13, 0.0),
y_(13, 0.0),
x_(13, 0.0),
yad_(13, 0.0),
yadInertN2_(13, 0.0),
yBurn_(13, 0.0),
adiabaticFlameT_(0.0)
{
    bm_[0] = O2_.W();
    bm_[1] = N2_.W();
    bm_[2] = Ar_.W();
    bm_[3] = CO2_.W();
    bm_[4] = H2O_.W();
    bm_[5] = H_.W();
    bm_[6] = H2_.W();
    bm_[7] = N_.W();
    bm_[8] = NO_.W();
    bm_[9] = O_.W();
    bm_[10] = OH_.W();
    bm_[11] = CO_.W();
    bm_[12] = Fuel_.W();

    if (!(EGRtype_.match("completeEGR")) && !(EGRtype_.match("completeEGR_H2OinCO2")) && !(EGRtype_.match("N2EGR")) && !(EGRtype_.match("CO2EGR")))
    {
        FatalErrorIn("eqFunctions::eqFunctions(...)")
            << "Unknown EGR type "
            << EGRtype_ << nl << nl
            << "Valid EGR types are:" << nl
            << "completeEGR" << nl
            << "completeEGR_H2OinCO2" << nl
            << "N2EGR" << nl
	    	<< "CO2EGR"
            << abort(FatalError);
    }
}

void Foam::eqFunctions::computePerfectCombustion()
{
	x_ = 0.0;
	y_ = 0.0;

    scalar cFuel = nFuel_;
    scalar hFuel = mFuel_*2.0;
    scalar oFuel = oFuel_;
    scalar nFuel = niFuel_;

    scalar lambda = 1.0/eqvr_;

    scalar molarOFStoich = cFuel + (hFuel/4) - (oFuel/2);	// stoichiometric molar O2/Fuel ratio


    scalarField molFM(bm_.size(), 0.0);		// fresh mixture WITHOUT EGR
    scalarField yFM(bm_.size(), 0.0);		
    scalarField xFM(bm_.size(), 0.0);

    scalarField molNoEGR(bm_.size(), 0.0);	// burned gases WITHOUT EGR
    scalarField yNoEGR(bm_.size(), 0.0);	
    scalarField xNoEGR(bm_.size(), 0.0);


	scalar j = 1;	// for lean or stoichiometric mixtures

    if(lambda < 1.0)	
    {
		j = lambda;		// for rich mixtures
    }

//	Info << "Eqvr = " << eqvr_ << endl;
//	Info << "lambda = " << lambda << endl;
//	Info << "coefficient j = " << j << endl;



	//- Combustive agent features

	scalar MMair = xO2_ * bm_[O2] + xN2_ * bm_[N2] + xAr_ * bm_[Ar] + xH2O_ * bm_[H2O];

    scalar yO2air = xO2_ * (bm_[O2] / MMair);		
    scalar yN2air = xN2_ * (bm_[N2] / MMair);		
    scalar yArair = xAr_ * (bm_[Ar] / MMair);		
    scalar yH2Oair = xH2O_ * (bm_[H2O] / MMair);		



	// *  *  *  *  *  Compute Fresh Gases composition WITHOUT EGR  *  *  *  *  *  //  

  	molFM[fuel] = 1.0;
	molFM[O2] = lambda * molarOFStoich;
 	molFM[N2] = lambda * molarOFStoich * (xN2_/xO2_);
	molFM[Ar] = lambda * molarOFStoich * (xAr_/xO2_);
	molFM[H2O] = lambda * molarOFStoich * (xH2O_/xO2_);

    scalar totMolFM = sum(molFM);			// total moles of fresh gases

    xFM[fuel] = molFM[fuel]/totMolFM;
    xFM[O2] = molFM[O2]/totMolFM;
    xFM[N2] = molFM[N2]/totMolFM;
    xFM[Ar] = molFM[Ar]/totMolFM;
    xFM[H2O] = molFM[H2O]/totMolFM;

    scalar totMassFM = sum(molFM * bm_);	// total mass of fresh gases

    yFM[fuel] = molFM[fuel] * bm_[fuel] / totMassFM;
    yFM[O2] = molFM[O2] * bm_[O2] / totMassFM;
    yFM[N2] = molFM[N2] * bm_[N2] / totMassFM;
    yFM[Ar] = molFM[Ar] * bm_[Ar] / totMassFM;
    yFM[H2O] = molFM[H2O] * bm_[H2O] / totMassFM;



	// *  *  *  *  *  Compute Burned Gases composition WITHOUT EGR  *  *  *  *  *  //  

	// If rich combustion, the hypothesis is that all O2 present in combustive agent is used (togheter with Oxygen in fuel),
	// but just O2 in combustive agent is finished, the fuel is no more oxidezed.
	// The result is that the fraction (1 - lambda) of fuel is left as untouched (so with its Oxygen inside).

   	molNoEGR[CO2] = j * cFuel;
	molNoEGR[H2O] = (j * (hFuel/2) + lambda * molarOFStoich * (xH2O_/xO2_));
  	molNoEGR[fuel] = (1 - j);
	molNoEGR[O2] = (lambda - j) * molarOFStoich;
 	molNoEGR[N2] = (j * (nFuel/2) + lambda * molarOFStoich * (xN2_/xO2_));
	molNoEGR[Ar] = lambda * molarOFStoich * (xAr_/xO2_);

    scalar totMolNoEGR = sum(molNoEGR);			// total moles of products

    xNoEGR[CO2] = molNoEGR[CO2]/totMolNoEGR;
    xNoEGR[H2O] = molNoEGR[H2O]/totMolNoEGR;
    xNoEGR[fuel] = molNoEGR[fuel]/totMolNoEGR;
    xNoEGR[O2] = molNoEGR[O2]/totMolNoEGR;
    xNoEGR[N2] = molNoEGR[N2]/totMolNoEGR;
    xNoEGR[Ar] = molNoEGR[Ar]/totMolNoEGR;

    scalar totMassNoEGR = sum(molNoEGR * bm_);	// total mass of products

    yNoEGR[CO2] = molNoEGR[CO2] * bm_[CO2] / totMassNoEGR;
    yNoEGR[H2O] = molNoEGR[H2O] * bm_[H2O] / totMassNoEGR;
    yNoEGR[fuel] = molNoEGR[fuel] * bm_[fuel] / totMassNoEGR;
    yNoEGR[O2] = molNoEGR[O2] * bm_[O2] / totMassNoEGR;
    yNoEGR[N2] = molNoEGR[N2] * bm_[N2] / totMassNoEGR;
    yNoEGR[Ar] = molNoEGR[Ar] * bm_[Ar] / totMassNoEGR;



	// *  *  *  *  *  Compute Burned Gases composition WITH EGR  *  *  *  *  *  //  

	//- EGR with burned gases computed from perfect oxidation without EGR
    if(EGRtype_.match("completeEGR"))
	{
		scalarField yFMEGR(bm_.size(), 0.0);	// fresh mixture WITH EGR

		yFMEGR[CO2] = EGR_ * yNoEGR[CO2];
		yFMEGR[H2O] = (1.0 - EGR_) * yFM[H2O] + EGR_ * yNoEGR[H2O];
		yFMEGR[fuel] = (1.0 - EGR_) * yFM[fuel] + EGR_ * yNoEGR[fuel];
		yFMEGR[O2] = (1.0 - EGR_) * yFM[O2] + EGR_ * yNoEGR[O2];
		yFMEGR[N2] = (1.0 - EGR_) * yFM[N2] + EGR_ * yNoEGR[N2];
		yFMEGR[Ar] = (1.0 - EGR_) * yFM[Ar] + EGR_ * yNoEGR[Ar];

		scalar betaStoich = molarOFStoich / xO2_;				// stoichiometric molar "Air"/Fuel ratio
		scalar alphaStoich = betaStoich * (MMair / bm_[fuel]);	// stoichiometric mass "Air"/Fuel ratio

		scalar actualAlpha = yFMEGR[O2] * (1.0 + yN2air/yO2air + yArair/yO2air + yH2Oair/yO2air) / yFMEGR[fuel];	// actual mass "Air"/Fuel ratio after the EGR
		scalar actualLambda = actualAlpha / alphaStoich;	// actual "Air" excess

		scalar jAct = 1;	// for lean or stoichiometric mixtures

		if(actualLambda < 1.0)	
		{
			jAct = actualLambda;		// for rich mixtures
		}

		//  *  *  *  Compute Burned Gases composition WITHOUT INERT EGR and WITH ACTUAL PHI  *  *  *  //

			scalarField molNoInertEGR(bm_.size(), 0.0);	// burned gases WITHOUT INERT EGR and WITH ACTUAL PHI
			scalarField yNoInertEGR(bm_.size(), 0.0);
			scalarField xNoInertEGR(bm_.size(), 0.0);

		   	molNoInertEGR[CO2] = jAct * cFuel;
			molNoInertEGR[H2O] = (jAct * (hFuel/2) + actualLambda * molarOFStoich * (xH2O_/xO2_));
		  	molNoInertEGR[fuel] = (1.0 - jAct);
			molNoInertEGR[O2] = (actualLambda - jAct) * molarOFStoich;
		 	molNoInertEGR[N2] = (jAct * (nFuel/2) + actualLambda * molarOFStoich * (xN2_/xO2_));
			molNoInertEGR[Ar] = actualLambda * molarOFStoich * (xAr_/xO2_);

			scalar totMolNoInertEGR = sum(molNoInertEGR);			// total moles of products

			xNoInertEGR[CO2] = molNoInertEGR[CO2]/totMolNoInertEGR;
			xNoInertEGR[H2O] = molNoInertEGR[H2O]/totMolNoInertEGR;
			xNoInertEGR[fuel] = molNoInertEGR[fuel]/totMolNoInertEGR;
			xNoInertEGR[O2] = molNoInertEGR[O2]/totMolNoInertEGR;
			xNoInertEGR[N2] = molNoInertEGR[N2]/totMolNoInertEGR;
			xNoInertEGR[Ar] = molNoInertEGR[Ar]/totMolNoInertEGR;

			scalar totMassNoInertEGR = sum(molNoInertEGR * bm_);	// total mass of products

			yNoInertEGR[CO2] = molNoInertEGR[CO2] * bm_[CO2] / totMassNoInertEGR;
			yNoInertEGR[H2O] = molNoInertEGR[H2O] * bm_[H2O] / totMassNoInertEGR;
			yNoInertEGR[fuel] = molNoInertEGR[fuel] * bm_[fuel] / totMassNoInertEGR;
			yNoInertEGR[O2] = molNoInertEGR[O2] * bm_[O2] / totMassNoInertEGR;
			yNoInertEGR[N2] = molNoInertEGR[N2] * bm_[N2] / totMassNoInertEGR;
			yNoInertEGR[Ar] = molNoInertEGR[Ar] * bm_[Ar] / totMassNoInertEGR;

		//  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  //

		//- Compute INERT EGR composition (it does not participate to reaction)
		scalarField yNNInertEGR(bm_.size(), 0.0);	// not normalized INTERT EGR composition
		scalarField yInertEGR(bm_.size(), 0.0);
		
		yNNInertEGR[CO2] = yFMEGR[CO2];
		yNNInertEGR[H2O] = yFMEGR[H2O] - (yFMEGR[O2] * (yH2Oair/yO2air));
		yNNInertEGR[N2] = yFMEGR[N2] - (yFMEGR[O2] * (yN2air/yO2air));
		yNNInertEGR[Ar] = yFMEGR[Ar] - (yFMEGR[O2] * (yArair/yO2air));

		scalar actualEGR = sum(yNNInertEGR);

		yInertEGR[CO2] = yNNInertEGR[CO2] / actualEGR;
		yInertEGR[H2O] = yNNInertEGR[H2O] / actualEGR;
		yInertEGR[N2] = yNNInertEGR[N2] / actualEGR;
		yInertEGR[Ar] = yNNInertEGR[Ar] / actualEGR;


		//- Burned Gases composition WITH EGR
		y_[CO2] = (1.0 - actualEGR) * yNoInertEGR[CO2] + actualEGR * yInertEGR[CO2];
		y_[H2O] = (1.0 - actualEGR) * yNoInertEGR[H2O] + actualEGR * yInertEGR[H2O];
		y_[fuel] = (1.0 - actualEGR) * yNoInertEGR[fuel];
		y_[O2] = (1.0 - actualEGR) * yNoInertEGR[O2];
		y_[N2] = (1.0 - actualEGR) * yNoInertEGR[N2] + actualEGR * yInertEGR[N2];
		y_[Ar] = (1.0 - actualEGR) * yNoInertEGR[Ar] + actualEGR * yInertEGR[Ar];

		scalar MMmix = 1.0 / sum(y_ / bm_);			// mixture molecular mass

		x_[CO2] = y_[CO2] * MMmix / bm_[CO2];
		x_[H2O] = y_[H2O] * MMmix / bm_[H2O];
		x_[fuel] = y_[fuel] * MMmix / bm_[fuel];
		x_[O2] = y_[O2] * MMmix / bm_[O2];
		x_[N2] = y_[N2] * MMmix / bm_[N2];
		x_[Ar] = y_[Ar] * MMmix / bm_[Ar];
	}
	
	//- EGR with burned gases computed from perfect oxidation without EGR and all H20
	//	is converted in CO2
	if(EGRtype_.match("completeEGR_H2OinCO2"))
	{
    	scalarField yH20inCO2(bm_.size(), 0.0);	// burned gases WITHOUT EGR with H20 in CO2

		scalarField yFMEGR(bm_.size(), 0.0);	// fresh mixture WITH EGR

		yH20inCO2[CO2] = yNoEGR[CO2] + yNoEGR[H2O];
		yH20inCO2[H2O] = 0.0;
		yH20inCO2[fuel] = yNoEGR[fuel];
		yH20inCO2[O2] = yNoEGR[O2];
		yH20inCO2[N2] = yNoEGR[N2];
		yH20inCO2[Ar] = yNoEGR[Ar];

		yFMEGR[CO2] = EGR_ * yH20inCO2[CO2];
		yFMEGR[H2O] = (1.0 - EGR_) * yFM[H2O] + EGR_ * yH20inCO2[H2O];
		yFMEGR[fuel] = (1.0 - EGR_) * yFM[fuel] + EGR_ * yH20inCO2[fuel];
		yFMEGR[O2] = (1.0 - EGR_) * yFM[O2] + EGR_ * yH20inCO2[O2];
		yFMEGR[N2] = (1.0 - EGR_) * yFM[N2] + EGR_ * yH20inCO2[N2];
		yFMEGR[Ar] = (1.0 - EGR_) * yFM[Ar] + EGR_ * yH20inCO2[Ar];

		scalar betaStoich = molarOFStoich / xO2_;				// stoichiometric molar "Air"/Fuel ratio
		scalar alphaStoich = betaStoich * (MMair / bm_[fuel]);	// stoichiometric mass "Air"/Fuel ratio

		scalar actualAlpha = yFMEGR[O2] * (1.0 + yN2air/yO2air + yArair/yO2air + yH2Oair/yO2air) / yFMEGR[fuel];	// actual mass "Air"/Fuel ratio after the EGR
		scalar actualLambda = actualAlpha / alphaStoich;	// actual "Air" excess

		scalar jAct = 1;	// for lean or stoichiometric mixtures

		if(actualLambda < 1.0)	
		{
			jAct = actualLambda;		// for rich mixtures
		}

		//  *  *  *  Compute Burned Gases composition WITHOUT INERT EGR and WITH ACTUAL PHI  *  *  *  //

			scalarField molNoInertEGR(bm_.size(), 0.0);	// burned gases WITHOUT INERT EGR and WITH ACTUAL PHI
			scalarField yNoInertEGR(bm_.size(), 0.0);
			scalarField xNoInertEGR(bm_.size(), 0.0);

		   	molNoInertEGR[CO2] = jAct * cFuel;
			molNoInertEGR[H2O] = (jAct * (hFuel/2) + actualLambda * molarOFStoich * (xH2O_/xO2_));
		  	molNoInertEGR[fuel] = (1.0 - jAct);
			molNoInertEGR[O2] = (actualLambda - jAct) * molarOFStoich;
		 	molNoInertEGR[N2] = (jAct * (nFuel/2) + actualLambda * molarOFStoich * (xN2_/xO2_));
			molNoInertEGR[Ar] = actualLambda * molarOFStoich * (xAr_/xO2_);

			scalar totMolNoInertEGR = sum(molNoInertEGR);			// total moles of products

			xNoInertEGR[CO2] = molNoInertEGR[CO2]/totMolNoInertEGR;
			xNoInertEGR[H2O] = molNoInertEGR[H2O]/totMolNoInertEGR;
			xNoInertEGR[fuel] = molNoInertEGR[fuel]/totMolNoInertEGR;
			xNoInertEGR[O2] = molNoInertEGR[O2]/totMolNoInertEGR;
			xNoInertEGR[N2] = molNoInertEGR[N2]/totMolNoInertEGR;
			xNoInertEGR[Ar] = molNoInertEGR[Ar]/totMolNoInertEGR;

			scalar totMassNoInertEGR = sum(molNoInertEGR * bm_);	// total mass of products

			yNoInertEGR[CO2] = molNoInertEGR[CO2] * bm_[CO2] / totMassNoInertEGR;
			yNoInertEGR[H2O] = molNoInertEGR[H2O] * bm_[H2O] / totMassNoInertEGR;
			yNoInertEGR[fuel] = molNoInertEGR[fuel] * bm_[fuel] / totMassNoInertEGR;
			yNoInertEGR[O2] = molNoInertEGR[O2] * bm_[O2] / totMassNoInertEGR;
			yNoInertEGR[N2] = molNoInertEGR[N2] * bm_[N2] / totMassNoInertEGR;
			yNoInertEGR[Ar] = molNoInertEGR[Ar] * bm_[Ar] / totMassNoInertEGR;

		//  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  *  //

		//- Compute INERT EGR composition (it does not participate to reaction)
		scalarField yNNInertEGR(bm_.size(), 0.0);	// not normalized INTERT EGR composition
		scalarField yInertEGR(bm_.size(), 0.0);
		
		yNNInertEGR[CO2] = yFMEGR[CO2];
		yNNInertEGR[H2O] = yFMEGR[H2O] - (yFMEGR[O2] * (yH2Oair/yO2air));
		yNNInertEGR[N2] = yFMEGR[N2] - (yFMEGR[O2] * (yN2air/yO2air));
		yNNInertEGR[Ar] = yFMEGR[Ar] - (yFMEGR[O2] * (yArair/yO2air));

		scalar actualEGR = sum(yNNInertEGR);

		yInertEGR[CO2] = yNNInertEGR[CO2] / actualEGR;
		yInertEGR[H2O] = yNNInertEGR[H2O] / actualEGR;
		yInertEGR[N2] = yNNInertEGR[N2] / actualEGR;
		yInertEGR[Ar] = yNNInertEGR[Ar] / actualEGR;


		//- Burned Gases composition WITH EGR
		y_[CO2] = (1.0 - actualEGR) * yNoInertEGR[CO2] + actualEGR * yInertEGR[CO2];
		y_[H2O] = (1.0 - actualEGR) * yNoInertEGR[H2O] + actualEGR * yInertEGR[H2O];
		y_[fuel] = (1.0 - actualEGR) * yNoInertEGR[fuel];
		y_[O2] = (1.0 - actualEGR) * yNoInertEGR[O2];
		y_[N2] = (1.0 - actualEGR) * yNoInertEGR[N2] + actualEGR * yInertEGR[N2];
		y_[Ar] = (1.0 - actualEGR) * yNoInertEGR[Ar] + actualEGR * yInertEGR[Ar];

		scalar MMmix = 1.0 / sum(y_ / bm_);			// mixture molecular mass

		x_[CO2] = y_[CO2] * MMmix / bm_[CO2];
		x_[H2O] = y_[H2O] * MMmix / bm_[H2O];
		x_[fuel] = y_[fuel] * MMmix / bm_[fuel];
		x_[O2] = y_[O2] * MMmix / bm_[O2];
		x_[N2] = y_[N2] * MMmix / bm_[N2];
		x_[Ar] = y_[Ar] * MMmix / bm_[Ar];
	}

	//- EGR with 100% N2 recirculation
	if(EGRtype_.match("N2EGR"))
	{
		y_[CO2] = (1.0 - EGR_) * yNoEGR[CO2];
		y_[H2O] = (1.0 - EGR_) * yNoEGR[H2O];
		y_[fuel] = (1.0 - EGR_) * yNoEGR[fuel];
		y_[O2] = (1.0 - EGR_) * yNoEGR[O2];
		y_[N2] = (1.0 - EGR_) * yNoEGR[N2] + EGR_ * 1.0;
		y_[Ar] = (1.0 - EGR_) * yNoEGR[Ar];

		scalar MMmix = 1.0 / sum(y_ / bm_);			// mixture molecular mass

		x_[CO2] = y_[CO2] * MMmix / bm_[CO2];
		x_[H2O] = y_[H2O] * MMmix / bm_[H2O];
		x_[fuel] = y_[fuel] * MMmix / bm_[fuel];
		x_[O2] = y_[O2] * MMmix / bm_[O2];
		x_[N2] = y_[N2] * MMmix / bm_[N2];
		x_[Ar] = y_[Ar] * MMmix / bm_[Ar];
	}

	//- EGR with 100% CO2 recirculation
	if(EGRtype_.match("CO2EGR"))
	{
		y_[CO2] = (1.0 - EGR_) * yNoEGR[CO2] + EGR_ * 1.0;
		y_[H2O] = (1.0 - EGR_) * yNoEGR[H2O];
		y_[fuel] = (1.0 - EGR_) * yNoEGR[fuel];
		y_[O2] = (1.0 - EGR_) * yNoEGR[O2];
		y_[N2] = (1.0 - EGR_) * yNoEGR[N2];
		y_[Ar] = (1.0 - EGR_) * yNoEGR[Ar];

		scalar MMmix = 1.0 / sum(y_ / bm_);			// mixture molecular mass

		x_[CO2] = y_[CO2] * MMmix / bm_[CO2];
		x_[H2O] = y_[H2O] * MMmix / bm_[H2O];
		x_[fuel] = y_[fuel] * MMmix / bm_[fuel];
		x_[O2] = y_[O2] * MMmix / bm_[O2];
		x_[N2] = y_[N2] * MMmix / bm_[N2];
		x_[Ar] = y_[Ar] * MMmix / bm_[Ar];
	}


	molPerfectCombustionProducts_ = molNoEGR;	
    yStart_ = y_;

//  Info << "molNoEGR = " << molNoEGR << endl;

//	Info << "molar fractions = " << x_ << endl;
//	Info << "mass fractions = " << y_ << endl;
//  Info << "sum of molar fractions = " << sum(x_) << endl;
//  Info << "sum of mass fractions = " << sum(y_) << endl;
}


void Foam::eqFunctions::computeEquilibrium()
{
	//- This function computes the equilibrium mixture composition
	//	at:
	//	1) temperature T_
	//	2) pressure p_
	//	starting from the composition specified in yStart_

    if(eqvr_ > 3.0 || eqvr_ < .1)
    {
        y_ = yBurn_;
        return;
    }

    scalar cFuel = nFuel_;
    scalar hFuel = 2.0*mFuel_;
    scalar oFuel = oFuel_;
    scalar nFuel = niFuel_;

    scalar A[4][5];
    scalarField X3(110);
    scalarField X5(110);
    scalarField X7(110);
    scalarField X9(110);
    scalarField ddx(4);

    gasThermo R1(0.5*H2_== H_);
    gasThermo R2(0.5*O2_ == O_);
    gasThermo R3(0.5*N2_ == N_);
    gasThermo R4(2.0 * H2O_ == 2.0 * H2_ + O2_);
    gasThermo R5(H2O_ == OH_ + 0.5 * H2_);
    gasThermo R6(H2_ + CO2_ == H2O_ + CO_);
    gasThermo R7(H2O_ + 0.5 * N2_ == H2_ + NO_);

    scalar kp1 = R1.Kn(p_, T_, 1.0);
    scalar kp2 = R2.Kn(p_, T_, 1.0);
    scalar kp3 = R3.Kn(p_, T_, 1.0);
    scalar kp4 = R4.Kn(p_, T_, 1.0);
    scalar kp5 = R5.Kn(p_, T_, 1.0);
    scalar kp6 = R6.Kn(p_, T_, 1.0);
    scalar kp7 = R7.Kn(p_, T_, 1.0);

    scalar C1 = 1.0/sqr(kp2);
    scalar C2 = 1.0/sqr(kp3);
    scalar C6 = 1.0/sqr(kp1);
    scalar C4 = 1.0 * C6/(kp2*::sqrt(kp4));

    scalar C8 = C4 * kp7/(C6*kp3);
    scalar C10 = C4 * kp1 * kp5;
    scalar C11 = C6 * kp6 / C4;


	//- Initial molar fractions computation.
	//	yStart_ is the initial mass composition for chemical equilibrium
	//	iterations and must be equal to mass composition obtained by
	//	complete oxidation approach.

	computePerfectCombustion();		

	scalarField yInit = yStart_;

	scalar massWithoutAr = sum(yStart_) - yStart_[Ar];	// rescale factor [Kg_mixWithoutAr / Kg_totalMix]

/*
   	Info << "Before rescale: " << nl	
		 << "yInit = " << yInit << nl
		 << "yStart = " << yStart_ << nl
		 << "sum of yStart = " << sum(yStart_) << nl
		 << "sum of yInit = " << massWithoutAr << endl;
*/

	yInit[Ar] = 0.0;
	yInit = yInit / massWithoutAr;	// rescale the mass fractions with respect to the reduced amount of mass to burn (Ar is removed)

/*
   	Info << "After rescale: " << nl		
		 << "yInit = " << yInit << nl
		 << "yStart = " << yStart_ << nl
		 << "sum of yStart = " << sum(yStart_) << nl
		 << "sum of yInit = " << sum(yInit) << endl;
*/

    scalar wmt = 1.0 / sum(yInit / bm_);

    scalarField xInit = wmt * yInit / bm_;

/*
   	Info << "x = " << x_ << nl	//DA COMMENTARE
   		 << "xInit = " << xInit << nl
		 << "Sum of xInit BEFORE equilibrium calculations = " 	
		 << sum(xInit) << nl << endl;
*/

    scalar X10 = xInit[O2];
    scalar X20 = xInit[N2];
    scalar X30 = xInit[CO2];
    scalar X40 = xInit[H2O];
    scalar X120 = xInit[fuel];

/*
    Info << "X10 = " << X10 << endl;
    Info << "X20 = " << X20 << endl;
    Info << "X30 = " << X30 << endl;
    Info << "X40 = " << X40 << endl;
    Info << "X120 = " << X120 << endl;
*/
    scalar A1 = 0.0;
    scalar A2 = -(2.0 * X40 + hFuel * X120)/ (X30 + cFuel * X120); // H/C ratio
    scalar A3 = -2.0 * X20 / (X30 + cFuel * X120); // N/C ratio
    scalar A4 = -(2.0 * X10 + 2.0 * X30 + X40)/(X30 + cFuel * X120); // O/C ratio

//  initial values

    X3[0] = X30;
    X7[0] = ::sqrt(X20/C2);
    X9[0] = ::sqrt(X10/C1) + 1e-08;
    X5[0] = ::sqrt(X40/(C4*X9[0]));

/*
    Info << "set initial" << endl;

    Info << "X3[0] = " << X3[0] << endl;
    Info << "X7[0] = " << X7[0] << endl;
    Info << "X9[0] = " << X9[0] << endl;
    Info << "X5[0] = " << X5[0] << endl;
*/
    bool converged = false;
    label nSteps = 0;
    while(!converged)
    {
//		Info << "nSteps = " << nSteps << endl;

        scalar c11x9 = C11/X9[nSteps];
        scalar cx3x92 = c11x9 * X3[nSteps] / X9[nSteps];

        scalar c4x5 = C4 * X5[nSteps];
        scalar c8x7 = C8 * X7[nSteps];
        scalar c1x9 = C1 * X9[nSteps];
        scalar c2x7 = C2 * X7[nSteps];
        scalar c6x5 = C6 * X5[nSteps];
        scalar c8x9 = C8 * X9[nSteps];

        scalar f1 = (2.0 * (C4 * X9[nSteps] + C6)*X5[nSteps] + 1.0 + C10*X9[nSteps])*X5[nSteps] + (c11x9+1.0)*A2*X3[nSteps];
        scalar f2 = X7[nSteps] * (1.0 + c8x9 + 2.0 * c2x7) + A3 * X3[nSteps] * (1.0 + c11x9);
        scalar f3 = X9[nSteps] * (1.0 + (C10+c4x5)*X5[nSteps] + c8x7 + 2.0*c1x9) + X3[nSteps]*(2.0 + A4 + (1.0 + A4)*c11x9);
        scalar f4 = -c1x9*X9[nSteps] + c2x7*X7[nSteps] + c6x5*X5[nSteps] + X5[nSteps] + X7[nSteps] + X3[nSteps]*(A1 - A4 - 1.0 + (A1 - A4)*c11x9)-1.0;

        simpleMatrix<scalar> A(4);
        A.source()[0] = f1;
        A.source()[1] = f2;
        A.source()[2] = f3;
        A.source()[3] = f4;

        A[0][0] = A2 + A2 * c11x9;
        A[0][1] = 1.0 + C10 * X9[nSteps] + 4.0 * X5[nSteps] * (C6 + C4*X9[nSteps]);
        A[0][2] = 0.0;
        A[0][3] = X5[nSteps] * (C10 + 2.0*c4x5) - A2 * cx3x92;

        A[1][0] = A3 + A3 * c11x9;
        A[1][1] = 0.0;
        A[1][2] = 1.0 + c8x9 + 4.0 * c2x7;
        A[1][3] = c8x7 - A3 * cx3x92;

        A[2][0] = 2.0  + A4 + (1.0 + A4) * c11x9;
        A[2][1] = X9[nSteps] * (C10 + 2.0 * c4x5);
        A[2][2] = c8x9;
        A[2][3] = X5[nSteps]*(C10 + c4x5)+1.0+c8x7+4.0*c1x9-(1.0+A4)*cx3x92;

        A[3][0] = A1 - A4 - 1.0 + (A1 - A4)*c11x9;
        A[3][1] = 1.0 + 2.0 * c6x5;
        A[3][2] = 1.0 + 2.0 * c2x7;
        A[3][3] = -2.0 * c1x9 - (A1 - A4) * cx3x92;

        scalarField ddx = A.LUsolve();

        X3[nSteps + 1] = mag(X3[nSteps] - ddx[0]);
        X5[nSteps + 1] = mag(X5[nSteps] - ddx[1]);
        X7[nSteps + 1] = mag(X7[nSteps] - ddx[2]);
        X9[nSteps + 1] = mag(X9[nSteps] - ddx[3]);

        scalarField sf(4, 0.0);

        sf[0] = mag(ddx[0]/X3[nSteps]);
        sf[1] = mag(ddx[1]/X5[nSteps]);
        sf[2] = mag(ddx[2]/X7[nSteps]);
        sf[3] = mag(ddx[3]/X9[nSteps]);

        scalar sfMax = max(sf);

        scalarField sf0(4, 0.0);

        sf0[0] = mag(X3[nSteps+1]);
        sf0[1] = mag(X5[nSteps+1]);
        sf0[2] = mag(X7[nSteps+1]);
        sf0[3] = mag(X9[nSteps+1]);

        scalar sf0Max = max(sf0);

        {
            x_[O2] = C1*sqr(X9[nSteps+1]);
            x_[N2] = C2*sqr(X7[nSteps+1]);
			// Ar not updated because not present
            x_[CO2] = X3[nSteps+1];
            x_[H2O] = C4*X9[nSteps+1]*sqr(X5[nSteps+1]);
            x_[H] = X5[nSteps+1];
            x_[H2] = C6*sqr(X5[nSteps+1]);
            x_[N] = X7[nSteps+1];
            x_[NO] = C8*X7[nSteps+1]*X9[nSteps+1];
            x_[O] = X9[nSteps+1];
            x_[OH] = C10*X5[nSteps+1]*X9[nSteps+1];
            x_[CO] = C11*X3[nSteps+1]/X9[nSteps+1];
			// Fuel not updated
        }

//     	Info << "x = " << x_ << endl;
//     	Info << "Sum of x AFTER equilibrium calculations = " << sum(x_) << endl;
//		There is no x_[fuel] in sum because it is assumed to be equal to 0

        if((sfMax < 1e-3) && (sf0Max > 0.0))
        {
            converged = true;
            x_[O2] = C1*sqr(X9[nSteps+1]);
            x_[N2] = C2*sqr(X7[nSteps+1]);
            x_[CO2] = X3[nSteps+1];
            x_[H2O] = C4*X9[nSteps+1]*sqr(X5[nSteps+1]);
            x_[H] = X5[nSteps+1];
            x_[H2] = C6*sqr(X5[nSteps+1]);
            x_[N] = X7[nSteps+1];
            x_[NO] = C8*X7[nSteps+1]*X9[nSteps+1];
            x_[O] = X9[nSteps+1];
            x_[OH] = C10*X5[nSteps+1]*X9[nSteps+1];
            x_[CO] = C11*X3[nSteps+1]/X9[nSteps+1];
            x_[fuel] = 0.0;

            x_[fuel] = 0.0;
            y_[fuel] = 0.0;

            x_[Ar] = 0.0;
            y_[Ar] = 0.0;

//     		Info << "Sum of x AFTER ALL equilibrium calculations = " << sum(x_) << endl;

            wmt = 0.0;

            for(label kk = 0; kk <= 12; kk++)
            {
                wmt += bm_[kk] * x_[kk];
            }

            for(label kk = 0; kk <= 12; kk++)
            {
                y_[kk] = bm_[kk] * x_[kk]/wmt;	// [Kg_i / Kg_mixWithoutAr]
            }

			/*
   			Info << "Before rescale: " << nl	
		 		 << "y = " << y_ << nl
		 		 << "yStart = " << yStart_ << nl
		 		 << "sum of yStart = " << sum(yStart_) << nl
		 		 << "sum of y = " << sum(y_) << endl;
			*/

			//- Rescale of the total burned mass to the total mass with the removed Ar
		
			y_ = y_ * massWithoutAr;	// [Kg_i / Kg_totalMix]

			/*
   			Info << "After rescale: " << nl	
		 		 << "y = " << y_ << nl
		 		 << "yStart = " << yStart_ << nl
		 		 << "sum of yStart = " << sum(yStart_) << nl
		 		 << "sum of y = " << sum(y_) << endl;
			*/

			//- Addition of the removed mass of Ar 

			y_[Ar] = yStart_[Ar];

			/*
   			Info << "After Ar addition: " << nl
		 		 << "y = " << y_ << nl
		 		 << "yStart = " << yStart_ << nl
		 		 << "sum of yStart = " << sum(yStart_) << nl
		 		 << "sum of y = " << sum(y_) << endl;
			*/

			//- Molar composition (including Ar) computation

            wmt = 0.0;			

    		wmt = 1.0 / sum(y_ / bm_);

    		scalarField xFinal = wmt * y_ / bm_;

			x_ = xFinal;

			/*
      		Info << "Equilibrium calculation converged in " << nSteps+1 << " steps" << endl;
      		Info << "x_Ar = " << x_[Ar] << endl;
      		Info << "x_ = " << x_ << endl;
      		Info << "y_ = " << y_ << endl;
 
      		Info << "Sum of x = " << sum(x_) << endl;
      		Info << "Sum of y = " << sum(y_) << endl;
			*/
			
            return;

        }

        if(nSteps == 100)
        {

            converged = true;
            Info << "Equilibrium calculation not converged, assuming perfect combustion" << endl;
            Info << "phi = " << eqvr_ << ", T = " << T_ << ", p = " << p_ << endl;

            y_ = yStart_;

            wmt = 0.0;			

    		wmt = 1.0 / sum(y_ / bm_);

    		scalarField xStart = wmt * y_ / bm_;

			x_ = xStart;		// CONTROLLARE! Riporto anche le frazioni molari a quelle iniziali

            return;

        }

        nSteps++;

    }

}



void Foam::eqFunctions::computeRichEquilibrium()
{
    scalar cFuel = nFuel_;
    scalar hFuel = 2*mFuel_;
    scalar oFuel = oFuel_;
    scalar nFuel = niFuel_;


	//- Initial molar fractions computation.
	//	yStart_ is the initial mass composition for chemical equilibrium
	//	iterations and must be equal to mass composition obtained by
	//	complete oxidation approach.

	computePerfectCombustion();

    scalar wmt = 1.0 / sum(yStart_ / bm_);

    scalarField xInit = wmt * yStart_ / bm_;


	// number of atoms of each "nucleus" (C, O, H, N, Ar) in initial combustion products

	scalarField molInit = molPerfectCombustionProducts_;

    scalar Sc = molInit[CO]+molInit[CO2]+cFuel*molInit[fuel];

    scalar So = molInit[CO]+2.0*molInit[CO2]+molInit[H2O]+2.0*molInit[O2]+molInit[O]+molInit[OH]+molInit[NO]+oFuel*molInit[fuel]; // ULTIMO TERMINE AGGIUNTO

    scalar Sh = 2.0*molInit[H2O]+2.0*molInit[H2]+molInit[H]+molInit[OH]+hFuel*molInit[fuel];

    scalar Sn = 2.0*molInit[N2]+molInit[NO]+molInit[N]+nFuel*molInit[fuel]; // ULTIMI 2 TERMINI AGGIUNTI

	scalar Sar = molInit[Ar];


    x_ = 0.0;

    scalarField molFin(bm_.size(), 0.0);

    molFin[CO] = So;	// with rich mixture all O makes ties with C (because in this case there is no H2O)
    molFin[fuel] = (Sc - So)/cFuel;		// exceeding C atoms (with respect to O atoms) remain in fuel
    molFin[H2] = (Sh/2) - ((hFuel * x_[fuel])/2);
    molFin[N2] = (Sn/2) - ((nFuel * x_[fuel])/2);
    molFin[Ar] = Sar;

    scalar totMol = sum(molFin);	// total moles of final combustion products

    x_[CO] = molFin[CO]/totMol;
    x_[fuel] = molFin[fuel]/totMol;
    x_[H2] = molFin[H2]/totMol;
    x_[N2] = molFin[N2]/totMol;
    x_[Ar] = molFin[Ar]/totMol;

    y_ = 0.0;

    wmt = 0.0;

    for(label kk = 0; kk <= 12; kk++)
    {
        wmt += bm_[kk] * x_[kk];
    }

    for(label kk = 0; kk <= 12; kk++)
    {
        y_[kk] = bm_[kk] * x_[kk]/wmt;
    }

}


void Foam::eqFunctions::computeAdiabaticFlameTemperature
(
    const Foam::scalar& Tu,
    const Foam::scalar& Tb,
    const Foam::scalar& yO2,
    const Foam::scalar& yN2,
    const Foam::scalar& yAr,
    const Foam::scalar& yCO2,
    const Foam::scalar& yH2O,
    const Foam::scalar& yH,
    const Foam::scalar& yH2,
    const Foam::scalar& yN,
    const Foam::scalar& yNO,
    const Foam::scalar& yO,
    const Foam::scalar& yOH,
    const Foam::scalar& yCO,
    const Foam::scalar& yFuel,
    const Switch& chemicalEquilibrium
)
{
    scalar pDummy = 1e5; 

    if(eqvr_ > 3.0 || eqvr_ < .1)
    {
        yad_[O2] = yO2;
        yad_[N2] = yN2;
        yad_[Ar] = yAr;
        yad_[CO2] = yCO2;
        yad_[H2O] = yH2O;
        yad_[H] = yH;
        yad_[H2] = yH2;
        yad_[N] = yN;
        yad_[NO] = yNO;
        yad_[O] = yO;
        yad_[OH] = yOH;
        yad_[CO] = yCO;
        yad_[fuel] = yFuel;

        y_ = yad_;
        scalar xtot = 0.0;
        xtot = sum(y_/bm_);
        x_ = (y_/bm_)/xtot;

        return;
    }

//  Info << "sum mass fractions react = "  << yO2 + yN2 + yAr + yCO2 + yH2O + yH + yH2 + yN + yNO + yO + yOH + yCO + yFuel  << endl;

	//- Definition of (unburned) reactants mixture.

    scalar Sfuel = yFuel/Fuel_.W();
    scalar So2   = yO2/O2_.W();
    scalar Sn2   = yN2/N2_.W();
    scalar Sar   = yAr/Ar_.W();
    scalar Sco   = yCO/CO_.W();
    scalar Sco2  = yCO2/CO2_.W();
    scalar Sh2o  = yH2O/H2O_.W();
    scalar Sn = yN/N_.W();
    scalar Sno = yNO/NO_.W();
    scalar Soh = yOH/OH_.W();
    scalar So1 = yO/O_.W();
    scalar Sh2 = yH2/H2_.W();
    scalar Sh1 = yH/H_.W();

    scalar Sinit = Sfuel+So2+Sn2+Sar+Sco+Sco2+Sh2o+Sn+Sno+Sh2+So1+Sh1+Soh;	// 1/(MM_tracers_mixture)

    gasThermo reactants =
    (
            (Sfuel)*Fuel_
        +   (So2)*O2_
        +   (Sn2)*N2_
        +   (Sar)*Ar_
        +   (Sco)*CO_
        +   (Sco2)*CO2_
        +   (Sh2o)*H2O_
        +   (Sn)*N_
        +   (Sno)*NO_
        +   (Soh)*OH_
        +   (So1)*O_
        +   (Sh2)*H2_
        +   (Sh1)*H_
    );

	//- Definition of a reference temperature to T_.
	//	If eqT is changed, then even T_ is updated.

    scalar& eqT = T_;

	//* * * * * * * * * * * * * * * * * * * * * * Complete oxidation approach * * * * * * * * * * * * * * * * * * * * * * * * *//

    if(!chemicalEquilibrium)
    {
		//- Computation and definition of burned gases 
		//	obtained by complete oxidation approach.

    	computePerfectCombustion();

    	Sfuel = y_[fuel]/Fuel_.W();
   		So2   = y_[O2]/O2_.W();
    	Sn2   = y_[N2]/N2_.W();
    	Sar   = y_[Ar]/Ar_.W();
    	Sco   = y_[CO]/CO_.W();
    	Sco2  = y_[CO2]/CO2_.W();
    	Sh2o  = y_[H2O]/H2O_.W();
    	Sn 	= y_[N]/N_.W();
    	Sno = y_[NO]/NO_.W();
    	Soh = y_[OH]/OH_.W();
    	So1 = y_[O]/O_.W();
    	Sh2 = y_[H2]/H2_.W();
    	Sh1 = y_[H]/H_.W();

		scalar Sfin = Sfuel+So2+Sn2+Sar+Sco+Sco2+Sh2o+Sn+Sno+Sh2+So1+Sh1+Soh;	// 1/(MM_perf_comb_products_mixture)

    	gasThermo productsInit =
    	(
    	        (Sfuel)*Fuel_
    	    +   (So2)*O2_
    	    +   (Sn2)*N2_
    	    +   (Sar)*Ar_
    	    +   (Sco)*CO_
    	    +   (Sco2)*CO2_
    	    +   (Sh2o)*H2O_
    	    +   (Sn)*N_
    	    +   (Sno)*NO_
    	    +   (Soh)*OH_
    	    +   (So1)*O_
    	    +   (Sh2)*H2_
    	    +   (Sh1)*H_
    	);

		//- Computation of the adiabatic flame T 
		//	by absolute enthalpy conservation.

    	adiabaticFlameT_ = productsInit.THa(reactants.Ha(pDummy, Tu), pDummy, 2000.0);

    	yad_ = y_;

        return;
		
		// In this case, functions x() and y() give, respectively, the molar and mass fractions vectors
		// obtained after a complete oxidation (perfect combustion).
    }

	//* * * * * * * * * * * * * * * * * * * * * Chemical equilibrium approach * * * * * * * * * * * * * * * * * * * * * * * * *//

	//- Initialization of T_ for adiabaticFlameT iterations.
		//	If adiabaticFlameT was already computed at previous time-step, 
		//	parameter Tb should be equal to that adiabaticFlameT to reduce the
		// 	number of iterations!
  
    if(Tb < SMALL)	// If Tb = 0, the initial temperature for iterations is the complete oxidation adiabaticFlameT
    {
		/*
   		Info << "Inside Perfect Combustion initial temperature!" << endl;
				
   		Info << "Pre perfect combustion: " << nl
			 << "yStart = " << yStart_ << nl
			 << "x = " << x_ << nl
			 << "y = " << y_ << nl
			 << "yad = " << yad_ << endl;
		*/

		//- Computation and definition of burned gases 
		//	obtained by complete oxidation approach.	

    	computePerfectCombustion();

    	Sfuel = y_[fuel]/Fuel_.W();
   		So2   = y_[O2]/O2_.W();
    	Sn2   = y_[N2]/N2_.W();
    	Sar   = y_[Ar]/Ar_.W();
    	Sco   = y_[CO]/CO_.W();
    	Sco2  = y_[CO2]/CO2_.W();
    	Sh2o  = y_[H2O]/H2O_.W();
    	Sn 	= y_[N]/N_.W();
    	Sno = y_[NO]/NO_.W();
    	Soh = y_[OH]/OH_.W();
    	So1 = y_[O]/O_.W();
    	Sh2 = y_[H2]/H2_.W();
    	Sh1 = y_[H]/H_.W();

		scalar Sfin = Sfuel+So2+Sn2+Sar+Sco+Sco2+Sh2o+Sn+Sno+Sh2+So1+Sh1+Soh;	// 1/(MM_perf_comb_products_mixture)

    	gasThermo productsInit =
    	(
    	        (Sfuel)*Fuel_
    	    +   (So2)*O2_
    	    +   (Sn2)*N2_
    	    +   (Sar)*Ar_
    	    +   (Sco)*CO_
    	    +   (Sco2)*CO2_
    	    +   (Sh2o)*H2O_
    	    +   (Sn)*N_
    	    +   (Sno)*NO_
    	    +   (Soh)*OH_
    	    +   (So1)*O_
    	    +   (Sh2)*H2_
    	    +   (Sh1)*H_
    	);

		//- Initialization of T_ and of adiabaticFlameT_ at the   
		//	adiabaticFlameT computed by complete oxidation approach.

    	adiabaticFlameT_ = productsInit.THa(reactants.Ha(pDummy, Tu), pDummy, 2000.0);

    	eqT = adiabaticFlameT_;
		
		/*				
   		Info << "End of initialization with Perfect Combustion: " << nl	
			 << "x = " << x_ << nl
			 << "y = " << y_ << nl
			 << "yStart = " << yStart_ << nl
			 << "yad = " << yad_ << nl
			 << "eqT = " << eqT << nl
			 << "T = " << T_ << nl
			 << "adiabaticFlameT = " << adiabaticFlameT_ << endl;
		*/				
    }    
    else	// If Tb different from 0, the initial temperature for iterations is Tb
    {
		/*
   		Info << "Inside User Specified initial temperature!" << endl;
		*/

		//- Initialization of T_ and of adiabaticFlameT_ at 
		//	temperature specified by the user. 
		//	It should be the previous step adiabaticFlameT.

        eqT = Tb;  

		adiabaticFlameT_ = eqT;
	
		/*	
   		Info << "End of initialization with User Specified initial conditions: " << nl		
			 << "x = " << x_ << nl
			 << "y = " << y_ << nl
			 << "yStart = " << yStart_ << nl
			 << "yad = " << yad_ << nl
			 << "eqT = " << eqT << nl
			 << "T = " << T_ << nl
			 << "adiabaticFlameT = " << adiabaticFlameT_ << endl;
		*/	
    }

    scalar eqTNew = eqT;

	//- Iterations on adiabatic flame T until convergence. 
		// 	The first mixture of products is obtained starting from adiabatic flame T
		// 	of the previous iteration (or of perfect combustion one), so the 
		//	temperature obtained by absolute enthalpy conservation (eqTNew) is not 
		//	the final adiabatic flame T with chemical equilibrium approach. 
		// 	It is necessary to iterate on the computed adiabatic flame T (because
		//	the mixture of products is obtained from it) until convergence.

    for (label j = 1; j < 10; j++) //PROBLEMA!..RIDURRE ITERAZIONI!!!
    {
		/*
   		Info << "Pre equilibrium: " << nl
			 << "yStart = " << yStart_ << nl
			 << "y = " << y_ << endl;
		*/

		//- Computation and definition of burned gases 
		//	obtained by chemical equilibrium approach at
		//	temperature T_ and pressure p_.	

        computeEquilibrium(); 

		/*
   		Info << "Post equilibrium: " << nl
			 << "yStart = " << yStart_ << nl
			 << "y = " << y_ << nl
			 << "sum of y = " << sum(y_) << nl
			 << "y Ar = " << y_[Ar] << endl;
		*/		

		//- Computation of adiabatic flame T composition
		//	under the hypothesis of inert N2 (N and NO 
		//	are redistributed in N2 and O2).

      	scalarField y_InertN2 = yadInertN2();

		y_ = y_InertN2;

		/*		
   		Info << "Post redistribution: " << nl
			 << "yStart = " << yStart_ << nl
			 << "y = " << y_ << nl
			 << "sum of y = " << sum(y_) << nl
			 << "y Ar = " << y_[Ar] << endl;
		*/

    	Sfuel = y_[fuel]/Fuel_.W();
    	So2   = y_[O2]/O2_.W();
    	Sn2   = y_[N2]/N2_.W();
   		Sar   = y_[Ar]/Ar_.W();
    	Sco   = y_[CO]/CO_.W();
    	Sco2  = y_[CO2]/CO2_.W();
    	Sh2o  = y_[H2O]/H2O_.W();
    	Sn 	= y_[N]/N_.W();
    	Sno = y_[NO]/NO_.W();
    	Soh = y_[OH]/OH_.W();
    	So1 = y_[O]/O_.W();
    	Sh2 = y_[H2]/H2_.W();
    	Sh1 = y_[H]/H_.W();

        yad_ = y_;		// update adiabatic composition at last computed composition

        scalar Stot = Sfuel+So2+Sn2+Sar+Sco+Sco2+Sh2o+Sn+Sno+Sh2+So1+Sh1+Soh;

        gasThermo products =
        (
	            (Sfuel)*Fuel_
	        +   (So2)*O2_
	        +   (Sn2)*N2_
	        +   (Sar)*Ar_
 	        +   (Sco)*CO_
    	    +   (Sco2)*CO2_
    	    +   (Sh2o)*H2O_
    	    +   (Sn)*N_
    	    +   (Sno)*NO_
    	    +   (Soh)*OH_
    	    +   (So1)*O_
    	    +   (Sh2)*H2_
    	    +   (Sh1)*H_
        );

		//- Computation of the adiabatic flame T 
		//	by absolute enthalpy conservation.

      	eqTNew = products.THa(reactants.Ha(pDummy, Tu), pDummy, adiabaticFlameT_);

		/*
        Info << "Previous step adiabaticFlameT = " << adiabaticFlameT_ << ", eqTNew = " << eqTNew 
			 << ", Tu = " << Tu << ", eqT = " << eqT << ", eqvr = " << eqvr_ << ", j = " << j << endl;
        Info << "eqTNew = " << eqTNew << ", j = " << j << endl;
        Info << "T = " << T_ << endl;	
		*/

       if( mag(eqTNew - eqT)/eqT < eqTempTol_ )
       {
			//- Update T_ and adiabaticFlameT_ at 
			//	final temperature. 

           	eqT = 0.5 * (eqT + eqTNew);
         	adiabaticFlameT_ = eqT;

			/*
   			Info << "End of adiabaticFlameT iterations: " << nl		
			 	 << "n of iterations = " << j << nl
			 	 << "x = " << x_ << nl
			 	 << "y = " << y_ << nl
			 	 << "yStart = " << yStart_ << nl
			 	 << "yad = " << yad_ << nl
			 	 << "eqT = " << eqT << nl
			 	 << "T = " << T_ << nl
			 	 << "adiabaticFlameT = " << adiabaticFlameT_ << endl;
			*/

           	j=15;
       }
       else
       {
			//- Update T_ and adiabaticFlameT_ at 
			//	next step temperature.

            eqT = 0.5 * (eqT + eqTNew);
            adiabaticFlameT_ = eqT;
       }

//     Info << "eqT = " << eqT << endl;
    }

// 	Info <<  "Tu = " << Tu << ", y = " << y_ << ", Tb = " << Tb << ", adiabaticFlameT = " << adiabaticFlameT_ << endl;

}


void Foam::eqFunctions::getBurnedGasFractions
(
    const Foam::scalar& c,
    const Foam::scalar& yO2P,
    const Foam::scalar& yN2,
    const Foam::scalar& yAr,
    const Foam::scalar& yCO2,
    const Foam::scalar& yH2O,
    const Foam::scalar& yH,
    const Foam::scalar& yH2,
    const Foam::scalar& yN,
    const Foam::scalar& yNO,
    const Foam::scalar& yO,
    const Foam::scalar& yOH,
    const Foam::scalar& yCO,
    const Foam::scalar& yFuelP,

    const Foam::scalar& ytO2,
    const Foam::scalar& ytN2,
    const Foam::scalar& ytAr,
    const Foam::scalar& ytCO2,
    const Foam::scalar& ytH2O,
    const Foam::scalar& ytH,
    const Foam::scalar& ytH2,
    const Foam::scalar& ytN,
    const Foam::scalar& ytNO,
    const Foam::scalar& ytO,
    const Foam::scalar& ytOH,
    const Foam::scalar& ytCO,
    const Foam::scalar& ytFuel
)
{

/*
    Info << "Get burned gas fractions" << endl << nl;


    Info << "Mass fractions of a burned/unburned gas mixture, at a given c value: " << endl;

    Info << "c  = " << c    << endl;
    Info << "yO2P  = " << yO2P    << endl;
    Info << "yN2  = " <<  yN2   << endl;
    Info << "yAr  = " <<  yAr   << endl;
    Info << "yCO2  = " << yCO2    << endl;
    Info << "yH2O  = " << yH2O    << endl;
    Info << "yH  = " <<  yH   << endl;
    Info << "yH2  = " << yH2   << endl;
    Info << "yN  = " <<  yN   << endl;
    Info << "yNO  = " << yNO   << endl;
    Info << "yO  = " <<  yO   << endl;
    Info << "yOH  = " << yOH   << endl;
    Info << "yCO  = " << yCO   << endl;
    Info << "yFuelP  = " << yFuelP  << endl;
*/

	// For a generic chemical specie X (e.g. O2, N2, CO2, etc.)
	// and from equation: yX = c * yBurnX + (1 - c) * ytX
	// known yX, ytX and c
	// yBurnX is calculated

    yBurn_ = 0.0;

//	scalar o2P 	= yO2P - (1.0 - c) * ytO2;	// metto questo se yO2P è uguale a ad ogni altro generico yX
    scalar n2P 	= yN2 - (1.0 - c) * ytN2;		
    scalar arP 	= yAr - (1.0 - c) * ytAr;		
    scalar co2P = yCO2 - (1.0 - c) * ytCO2;		
    scalar h2oP = yH2O - (1.0 - c) * ytH2O;		
    scalar hP 	= yH - (1.0 - c) * ytH;			
    scalar h2P 	= yH2 - (1.0 - c) * ytH2;		
    scalar nP 	= yN - (1.0 - c) * ytN;		
    scalar noP 	= yNO - (1.0 - c) * ytNO;		
    scalar oP 	= yO - (1.0 - c) * ytO;			
    scalar ohP 	= yOH - (1.0 - c) * ytOH;		
    scalar coP 	= yCO - (1.0 - c) * ytCO;		
//	scalar fuelP = yFuelP - (1.0 - c) * ytFuel;	// metto questo se yFuelP è uguale a ad ogni altro generico yX

/*
    Info << "O2P = " << yO2P << endl;
    Info << "N2 = " << yN2 << endl;
    Info << "co2P = " << co2P << endl;
    Info << "coP = " << coP << endl;
*/

    yBurn_[O2] 	= yO2P / c;	//?? yO2P è uguale a (yO2 - (1 - c) * ytO2) ??
    yBurn_[N2] 	= n2P / c;
    yBurn_[Ar] 	= arP / c;
    yBurn_[CO2] = co2P / c;
    yBurn_[H2O] = h2oP / c;
    yBurn_[H] 	= hP / c;
    yBurn_[H2] 	= h2P / c;
    yBurn_[N] 	= nP / c;		
    yBurn_[NO] 	= noP / c;		
    yBurn_[O] 	= oP / c;		
    yBurn_[OH] 	= ohP / c;		
    yBurn_[CO] 	= coP / c;
    yBurn_[fuel] = yFuelP / c;	//?? yFuelP è uguale a (yFuel - (1 - c) * ytFuel) ??

/*
    Info << "sum = " << sum(yBurn_) << endl;
    Info << yBurn_ << endl;
*/
}


const Foam::scalarField& Foam::eqFunctions::yadInertN2()
{
	//- This function, after an adiabatic flame T computation,
	//	calculates the adiabatic composition with the hypothesis
	//	of inert N2 (N and NO are redistributed in N2 and O2).

	/*	
	Info << "Pre redistribution: " << nl
		 << "yStart = " << yStart_ << nl
		 << "y = " << y_ << nl
		 << "sum of y = " << sum(y_) << nl
		 << "y Ar = " << y_[Ar] << nl
		 << "x = " << x_ << nl
		 << "sum of x = " << sum(x_) << nl
		 << "x Ar = " << x_[Ar] << nl
		 << "yadInertN2 = " << yadInertN2_ << nl
		 << "sum of yadInertN2 = " << sum(yadInertN2_) << endl;
	*/

	scalar xo2 = x_[O2];
	scalar xn2 = x_[N2];
	scalar xar = x_[Ar];
	scalar xco2 = x_[CO2];
	scalar xh2o = x_[H2O];
	scalar xh = x_[H];
 	scalar xh2 = x_[H2];
	scalar xn = x_[N];
	scalar xno = x_[NO];
 	scalar xo = x_[O];
 	scalar xoh = x_[OH];
	scalar xco = x_[CO];
 	scalar xfuel = x_[fuel];

	//- O and N atom balances (considering 1 kmol of products)

	scalar nO = 2.0 * xo2 + 2.0 * xco2 + xh2o + xno + xo + xoh + xco + oFuel_ * xfuel;
	scalar nN = 2.0 * xn2 + xn + xno + niFuel_ * xfuel;

	//- Redistirbution of atoms present in N and NO to N2 and O2 (because inert N2 hypothesis)

	xn2 = 0.5 * (nN - niFuel_ * xfuel);
	xo2 = 0.5 * (nO - 2.0 * xco2 - xh2o - xo - xoh - xco - oFuel_ * xfuel);

	xn = 0.0;
	xno = 0.0;

	//- Generation of mixture with inert N2 hypothesis (where N and NO are redistributed in N2 and O2)

	scalar totMass = xo2 * bm_[O2] +
                   	 xn2 * bm_[N2] +
                  	 xar * bm_[Ar] +
                  	 xco2 * bm_[CO2] +
					 xh2o * bm_[H2O] +
                  	 xh * bm_[H] +
                   	 xh2 * bm_[H2] +
                  	 xn * bm_[N] +
                   	 xno * bm_[NO] +
                   	 xo * bm_[O] +
                  	 xoh * bm_[OH] +
                   	 xco * bm_[CO] +                  	 
                   	 xfuel * bm_[fuel];

	scalar yo2 = xo2 * bm_[O2] / totMass;
	scalar yn2 = xn2 * bm_[N2] / totMass;
	scalar yar = xar * bm_[Ar] / totMass;
 	scalar yco2 = xco2 * bm_[CO2]  / totMass;
	scalar yh2o = xh2o * bm_[H2O] / totMass;
  	scalar yh = xh * bm_[H] / totMass;
 	scalar yh2 = xh2 * bm_[H2] / totMass;
  	scalar yn = xn * bm_[N] / totMass;
  	scalar yno = xno * bm_[NO] / totMass;
	scalar yo = xo * bm_[O] / totMass;
	scalar yoh = xoh * bm_[OH] / totMass;
	scalar yco = xco * bm_[CO] / totMass;
	scalar yfuel = xfuel * bm_[fuel] / totMass;

	yadInertN2_[O2] = yo2;
	yadInertN2_[N2] = yn2;
	yadInertN2_[Ar] = yar;
	yadInertN2_[CO2] = yco2;
	yadInertN2_[H2O] = yh2o;
	yadInertN2_[H] = yh;
	yadInertN2_[H2] = yh2;
	yadInertN2_[N] = yn;
	yadInertN2_[NO] = yno;
	yadInertN2_[O] = yo;
	yadInertN2_[OH] = yoh;
	yadInertN2_[CO] = yco;
	yadInertN2_[fuel] = yfuel;

	/*
	Info << "Post redistribution: " << nl
		 << "yStart = " << yStart_ << nl
		 << "y = " << y_ << nl
		 << "sum of y = " << sum(y_) << nl
		 << "y Ar = " << y_[Ar] << nl
		 << "yadInertN2 = " << yadInertN2_ << nl
		 << "sum of yadInertN2 = " << sum(yadInertN2_) << nl
		 << "yadInertN2 Ar = " << yadInertN2_[Ar] << endl;
	*/

	return yadInertN2_;
}


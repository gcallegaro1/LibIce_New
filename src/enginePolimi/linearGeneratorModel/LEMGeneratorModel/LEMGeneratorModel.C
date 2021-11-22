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
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Description

\*---------------------------------------------------------------------------*/
#include "error.H"
#include "LEMGeneratorModel.H"
#include "runTimeSelectionTables.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

defineTypeNameAndDebug(LEMGeneratorModel, 0);
addToRunTimeSelectionTable(linearGeneratorModel, LEMGeneratorModel, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

LEMGeneratorModel::LEMGeneratorModel
(
    const dictionary& dict
)
:
    linearGeneratorModel(dict),
    coeffsDict_(dict.subDict("freePiston").subDict(typeName + "Data")),
    H_(readScalar(coeffsDict_.lookup("H"))),
    N_(readScalar(coeffsDict_.lookup("N"))),
    Rs_(readScalar(coeffsDict_.lookup("Rs"))),
    Rl_(readScalar(coeffsDict_.lookup("Rl"))),
    Ls_(readScalar(coeffsDict_.lookup("Ls"))),
    Mu_(readScalar(coeffsDict_.lookup("Mu"))),
    ge_(readScalar(coeffsDict_.lookup("ge"))),
    Hc_(readScalar(coeffsDict_.lookup("Hc"))),
    hm_(readScalar(coeffsDict_.lookup("hm"))),
    Tau_(readScalar(coeffsDict_.lookup("Tau"))),
    Taup_(readScalar(coeffsDict_.lookup("Taup"))),
    Bm_(0.0),
    v1_(0.0),
    v2_(0.0),
    v3_(0.0),
    Cr_(0.0),
    current_(0.0)
{
    Info << "constructing WiebeQ" << endl;
}

// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

LEMGeneratorModel::~LEMGeneratorModel()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalar LEMGeneratorModel::FGen(scalar pistonVel, scalar time) const
{
	
    Bm_ = (Mu_/ge_)*(4 /Foam::constant::mathematical::pi)*Hc_*hm_* Foam::sin(Foam::constant::mathematical::pi *Tau_ / (2*Taup_));
	
    Cr_ = 6.0 * sqr(H_*N_*Bm_) * (1.0 /(Rs_+Rl_)); 
	
    Info <<"Bm = " << Bm_ << endl;
    Info <<"Cr = " << Cr_ << endl;
	
    return -Cr_*(1-Foam::exp(-(Rs_+Rl_)*(time/Ls_)))*pistonVel;	
   	
}

scalar LEMGeneratorModel::E1(scalar position, scalar pistonVel) const
{
    return  H_ * N_ * Hc_ * hm_ * (Mu_ / ge_ ) * (8/ Foam::constant::mathematical::pi) * Foam::sin ( Foam::constant::mathematical::pi * Tau_ / ( 2 * Taup_)) * Foam::sin ( Foam::constant::mathematical::pi * position / Taup_) * pistonVel ;
}

scalar LEMGeneratorModel::E2(scalar position, scalar pistonVel) const
{
    return  H_ * N_ * Hc_ * hm_ * (Mu_ / ge_ ) * (8/ Foam::constant::mathematical::pi) * Foam::sin ( Foam::constant::mathematical::pi * Tau_ / ( 2 * Taup_)) * Foam::sin (( Foam::constant::mathematical::pi * position / Taup_) - (2 * Foam::constant::mathematical::pi /3 )) * pistonVel ;
}


scalar LEMGeneratorModel::E3(scalar position, scalar pistonVel) const
{
    return  H_ * N_ * Hc_ * hm_ * (Mu_ / ge_ ) * (8/ Foam::constant::mathematical::pi) * Foam::sin ( Foam::constant::mathematical::pi * Tau_ / ( 2 * Taup_)) * Foam::sin (( Foam::constant::mathematical::pi * position / Taup_) + (2 * Foam::constant::mathematical::pi /3 )) * pistonVel ;
}

scalar LEMGeneratorModel::C(scalar position, scalar pistonVel, scalar time) const
{
    v1_ = H_ * N_ * Hc_ * hm_ * (Mu_ / ge_ ) * (8/ Foam::constant::mathematical::pi) * Foam::sin ( Foam::constant::mathematical::pi * Tau_ / ( 2 * Taup_)) * Foam::sin ( Foam::constant::mathematical::pi * position / Taup_) * pistonVel ;

    return  (v1_ / ( Rs_+Rl_ )) * (1-Foam::exp( (-(Rs_+Rl_)/Ls_) * time) );

}

scalar LEMGeneratorModel::Power(scalar position, scalar pistonVel, scalar time) const
{ 
    v1_ = H_ * N_ * Hc_ * hm_ * (Mu_ / ge_ ) * (8/ Foam::constant::mathematical::pi) * Foam::sin ( Foam::constant::mathematical::pi * Tau_ / ( 2 * Taup_)) * Foam::sin ( Foam::constant::mathematical::pi * position / Taup_) * pistonVel;
 
    current_=(v1_ / ( Rs_+Rl_ )) * (1-Foam::exp( (-(Rs_+Rl_)/Ls_) * time) );
 
    return  1.732*v1_*current_;
}
} // End namespace Foam

// ************************************************************************* //

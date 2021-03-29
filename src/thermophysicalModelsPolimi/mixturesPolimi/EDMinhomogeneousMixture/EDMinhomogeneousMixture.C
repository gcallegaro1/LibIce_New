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
    EDMinhomogeneousMixture

Description

\*---------------------------------------------------------------------------*/

#include "EDMinhomogeneousMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ThermoType>
const char* EDMinhomogeneousMixture<ThermoType>::specieNames_[13] =
{"fuel","ox","egr","O2","N2","H2","NO","OH","O","H","CO2","CO","H2O"};


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
EDMinhomogeneousMixture<ThermoType>::EDMinhomogeneousMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh
)
:
    basicMultiComponentMixture(thermoDict, speciesTable(nSpecies_, specieNames_), mesh),
    
    speciesDict_(thermoDict.subDict("thermodynamicProperties")),
    
    stoicRatio_(thermoDict.lookup("stoichiometricAirFuelMassRatio")),
    
    fuel_(speciesDict_.lookup("fuel")),
    ox_(speciesDict_.lookup("ox")),
    egr_(speciesDict_.lookup("egr")),
    
    O2_(speciesDict_.lookup("O2")),
    N2_(speciesDict_.lookup("N2")),
    H2_(speciesDict_.lookup("H2")),
    NO_(speciesDict_.lookup("NO")),
    OH_(speciesDict_.lookup("OH")),
    O_(speciesDict_.lookup("O")),
    H_(speciesDict_.lookup("H")),
    CO2_(speciesDict_.lookup("CO2")),
    CO_(speciesDict_.lookup("CO")),
    H2O_(speciesDict_.lookup("H2O")),
    
    products_(speciesDict_.lookup("products")),
    
    diffusive_("diffusive", ox_),
    
    mixture_("mixture", fuel_),
    
    Yfuel_(Y("fuel")),
    Yox_(Y("ox")),
    Yegr_(Y("egr")),
    
    YO2_(Y("O2")),
    YN2_(Y("N2")),
    YH2_(Y("H2")),
    YNO_(Y("NO")),
    YOH_(Y("OH")),
    YO_(Y("O")),
    YH_(Y("H")),
    YCO2_(Y("CO2")),
    YCO_(Y("CO")),
    YH2O_(Y("H2O")),

    burntProducts_
    (
        //const_cast<const volScalarField&> 
        const_cast<const volScalarField&> 
        (
            YCO_.mesh().lookupObject<volScalarField>("products")
        )
    ),

    Ytf_
    (
        //const_cast<const volScalarField&> 
        const_cast<const volScalarField&> 
        (
            YCO_.mesh().lookupObject<volScalarField>("Ytf")
        )
    )
  
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::diffusive
(
    const scalar Ytf,
    const scalar egr
) const
{

     diffusive_ = 
                    (1.0 - egr) * Ytf / fuel_.W() * fuel_  +  
                    (1.0 - egr) * (1.0 - Ytf)  / ox_.W() *  ox_ + 
                    egr / egr_.W() * egr_;
    
    return diffusive_;
}

template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::mixture
(
    const scalar Yfuel_,
    const scalar Yox_,
    const scalar Yegr_,
    const scalar YO2_,
    const scalar YN2_,
    const scalar YH2_,
    const scalar YNO_,
    const scalar YOH_,
    const scalar YO_,
    const scalar YH_,
    const scalar YCO2_,
    const scalar YCO_,
    const scalar YH2O_
    
) const
{
        
/*        
        Info << "Yfuel_  = " << Yfuel_ << endl;
        Info << "Yox_  = " << Yox_ << endl;
        Info << "Yegr_  = " << Yegr_ << endl;
        Info << "YO2_  = " << YO2_ << endl;
        Info << "YN2_  = " << YN2_ << endl;
        Info << "YH2_  = " << YH2_ << endl;
        Info << "YNO_  = " <<  YNO_ << endl;
        Info << "YOH_  = " << YOH_ << endl;
        Info << "YO_  = " << YO_ << endl;
        Info << "YH_  = " << YH_ << endl;
        Info << "YCO2_  = " << YCO2_ << endl;
        Info << "YCO_  = " << YCO_ << endl;
        Info << "YH2O_  = " << YH2O_ << endl;
*/
        mixture_ = Yfuel_/fuel_.W()*fuel_;
        mixture_ += Yox_/ox_.W()*ox_;
        mixture_ += Yegr_/egr_.W()*egr_;
        mixture_ += YO2_/O2_.W()*O2_;
        mixture_ += YN2_/N2_.W()*N2_;
        mixture_ += YH2_/H2_.W()*H2_;
        mixture_ += YNO_/NO_.W()*NO_;
        mixture_ += YOH_/OH_.W()*OH_;
        mixture_ += YO_/O_.W()*O_;
        mixture_ += YH_/H_.W()*H_;
        mixture_ += YCO2_/CO2_.W()*CO2_;
        mixture_ += YCO_/CO_.W()*CO_;
        mixture_ += YH2O_/H2O_.W()*H2O_;
        
        return mixture_;
 
}

template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::cellReactants
        (const label celli) const

        {
            
            
            if((Yfuel_[celli] + Yox_[celli] < SMALL)||(Yfuel_[celli]<SMALL))
            {
                return diffusive(Ytf_[celli], Yegr_[celli]);
            }
            else
            {
                
                return mixture
                (   
                    Yfuel_[celli],
                    Yox_[celli],
                    Yegr_[celli]*((Yfuel_[celli]+Yox_[celli])/(Yfuel_[celli]+Yox_[celli]+burntProducts_[celli])),
                    0, //YO2_[celli],
                    0, //YN2_[celli],
                    0, //YH2_[celli],
                    0, //YNO_[celli],
                    0, //YOH_[celli],
                    0, //YO_[celli],
                    0, //YH_[celli],
                    0, //YCO2_[celli],
                    0, //YCO_[celli],
                    0 //YH2O_[celli]
                );
            }
        }
        
template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::patchFaceReactants
        (
            const label patchi,
            const label facei
        ) const
        {
            if((Yfuel_.boundaryField()[patchi][facei]+ Yox_.boundaryField()[patchi][facei] <
            SMALL)||(Yfuel_.boundaryField()[patchi][facei]<SMALL))
            {
                return diffusive(Ytf_.boundaryField()[patchi][facei], Yegr_.boundaryField()[patchi][facei]) ;
            }
            else
            {

                return mixture
                (
                Yfuel_.boundaryField()[patchi][facei],
                Yox_.boundaryField()[patchi][facei],
                //Yegr_.boundaryField()[patchi][facei],
                Yegr_.boundaryField()[patchi][facei]*
                ((Yfuel_.boundaryField()[patchi][facei]+Yox_.boundaryField()[patchi][facei])/
                (Yfuel_.boundaryField()[patchi][facei]+Yox_.boundaryField()[patchi][facei]+burntProducts_.boundaryField()[patchi][facei])),
                0, //YO2_.boundaryField()[patchi][facei],
                0, //YN2_.boundaryField()[patchi][facei],
                0, //YH2_.boundaryField()[patchi][facei],
                0, //YNO_.boundaryField()[patchi][facei],
                0, //YOH_.boundaryField()[patchi][facei],
                0, //YO_.boundaryField()[patchi][facei],
                0, //YH_.boundaryField()[patchi][facei],
                0, //YCO2_.boundaryField()[patchi][facei],
                0, //YCO_.boundaryField()[patchi][facei],
                0 //YH2O_.boundaryField()[patchi][facei]
                );
            }
        
        }

template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::cellProducts
        (const label celli) const
        {
            
            if(YO2_[celli] + YN2_[celli]+YH2_[celli] + YNO_[celli]+YOH_[celli] +
               YO_[celli]+YH_[celli] + YCO2_[celli]+YCO_[celli] + YH2O_[celli]
                < SMALL)
            {
                return products_;
            }
            else
            {
                return mixture
                (
                    0, //Yfuel_[celli],
                    0, //Yox_[celli],
                    //0,
                    Yegr_[celli]*((burntProducts_[celli])/(Yfuel_[celli]+Yox_[celli]+burntProducts_[celli])),
                    YO2_[celli],
                    YN2_[celli],
                    YH2_[celli],
                    YNO_[celli],
                    YOH_[celli],
                    YO_[celli],
                    YH_[celli],
                    YCO2_[celli],
                    YCO_[celli],
                    YH2O_[celli]
                );
            }
        }

template<class ThermoType>
const ThermoType& EDMinhomogeneousMixture<ThermoType>::patchFaceProducts
        (
            const label patchi,
            const label facei
        ) const
        {
            if(YO2_.boundaryField()[patchi][facei] + YN2_.boundaryField()[patchi][facei]+
               YH2_.boundaryField()[patchi][facei] + YNO_.boundaryField()[patchi][facei]+
               YOH_.boundaryField()[patchi][facei] + YO_.boundaryField()[patchi][facei]+
               YH_.boundaryField()[patchi][facei] + YCO2_.boundaryField()[patchi][facei]+
               YCO_.boundaryField()[patchi][facei] + YH2O_.boundaryField()[patchi][facei]
                < SMALL)
            {
                return products_;
            }
            
            return mixture
            (
                0, //Yfuel_.boundaryField()[patchi][facei],
                0, //Yox_.boundaryField()[patchi][facei],
                //0,
                Yegr_.boundaryField()[patchi][facei]*
                ((burntProducts_.boundaryField()[patchi][facei])/
                (Yfuel_.boundaryField()[patchi][facei]+Yox_.boundaryField()[patchi][facei]+burntProducts_.boundaryField()[patchi][facei])),
                YO2_.boundaryField()[patchi][facei],
                YN2_.boundaryField()[patchi][facei],
                YH2_.boundaryField()[patchi][facei],
                YNO_.boundaryField()[patchi][facei],
                YOH_.boundaryField()[patchi][facei],
                YO_.boundaryField()[patchi][facei],
                YH_.boundaryField()[patchi][facei],
                YCO2_.boundaryField()[patchi][facei],
                YCO_.boundaryField()[patchi][facei],
                YH2O_.boundaryField()[patchi][facei]
                
            );
        }
template<class ThermoType>
void EDMinhomogeneousMixture<ThermoType>::read(const dictionary& thermoDict)
{
    stoicRatio_ =
        dimensionedScalar(thermoDict.lookup("stoichiometricAirFuelMassRatio"));

    fuel_ = ThermoType(thermoDict.lookup("fuel"));
    ox_ = ThermoType(thermoDict.lookup("ox"));
    egr_ = ThermoType(thermoDict.lookup("egr"));
    O2_ = ThermoType(thermoDict.lookup("O2"));
    N2_ = ThermoType(thermoDict.lookup("N2"));
    H2_ = ThermoType(thermoDict.lookup("H2"));
    NO_ = ThermoType(thermoDict.lookup("NO"));
    OH_ = ThermoType(thermoDict.lookup("OH"));
    O_ = ThermoType(thermoDict.lookup("O"));
    H_ = ThermoType(thermoDict.lookup("H"));
    CO2_ = ThermoType(thermoDict.lookup("CO2"));
    CO_ = ThermoType(thermoDict.lookup("CO"));
    H2O_ = ThermoType(thermoDict.lookup("H2O"));
    
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

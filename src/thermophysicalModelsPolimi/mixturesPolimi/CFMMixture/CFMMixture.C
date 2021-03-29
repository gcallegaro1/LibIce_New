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
    CFMMixture

Description

\*---------------------------------------------------------------------------*/

#include "CFMMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ThermoType>
const char* CFMMixture<ThermoType>::specieNames_[14] =
{"fuel","fuelP","O2","O2P","N2","CO","CO2","H2O","H2","NO","OH","O","H","N"};

template<class ThermoType>
const scalar CFMMixture<ThermoType>::cMin_ = 5e-3;


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
CFMMixture<ThermoType>::CFMMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh,
    const word& phaseName
)
:
    basicCombustionMixture(thermoDict, speciesTable(nSpecies_, specieNames_), mesh, phaseName),

    speciesDict_(thermoDict.subDict("thermodynamicProperties")),
    speciesData_(14),
    stoicRatio_(thermoDict.lookup("stoichiometricAirFuelMassRatio")),

    n_(readScalar(thermoDict.lookup("nFuel"))),
    m_(readScalar(thermoDict.lookup("mFuel"))),

    fuel_(speciesDict_.subDict("fuel")),
    fuelP_(speciesDict_.subDict("fuel")),
    O2_(speciesDict_.subDict("O2")),
    O2P_(speciesDict_.subDict("O2")),
    N2_(speciesDict_.subDict("N2")),
    CO_(speciesDict_.subDict("CO")),
    CO2_(speciesDict_.subDict("CO2")),
    H2O_(speciesDict_.subDict("H2O")),
    H2_(speciesDict_.subDict("H2")),
    NO_(speciesDict_.subDict("NO")),
    OH_(speciesDict_.subDict("OH")),
    O_(speciesDict_.subDict("O")),
    H_(speciesDict_.subDict("H")),
    N_(speciesDict_.subDict("H")),

    mixture_("mixture", fuel_),

    Yfuel_(Y("fuel")),
    YfuelP_(Y("fuelP")),
    Yo2_(Y("O2")),
    Yo2P_(Y("O2P")),
    Yn2_(Y("N2")),
    Yco_(Y("CO")),
    Yco2_(Y("CO2")),
    Yh2o_(Y("H2O")),
    Yh2_(Y("H2")),
    Yno_(Y("NO")),
    Yoh_(Y("OH")),
    Yo_(Y("O")),
    Yh_(Y("H")),
    Yn_(Y("N")),

    Ytf_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Ytf")
        )
    ),

    Yto2_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Yto2")
        )
    ),

    Ytno_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Ytno")
        )
    ),

    Ytco_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Ytco")
        )
    ),

    Ytco2_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Ytco2")
        )
    ),

    Yth2o_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Yth2o")
        )
    ),

    Yth2_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Yth2")
        )
    ),

    Ytn2_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("Ytn2")
        )
    ),

    c_
    (
        const_cast<const volScalarField&>
        (
            Yco_.mesh().lookupObject<volScalarField>("c")
        )
    )



{

    forAll(species_, i)
    {
        speciesData_.set
        (
            i,
            new ThermoType(speciesDict_.subDict(species_[i]))
        );
    }

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ThermoType>
const ThermoType& CFMMixture<ThermoType>::mixture
(

    const scalar Yfuel,
    const scalar YfuelP,
    const scalar Yo2,
    const scalar Yo2P,
    const scalar Yn2,
    const scalar Yco,
    const scalar Yco2,
    const scalar Yh2o,
    const scalar Yh2,
    const scalar Yno,
    const scalar Yoh,
    const scalar Yo,
    const scalar Yh,
    const scalar Yn

) const
{

    // Reactants

    mixture_ = Yfuel/fuel_.W()*fuel_;
    mixture_ += YfuelP/fuelP_.W()*fuelP_;
    mixture_ += Yo2/O2_.W()*O2_;
    mixture_ += Yo2P/O2P_.W()*O2P_;
    mixture_ += Yn2/N2_.W()*N2_;
    mixture_ += Yco/CO_.W()*CO_;
    mixture_ += Yco2/CO2_.W()*CO2_;
    mixture_ += Yh2o/H2O_.W()*H2O_;
    mixture_ += Yh2/H2_.W()*H2_;
    mixture_ += Yno/NO_.W()*NO_;
    mixture_ += Yoh/OH_.W()*OH_;
    mixture_ += Yh/H_.W()*H_;
    mixture_ += Yo/O_.W()*O_;
    mixture_ += Yn/N_.W()*O_;

    return mixture_;

}

template<class ThermoType>
const ThermoType& CFMMixture<ThermoType>::cellReactants
(
    const label celli
) const
{


    return mixture
    (
        Ytf_[celli],    //fuel,u
        0,
        Yto2_[celli],   //o2,u
        0,
        Ytn2_[celli],   //n2,u
        Ytco_[celli],   //co,u
        Ytco2_[celli],  //co2,u
        Yth2o_[celli],  //h2o,u
        Yth2_[celli],  //h2,u
        Ytno_[celli],  //no,u
        0,                          //oh,u       Yoh,
        0,                          //o,u        Yo,
        0,                           //h,u        Yh
        0
    );



}

template<class ThermoType>
const ThermoType& CFMMixture<ThermoType>::patchFaceReactants
(
    const label patchi,
    const label facei
) const
{

    return mixture
    (
        Ytf_.boundaryField()[patchi][facei],    //fuel,u
        0,
        Yto2_.boundaryField()[patchi][facei],   //o2,u
        0,
        Ytn2_.boundaryField()[patchi][facei],   //n2,u
        Ytco_.boundaryField()[patchi][facei],   //co,u
        Ytco2_.boundaryField()[patchi][facei],  //co2,u
        Yth2o_.boundaryField()[patchi][facei],  //h2o,u
        Yth2_.boundaryField()[patchi][facei],  //h2,u
        Ytno_.boundaryField()[patchi][facei],  //no,u
        0,                          //oh,u       Yoh,
        0,                          //o,u        Yo,
        0,                           //h,u        Yh
        0
    );

}

template<class ThermoType>
const ThermoType& CFMMixture<ThermoType>::cellProducts
(
    const label celli
) const
{

    if
    (
        c_[celli]< cMin_
    )
    {

		scalar c1 = n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());
		scalar c2 = m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());
		scalar c3 = (n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());

		ThermoType prod = c1*CO2_ ; //+ c2*H2O_ + c3*N2_;
		prod += c2*H2O_;
		prod += c3*N2_;

		/*
        mixture_ =  (n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())) * CO2_ +
                (m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())) * H2O_+
                ((n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())) *N2_;
		*/

        return prod;

    }
    else
    {

        scalar  YfuelPBMBM = YfuelP_[celli]/c_[celli];
        scalar  Yo2PBMBM   =Yo2P_[celli]/c_[celli];
        scalar  Yn2BMBM   =(Yn2_[celli] - (1.0 - c_[celli])*Ytn2_[celli])/c_[celli];
        scalar  Yco2BMBM  =(Yco2_[celli] - (1.0 - c_[celli])*Ytco2_[celli])/c_[celli];
        scalar  YcoBMBM   =(Yco_[celli] - (1.0 - c_[celli])*Ytco_[celli])/c_[celli];
        scalar  Yh2oBMBM  =(Yh2o_[celli] - (1.0 - c_[celli])*Yth2o_[celli])/c_[celli];
        scalar  Yh2BMBM   =(Yh2_[celli] - (1.0 - c_[celli])*Yth2_[celli])/c_[celli];
        scalar  YohBMBM   =Yoh_[celli]/c_[celli];
        scalar  YhBMBM    =Yh_[celli]/c_[celli];
        scalar  YoBMBM    =Yo_[celli]/c_[celli];
        scalar  YnoBMBM   =(Yno_[celli] - (1.0 - c_[celli])*Ytno_[celli])/c_[celli];
        scalar  YnBMBM   =0;

        return mixture
        (

            0,
            YfuelPBMBM,
            0,
            Yo2PBMBM,
            Yn2BMBM,
            YcoBMBM,
            Yco2BMBM,
            Yh2oBMBM,
            Yh2BMBM,
            YnoBMBM,
            YohBMBM,
            YoBMBM,
            YhBMBM,
            0.0

        );
    }

}

template<class ThermoType>
const ThermoType& CFMMixture<ThermoType>::patchFaceProducts
(
    const label patchi,
    const label facei
) const
{


    if
    (
        c_.boundaryField()[patchi][facei] < cMin_
    )
    {

//        Info << "C bmd < CMIN, " << c_.boundaryField()[patchi][facei] << ", n = " << n_ << ", m = " << m_ << endl;

/*
        ThermoType prod =  n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*CO2_+
                m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*H2O_+
                (n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*N2_;

        return prod;

        return
            n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*CO2_+
            m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*H2O_+
            (n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*N2_;
*/

		scalar c1 = n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());
		scalar c2 = m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());
		scalar c3 = (n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W());

		ThermoType prod = c1*CO2_ ; //+ c2*H2O_ + c3*N2_;
		prod += c2*H2O_;
		prod += c3*N2_;
		return prod;
    }
    else
    {

        scalar  YfuelPBMBM = YfuelP_.boundaryField()[patchi][facei]/c_.boundaryField()[patchi][facei];
        scalar  Yo2PBMBM   =Yo2P_.boundaryField()[patchi][facei]/c_.boundaryField()[patchi][facei];
        scalar  Yn2BMBM   =(Yn2_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Ytn2_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  Yco2BMBM  =(Yco2_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Ytco2_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  YcoBMBM   =(Yco_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Ytco_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  Yh2oBMBM  =(Yh2o_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Yth2o_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  Yh2BMBM   =(Yh2_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Yth2_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  YohBMBM   =Yoh_.boundaryField()[patchi][facei]/c_.boundaryField()[patchi][facei];
        scalar  YhBMBM    =Yh_.boundaryField()[patchi][facei]/c_.boundaryField()[patchi][facei];
        scalar  YoBMBM    =Yo_.boundaryField()[patchi][facei]/c_.boundaryField()[patchi][facei];
        scalar  YnoBMBM   =(Yno_.boundaryField()[patchi][facei] - (1.0 - c_.boundaryField()[patchi][facei])*Ytno_.boundaryField()[patchi][facei])/c_.boundaryField()[patchi][facei];
        scalar  YnBMBM   =0.0;

        return mixture
        (

            0,
            YfuelPBMBM,
            0,
            Yo2PBMBM,
            Yn2BMBM,
            YcoBMBM,
            Yco2BMBM,
            Yh2oBMBM,
            Yh2BMBM,
            YnoBMBM,
            YohBMBM,
            YoBMBM,
            YhBMBM,
            0.0

        );

    }


}

template<class ThermoType>
void CFMMixture<ThermoType>::read(const dictionary& thermoDict)
{
    stoicRatio_ =
        dimensionedScalar(thermoDict.lookup("stoichiometricAirFuelMassRatio"));

    n_=scalar(readScalar(speciesDict_.lookup("n"))),
    m_=scalar(readScalar(speciesDict_.lookup("m"))),

    fuel_ = ThermoType(thermoDict.subDict("fuel"));
    fuelP_ = ThermoType(thermoDict.subDict("fuelP"));
    O2_ = ThermoType(thermoDict.subDict("O2"));
    O2P_ = ThermoType(thermoDict.subDict("O2P"));
    N2_ = ThermoType(thermoDict.subDict("N2"));
    CO_ = ThermoType(thermoDict.subDict("CO"));
    CO2_ = ThermoType(thermoDict.subDict("CO2"));
    H2O_ = ThermoType(thermoDict.subDict("H2O"));
    H2_ = ThermoType(thermoDict.subDict("H2"));
    NO_ = ThermoType(thermoDict.subDict("NO"));
    OH_ = ThermoType(thermoDict.subDict("OH"));
    O_ = ThermoType(thermoDict.subDict("O"));
    H_ = ThermoType(thermoDict.subDict("H"));
    N_ = ThermoType(thermoDict.subDict("N"));

}

template<class ThermoType>
const ThermoType& Foam::CFMMixture<ThermoType>::getLocalThermo
(
    const label specieI
) const
{



    if (specieI == 0)
    {
        return fuel_;
    }
    else if (specieI == 1)
    {
        return fuelP_;
    }
    else if (specieI == 2)
    {
        return O2_;
    }
    else if (specieI == 3)
    {
        return O2P_;
    }
    else if (specieI == 4)
    {
        return N2_;
    }
    else if (specieI == 5)
    {
        return CO_;
    }
    else if (specieI == 6)
    {
        return CO2_;
    }
    else if (specieI == 7)
    {
        return H2O_;
    }
    else if (specieI == 8)
    {
        return H2_;
    }
    else if (specieI == 9)
    {
        return NO_;
    }
    else if (specieI == 10)
    {
        return OH_;
    }
    else if (specieI == 11)
    {
        return O_;
    }
    else if (specieI == 12)
    {
        return H_;
    }
    else if (specieI == 13)
    {
        return N_;
    }
    else
    {
        FatalErrorIn
        (
            "const ThermoType& Foam::homogeneousMixture<ThermoType>::"
            "getLocalThermo"
            "("
                "const label "
            ") const"
        )   << "Unknown specie index " << specieI << ". Valid indices are 0..1"
            << abort(FatalError);

        return fuel_;
    }
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

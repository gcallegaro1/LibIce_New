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

#include "basicMultiComponentMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ThermoType>
const char* ECFM3ZMixture<ThermoType>::specieNames_[13] =
{"fuel","fuelP","O2","O2P","N2","CO","CO2","H2O","H2","NO","OH","O","H"};

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
ECFM3ZMixture<ThermoType>::ECFM3ZMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh
)
:
    basicMultiComponentMixture(thermoDict, speciesTable(nSpecies_, specieNames_), mesh),

    speciesDict_(thermoDict.subDict("thermodynamicProperties")),

    stoicRatio_(thermoDict.lookup("stoichiometricAirFuelMassRatio")),

	n_(readScalar(speciesDict_.lookup("n"))),
    m_(readScalar(speciesDict_.lookup("m"))),


	fuel_(speciesDict_.lookup("fuel")),
	fuelP_(speciesDict_.lookup("fuelP")),
	O2_(speciesDict_.lookup("O2")),
	O2P_(speciesDict_.lookup("O2P")),
    N2_(speciesDict_.lookup("N2")),
    CO_(speciesDict_.lookup("CO")),
	CO2_(speciesDict_.lookup("CO2")),
	H2O_(speciesDict_.lookup("H2O")),
    H2_(speciesDict_.lookup("H2")),
	NO_(speciesDict_.lookup("NO")),
	OH_(speciesDict_.lookup("OH")),
	O_(speciesDict_.lookup("O")),
	H_(speciesDict_.lookup("H")),


	mixture_("mixture", fuel_),
	//products_(speciesDict_.lookup("products")),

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

	YfuelF_
	(
	    const_cast<const volScalarField&>
	    (
	        Yco_.mesh().lookupObject<volScalarField>("YfuelF")
	    )
	),

	Yo2A_
	(
	    const_cast<const volScalarField&>
	    (
	        Yco_.mesh().lookupObject<volScalarField>("Yo2A")
	    )
	),

	YAF_
	(
	    const_cast<const volScalarField&>
	    (
	        Yco_.mesh().lookupObject<volScalarField>("YAF")
	    )
	),

	c_
	(
	    const_cast<const volScalarField&>
	    (
	        Yco_.mesh().lookupObject<volScalarField>("c")
	    )
	)



{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ThermoType>
const ThermoType& ECFM3ZMixture<ThermoType>::mixture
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
	const scalar Yh

) const
{

        //Reagenti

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


        return mixture_;

}

template<class ThermoType>
const ThermoType& ECFM3ZMixture<ThermoType>::cellReactants
        (const label celli) const

        {

			scalar Co2A=Yo2A_[celli]/(Yto2_[celli]+SMALL);

			if
			(
				YAF_[celli]>0.95
				||
				c_[celli] > .999
			)


			//(Ytf_[celli]<SMALL || YAF_[celli]>0.95)
            {

				return mixture
				(

				    Ytf_[celli],	//fuel,u
					0,
					Yto2_[celli],	//o2,u
					0,
					Ytn2_[celli],   //n2,u
					Ytco_[celli],   //co,u
					Ytco2_[celli],  //co2,u
					Yth2o_[celli],  //h2o,u
					Yth2_[celli],  //h2,u
					Ytno_[celli],  //no,u
					0,							//oh,u		 Yoh,
					0,							//o,u		 Yo,
					0							//h,u		 Yh

				);

            }
            else
            {

				return mixture
				(

				    (Ytf_[celli]-YfuelF_[celli])/(scalar(1)-YAF_[celli]),	//fuel,u				 Yfuel,
					0,  						//fuel,b	 YfuelP,
					Yto2_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),	//o2,u					 Yo2,
					0,
					Ytn2_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),   //n2,u					 Yn2,
					Ytco_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),   //co,u					 Yco,
					Ytco2_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),  //co2,u 				 Yco2,
					Yth2o_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),  //h2o,u 				 Yh2o,
					Yth2_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),  //h2,u					 Yh2,
					Ytno_[celli]*(scalar(1)-Co2A)/(scalar(1)-YAF_[celli]),  //no,u					 Yno,
					0,							//oh,u		 Yoh,
					0,							//o,u		 Yo,
					0							//h,u		 Yh

				);

            }


        }

template<class ThermoType>
const ThermoType& ECFM3ZMixture<ThermoType>::patchFaceReactants
        (
            const label patchi,
            const label facei
        ) const
        {


		    scalar Co2A=Yo2A_.boundaryField()[patchi][facei]/(Yto2_.boundaryField()[patchi][facei]+SMALL);

			//if (c_.boundaryField()[patchi][facei]>(scalar(1)-SMALL))
			if
			(
				YAF_.boundaryField()[patchi][facei]>0.95
				||
				c_.boundaryField()[patchi][facei] > 0.999
			)
            {
				/*
				return
						0.21/ (0.21*O2_.W()+0.79*N2_.W()) * O2_  +
						0.79/ (0.21*O2_.W()+0.79*N2_.W()) * N2_ ;
				*/
				return mixture
				(

				    Ytf_.boundaryField()[patchi][facei],	//fuel,u
					0,
					Yto2_.boundaryField()[patchi][facei],	//o2,u
					0,
					Ytn2_.boundaryField()[patchi][facei],   //n2,u
					Ytco_.boundaryField()[patchi][facei],   //co,u
					Ytco2_.boundaryField()[patchi][facei],  //co2,u
					Yth2o_.boundaryField()[patchi][facei],  //h2o,u
					Yth2_.boundaryField()[patchi][facei],  //h2,u
					Ytno_.boundaryField()[patchi][facei],  //no,u
					0,							//oh,u		 Yoh,
					0,							//o,u		 Yo,
					0							//h,u		 Yh

				);
            }
            else
            {

				return mixture
				(


					    (Ytf_.boundaryField()[patchi][facei]-YfuelF_.boundaryField()[patchi][facei])/(scalar(1)-YAF_.boundaryField()[patchi][facei]),	//fuel,u				 Yfuel,
						0,  						//fuel,b	 YfuelP,
						Yto2_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),   //o2,u					 Yo2,
						0,
						Ytn2_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),   //n2,u					 Yn2,
						Ytco_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),   //co,u					 Yco,
						Ytco2_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),  //co2,u 				 Yco2,
						Yth2o_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),  //h2o,u 				 Yh2o,
						Yth2_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),  //h2,u					 Yh2,
						Ytno_.boundaryField()[patchi][facei]*(scalar(1)-Co2A)/(scalar(1)-YAF_.boundaryField()[patchi][facei]),  //no,u					 Yno,
						0,							//oh,u		 Yoh,
						0,							//o,u		 Yo,
						0							//h,u		 Yh

				);

        	}


        }

template<class ThermoType>
const ThermoType& ECFM3ZMixture<ThermoType>::cellProducts
        (const label celli) const
        {

			scalar c= c_[celli];

			scalar Co2A=Yo2A_[celli]/(Yto2_[celli]+SMALL);


			if
			(

				(c_[celli]< cMin_ || YAF_[celli]>0.95)

			)
            {
				return
					n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*CO2_+
					m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*H2O_+
					(n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*N2_;

            }

			else
            {



			//scalar Co2A=Yo2A_[celli]/max(SMALL,Yto2_[celli]);

			scalar YfuelM  = max(0.0,Yfuel_[celli]-(scalar(1)-c)*YfuelF_[celli]);
			scalar YfuelPM =max(0.0,YfuelP_[celli]-c*YfuelF_[celli]);
			scalar Yo2M    =max(0.0,Yo2_[celli]-(scalar(1)-c)*Yo2A_[celli]);
			scalar Yo2PM    =max(0.0,Yo2P_[celli]-c*Yo2A_[celli]);

			/*
			scalar YfuelM  = Yfuel_[celli]-(scalar(1)-c)*YfuelF_[celli];
			scalar YfuelPM =YfuelP_[celli]-c*YfuelF_[celli];
			scalar Yo2M    =Yo2_[celli]-(scalar(1)-c)*Yo2A_[celli];
			scalar Yo2PM    =Yo2P_[celli]-c*Yo2A_[celli];
			*/
			scalar Yn2M    =Yn2_[celli]-Co2A*Ytn2_[celli];
			scalar Yco2M   =Yco2_[celli]-Co2A*Ytco2_[celli];
			scalar YcoM    =Yco_[celli]-Co2A*Ytco_[celli];
			scalar Yh2oM   =Yh2o_[celli]-Co2A*Yth2o_[celli];
			scalar Yh2M    =Yh2_[celli]-Co2A*Yth2_[celli];

			scalar YohM =Yoh_[celli];
			scalar YhM =Yh_[celli];
			scalar YoM =Yo_[celli];
			scalar YnoM    =Yno_[celli]-Co2A*Ytno_[celli];
			/*
			scalar YtfM =Ytf_[celli]-YfuelF_[celli];
			scalar Yto2M =Yto2_[celli]-Co2A*Yto2_[celli];
			*/
			scalar YtfM =max(Ytf_[celli]-YfuelF_[celli],0.0);
			scalar Yto2M =max(Yto2_[celli]-Co2A*Yto2_[celli],0.0);

			scalar Ytn2M =Ytn2_[celli]-Co2A*Ytn2_[celli];
			scalar YtnoM =Ytno_[celli]-Co2A*Ytno_[celli];
			scalar Ytco2M =Ytco2_[celli]-Co2A*Ytco2_[celli];
			scalar YtcoM =Ytco_[celli]-Co2A*Ytco_[celli];
			scalar Yth2oM =Yth2o_[celli]-Co2A*Yth2o_[celli];
			scalar Yth2M =Yth2_[celli]-Co2A*Yth2_[celli];


			scalar YfuelMM = YfuelM/(scalar(1)-YAF_[celli]);
			scalar YfuelPMM =YfuelPM/(scalar(1)-YAF_[celli]);
			scalar Yo2MM =Yo2M/(scalar(1)-YAF_[celli]);
			scalar Yo2PMM =Yo2PM/(scalar(1)-YAF_[celli]);
			scalar Yn2MM =Yn2M/(scalar(1)-YAF_[celli]);
			scalar Yco2MM =Yco2M/(scalar(1)-YAF_[celli]);
			scalar YcoMM =YcoM/(scalar(1)-YAF_[celli]);
			scalar Yh2oMM =Yh2oM/(scalar(1)-YAF_[celli]);
			scalar Yh2MM =Yh2M/(scalar(1)-YAF_[celli]);
			scalar YohMM =YohM/(scalar(1)-YAF_[celli]);
			scalar YhMM =YhM/(scalar(1)-YAF_[celli]);
			scalar YoMM =YoM/(scalar(1)-YAF_[celli]);
			scalar YnoMM =YnoM/(scalar(1)-YAF_[celli]);


			scalar YtfMM =YtfM/(scalar(1)-YAF_[celli]);
			scalar Yto2MM =Yto2M/(scalar(1)-YAF_[celli]);
			scalar Ytn2MM =Ytn2M/(scalar(1)-YAF_[celli]);
			scalar YtnoMM =YtnoM/(scalar(1)-YAF_[celli]);
			scalar Ytco2MM =Ytco2M/(scalar(1)-YAF_[celli]);
			scalar YtcoMM =YtcoM/(scalar(1)-YAF_[celli]);
			scalar Yth2oMM =Yth2oM/(scalar(1)-YAF_[celli]);
			scalar Yth2MM =Yth2M/(scalar(1)-YAF_[celli]);

			scalar YfuelUMUM=YtfMM;
			scalar Yo2UMUM =Yto2MM ;
			scalar Yn2UMUM =Ytn2MM ;
			scalar Yco2UMUM=Ytco2MM;
			scalar YcoUMUM =YtcoMM ;
			scalar Yh2oUMUM=Yth2oMM;
			scalar Yh2UMUM =Yth2MM ;
			scalar YnoUMUM =YtnoMM ;

			scalar  YfuelPBMBM=YfuelPMM/c;
			scalar  Yo2PBMBM   =Yo2PMM/c;
			scalar  Yn2BMBM   =(Yn2MM-(scalar(1)-c)*Yn2UMUM)/c;
			scalar  Yco2BMBM  =(Yco2MM-(scalar(1)-c)*Yco2UMUM)/c;
			scalar  YcoBMBM   =(YcoMM-(scalar(1)-c)*YcoUMUM)/c;
			scalar  Yh2oBMBM  =(Yh2oMM-(scalar(1)-c)*Yh2oUMUM)/c;
			scalar  Yh2BMBM   =(Yh2MM-(scalar(1)-c)*Yh2UMUM)/c;
			scalar  YohBMBM   =YohMM/c;
			scalar  YhBMBM    =YhMM/c;
			scalar  YoBMBM    =YoMM/c;
			scalar  YnoBMBM   =(YnoMM-(scalar(1)-c)*YnoUMUM)/c;

/*
            if(Yn2BMBM < 0.71)
            {
Info << "  YfuelPBMBM = "   << YfuelPBMBM  << endl;
Info << "  Yo2PBMBM = "     << Yo2PBMBM    << endl;
Info << "  Yn2BMBM = "      << Yn2BMBM     << endl;
Info << "  Yco2BMBM = "     << Yco2BMBM    << endl;
Info << "  YcoBMBM = "      << YcoBMBM     << endl;
Info << "  Yh2oBMBM = "     << Yh2oBMBM    << endl;
Info << "  Yh2BMBM = "      << Yh2BMBM     << endl;
Info << "  YohBMBM = "      << YohBMBM     << endl;
Info << "  YhBMBM = "       << YhBMBM      << endl;
Info << "  YoBMBM = "       << YoBMBM      << endl;
Info << "  YnoBMBM = "      << YnoBMBM     << endl;
            }
*/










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
 	 	 	 	 	 	 YhBMBM

    				);


			}

			//Info<<"cellProducts OUT"<<endl;

        }

template<class ThermoType>
const ThermoType& ECFM3ZMixture<ThermoType>::patchFaceProducts
        (
            const label patchi,
            const label facei
        ) const
        {

/*
				return
					n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*CO2_+
					m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*H2O_+
					(n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*N2_;
*/

			scalar c= c_.boundaryField()[patchi][facei];

			if
			(

			    (c_.boundaryField()[patchi][facei]< cMin_ || YAF_.boundaryField()[patchi][facei]>0.95)

			)
            {

				return
					n_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*CO2_+
					m_/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*H2O_+
					(n_+m_/2.0)*3.76/(n_*CO2_.W()+m_*H2O_.W()+(n_+m_/2.0)*3.76*N2_.W())*N2_;

            }

			else
            {




			scalar Co2A=Yo2A_.boundaryField()[patchi][facei]/Yto2_.boundaryField()[patchi][facei];


			scalar YfuelM  = max(0.0,Yfuel_.boundaryField()[patchi][facei]-(scalar(1)-c)*YfuelF_.boundaryField()[patchi][facei]);
			scalar YfuelPM =max(0.0,YfuelP_.boundaryField()[patchi][facei]-c*YfuelF_.boundaryField()[patchi][facei]);
			scalar Yo2M    =max(0.0,Yo2_.boundaryField()[patchi][facei]-(scalar(1)-c)*Yo2A_.boundaryField()[patchi][facei]);
			scalar Yo2PM    =max(0.0,Yo2P_.boundaryField()[patchi][facei]-c*Yo2A_.boundaryField()[patchi][facei]);


			/*
			scalar YfuelM  =Yfuel_.boundaryField()[patchi][facei]-(scalar(1)-c)*YfuelF_.boundaryField()[patchi][facei];
			scalar YfuelPM =YfuelP_.boundaryField()[patchi][facei]-c*YfuelF_.boundaryField()[patchi][facei];
			scalar Yo2M    =Yo2_.boundaryField()[patchi][facei]-(scalar(1)-c)*Yo2A_.boundaryField()[patchi][facei];
			scalar Yo2PM   =Yo2P_.boundaryField()[patchi][facei]-c*Yo2A_.boundaryField()[patchi][facei];
			*/
			scalar Yn2M    =Yn2_.boundaryField()[patchi][facei]-Co2A*Ytn2_.boundaryField()[patchi][facei];
			scalar Yco2M   =Yco2_.boundaryField()[patchi][facei]-Co2A*Ytco2_.boundaryField()[patchi][facei];
			scalar YcoM    =Yco_.boundaryField()[patchi][facei]-Co2A*Ytco_.boundaryField()[patchi][facei];
			scalar Yh2oM   =Yh2o_.boundaryField()[patchi][facei]-Co2A*Yth2o_.boundaryField()[patchi][facei];
			scalar Yh2M    =Yh2_.boundaryField()[patchi][facei]-Co2A*Yth2_.boundaryField()[patchi][facei];

			scalar YohM =Yoh_.boundaryField()[patchi][facei];
			scalar YhM =Yh_.boundaryField()[patchi][facei];
			scalar YoM =Yo_.boundaryField()[patchi][facei];
			scalar YnoM    =Yno_.boundaryField()[patchi][facei]-Co2A*Ytno_.boundaryField()[patchi][facei];

			scalar YtfM =max(Ytf_.boundaryField()[patchi][facei]-YfuelF_.boundaryField()[patchi][facei],0.0);
			scalar Yto2M =max(Yto2_.boundaryField()[patchi][facei]-Co2A*Yto2_.boundaryField()[patchi][facei],0.0);

			/*
			scalar YtfM =Ytf_.boundaryField()[patchi][facei]-YfuelF_.boundaryField()[patchi][facei];
			scalar Yto2M =Yto2_.boundaryField()[patchi][facei]-Co2A*Yto2_.boundaryField()[patchi][facei];
			*/
			scalar Ytn2M =Ytn2_.boundaryField()[patchi][facei]-Co2A*Ytn2_.boundaryField()[patchi][facei];
			scalar YtnoM =Ytno_.boundaryField()[patchi][facei]-Co2A*Ytno_.boundaryField()[patchi][facei];
			scalar Ytco2M =Ytco2_.boundaryField()[patchi][facei]-Co2A*Ytco2_.boundaryField()[patchi][facei];
			scalar YtcoM =Ytco_.boundaryField()[patchi][facei]-Co2A*Ytco_.boundaryField()[patchi][facei];
			scalar Yth2oM =Yth2o_.boundaryField()[patchi][facei]-Co2A*Yth2o_.boundaryField()[patchi][facei];
			scalar Yth2M =Yth2_.boundaryField()[patchi][facei]-Co2A*Yth2_.boundaryField()[patchi][facei];


			scalar YfuelMM = YfuelM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YfuelPMM =YfuelPM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);

			scalar Yo2MM =Yo2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yo2PMM =Yo2PM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yn2MM =Yn2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yco2MM =Yco2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YcoMM =YcoM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yh2oMM =Yh2oM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yh2MM =Yh2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);

			scalar YohMM =YohM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YhMM =YhM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YoMM =YoM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YnoMM =YnoM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);



			scalar YtfMM =YtfM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yto2MM =Yto2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Ytn2MM =Ytn2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YtnoMM =YtnoM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Ytco2MM =Ytco2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar YtcoMM =YtcoM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yth2oMM =Yth2oM/(scalar(1)-YAF_.boundaryField()[patchi][facei]);
			scalar Yth2MM =Yth2M/(scalar(1)-YAF_.boundaryField()[patchi][facei]);



			scalar YfuelUMUM=YtfMM;
			scalar Yo2UMUM =Yto2MM ;
			scalar Yn2UMUM =Ytn2MM ;
			scalar Yco2UMUM=Ytco2MM;
			scalar YcoUMUM =YtcoMM ;
			scalar Yh2oUMUM=Yth2oMM;
			scalar Yh2UMUM =Yth2MM ;
			scalar YnoUMUM =YtnoMM ;

			scalar  YfuelPBMBM=YfuelPMM/c;
			scalar  Yo2PBMBM   =Yo2PMM/c;
			scalar  Yn2BMBM   =(Yn2MM-(scalar(1)-c)*Yn2UMUM)/c;
			scalar  Yco2BMBM  =(Yco2MM-(scalar(1)-c)*Yco2UMUM)/c;
			scalar  YcoBMBM   =(YcoMM-(scalar(1)-c)*YcoUMUM)/c;
			scalar  Yh2oBMBM  =(Yh2oMM-(scalar(1)-c)*Yh2oUMUM)/c;
			scalar  Yh2BMBM   =(Yh2MM-(scalar(1)-c)*Yh2UMUM)/c;
			scalar  YohBMBM   =YohMM/c;
			scalar  YhBMBM    =YhMM/c;
			scalar  YoBMBM    =YoMM/c;
			scalar  YnoBMBM   =(YnoMM-(scalar(1)-c)*YnoUMUM)/c;





				return mixture
					(
					/*
				    	0,
						YfuelPBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+YfuelF_.boundaryField()[patchi][facei],
				    	Yo2BMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Yo2A_.boundaryField()[patchi][facei],
				    	Yn2BMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Ytn2_.boundaryField()[patchi][facei],
				    	YcoBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Ytco_.boundaryField()[patchi][facei],
				    	Yco2BMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Ytco2_.boundaryField()[patchi][facei],
				    	Yh2oBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Yth2o_.boundaryField()[patchi][facei],
				    	Yh2BMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Yth2_.boundaryField()[patchi][facei],
				    	YnoBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])+Co2A*Ytno_.boundaryField()[patchi][facei],
						YohBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei]),
				    	YoBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei]),
				    	YhBMBM*(scalar(1)-YAF_.boundaryField()[patchi][facei])
				    */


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
					        YhBMBM





					);

			}

			//Info<<"patchFaceProducts OUT"<<endl;


        }
template<class ThermoType>
void ECFM3ZMixture<ThermoType>::read(const dictionary& thermoDict)
{
    stoicRatio_ =
        dimensionedScalar(thermoDict.lookup("stoichiometricAirFuelMassRatio"));

	n_=scalar(readScalar(speciesDict_.lookup("n"))),
    m_=scalar(readScalar(speciesDict_.lookup("m"))),

	fuel_ = ThermoType(thermoDict.lookup("fuel"));
	fuelP_ = ThermoType(thermoDict.lookup("fuelP"));
    O2_ = ThermoType(thermoDict.lookup("O2"));
	O2P_ = ThermoType(thermoDict.lookup("O2P"));
    N2_ = ThermoType(thermoDict.lookup("N2"));
	CO_ = ThermoType(thermoDict.lookup("CO"));
    CO2_ = ThermoType(thermoDict.lookup("CO2"));
    H2O_ = ThermoType(thermoDict.lookup("H2O"));
	H2_ = ThermoType(thermoDict.lookup("H2"));
	NO_ = ThermoType(thermoDict.lookup("NO"));
    OH_ = ThermoType(thermoDict.lookup("OH"));
    O_ = ThermoType(thermoDict.lookup("O"));
    H_ = ThermoType(thermoDict.lookup("H"));




}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

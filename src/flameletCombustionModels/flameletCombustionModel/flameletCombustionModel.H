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

Class
    Foam::flameletCombustionModel

Description

SourceFiles
    flameletCombustionModelI.H
    flameletCombustionModel.C

\*---------------------------------------------------------------------------*/

#ifndef flameletCombustionModel_H
#define flameletCombustionModel_H

#include "runTimeSelectionTables.H"
#include "volFieldsFwd.H"
#include "regionModel.H"
#include "psiReactionThermo.H"
#include "thermoPhysicsTypes.H"
#include "multiComponentMixture.H"

#include "flameletCombustionLibrary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes
class fvMesh;
class Time;
class scalarDissipationRate;
//class flameletInteractionModel;


namespace regionModels
{
namespace flameletCombustionModels
{

/*---------------------------------------------------------------------------*\
                      Class flameletCombustionModel Declaration
\*---------------------------------------------------------------------------*/

class flameletCombustionModel
:
    public regionModel
{
private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        flameletCombustionModel(const flameletCombustionModel&);

        //- Disallow default bitwise assignment
        void operator=(const flameletCombustionModel&);


protected:

    // Protected Data
        const scalar& pAv_;
        const scalar& dpdtAv_;
        const label flameletIndex_;

        const autoPtr<scalarDissipationRate>& sdr_;
        const autoPtr<flameletCombustionLibrary>& fcl_;

public:

    //- Runtime type information
    TypeName("flameletCombustionModel");

    // Declare runtime constructor selection table

         declareRunTimeSelectionTable
         (
             autoPtr,
             flameletCombustionModel,
             mesh,
             (
                const word& modelType,
                const fvMesh& mesh,
                const scalar& pAv,
                const scalar& dpdtAv,
                const label& flameletIndex,
                const autoPtr<scalarDissipationRate>& sdr,
                const autoPtr<flameletCombustionLibrary>& fcl
             ),
             (modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl)
         );

         declareRunTimeSelectionTable
         (
             autoPtr,
             flameletCombustionModel,
             dictionary,
             (
                const word& modelType,
                const fvMesh& mesh,
                const scalar& pAv,
                const scalar& dpdtAv,
                const label& flameletIndex,
                const autoPtr<scalarDissipationRate>& sdr,
                const autoPtr<flameletCombustionLibrary>& fcl,
                const dictionary& dict
             ),
             (modelType, mesh, pAv, dpdtAv, flameletIndex, sdr, fcl, dict)
         );


    // Constructors


        //- Construct from type name and mesh
        flameletCombustionModel
        (
            const word& modelType,
            const fvMesh& mesh,
            const scalar& pAv,
            const scalar& dpdtAv,
            const label& flameletIndex,
            const autoPtr<scalarDissipationRate>& sdr,
            const autoPtr<flameletCombustionLibrary>& fcl
        );

        //- Construct from type name and mesh and dictionary
        flameletCombustionModel
        (
            const word& modelType,
            const fvMesh& mesh,
            const scalar& pAv,
            const scalar& dpdtAv,
            const label& flameletIndex,
            const autoPtr<scalarDissipationRate>& sdr,
            const autoPtr<flameletCombustionLibrary>& fcl,
            const dictionary& dict
        );

        //- Return clone
        autoPtr<flameletCombustionModel> clone() const
        {
            notImplemented("autoPtr<flameletCombustionModel> clone() const");
            return autoPtr<flameletCombustionModel>(NULL);
        }

    // Selectors

        //- Return a reference to the selected flamelet model
        static autoPtr<flameletCombustionModel> New
        (
            const fvMesh& mesh,
            const scalar& pAv,
            const scalar& dpdtAv,
            const label& flameletIndex,
            const autoPtr<scalarDissipationRate>& sdr,
            const autoPtr<flameletCombustionLibrary>& fcl
        );

        //- Return a reference to a named selected flamelet model
        static autoPtr<flameletCombustionModel> New
        (
            const fvMesh& mesh,
            const scalar& dpdtAv,
            const scalar& pAv,
            const label& flameletIndex,
            const autoPtr<scalarDissipationRate>& sdr,
            const autoPtr<flameletCombustionLibrary>& fcl,
            const dictionary& dict
        );


        //- Return pointer to new flamelet created on freestore from Istream
        class iNew
        {
            const fvMesh& mesh_;
            const scalar& pAv_;
            const scalar& dpdtAv_;
            const label& flameletIndex_;
            const autoPtr<scalarDissipationRate>& sdr_;
            const autoPtr<flameletCombustionLibrary>& fcl_;

        public:

            iNew
            (
                const fvMesh& mesh,
                const scalar& pAv,
                const scalar& dpdtAv,
                const label& flameletIndex,
                const autoPtr<scalarDissipationRate>& sdr,
                const autoPtr<flameletCombustionLibrary>& fcl
            )
            :
                mesh_(mesh),
                pAv_(pAv),
                dpdtAv_(dpdtAv),
                flameletIndex_(flameletIndex),
                sdr_(sdr),
                fcl_(fcl)
            {}

            autoPtr<flameletCombustionModel> operator()(Istream& is) const
            {
                keyType key(is);
                dictionary dict(is);

                return autoPtr<flameletCombustionModel>
                (
                    flameletCombustionModel::New(mesh_, pAv_, dpdtAv_, flameletIndex_, sdr_, fcl_, dict)
                );
            }
        };


    //- Destructor
    virtual ~flameletCombustionModel();


    // Member Functions

        // Access

            // Fields

                inline label index()
                {
                    return flameletIndex_;
                }


                //
                const scalar& pAv()
                {
                    return pAv_;
                }

                const scalar& dpdtAv()
                {
                    return dpdtAv_;
                }

                const autoPtr<scalarDissipationRate>& sdr()
                {
                    return sdr_;
                }

                const autoPtr<flameletCombustionLibrary>& fcl()
                {
                    return fcl_;
                }

                virtual inline const psiReactionThermo& thermo() const = 0;
                virtual inline psiReactionThermo& thermo() = 0;
                virtual inline const Switch& cloning() const = 0;

            //
                virtual void updateMixingFieldDistribution(const scalar& Chi, const scalar& maxZ) = 0;

            //
                virtual const PtrList<volScalarField>& Y() const = 0;

            //
                virtual PtrList<volScalarField>& Y() = 0;

            //
                virtual const PtrList<volScalarField>& RR() const = 0;

            //
                virtual const volScalarField& Sh() const = 0;

            //
                virtual const volScalarField& flameletSh() const = 0;

            //
                virtual const PtrList<volScalarField>& flameletRR() const = 0;

            //
                virtual volScalarField& virtualFuelZ() = 0;
                virtual const volScalarField& virtualFuelZ() const = 0;

            //
                virtual volScalarField& virtualO2Z() = 0;
                virtual const volScalarField& virtualO2Z() const = 0;

            //
                virtual volScalarField& virtualCO2Z() = 0;
                virtual const volScalarField& virtualCO2Z() const = 0;

            //
                virtual volScalarField& virtualCOZ() = 0;
                virtual const volScalarField& virtualCOZ() const = 0;

            //
                virtual volScalarField& virtualH2OZ() = 0;
                virtual const volScalarField& virtualH2OZ() const = 0;

            //
                virtual volScalarField& virtualN2Z() = 0;
                virtual const volScalarField& virtualN2Z() const = 0;

            //
                virtual volScalarField& virtualH2Z() = 0;
                virtual const volScalarField& virtualH2Z() const = 0;

            //
                virtual const PtrList<gasHThermoPhysics>& gasProperties() const = 0;

                

                // new access

                virtual label fuelIndexCFD() const = 0;
                virtual label co2IndexCFD() const = 0;
                virtual label h2oIndexCFD() const = 0;
                virtual label o2IndexCFD() const = 0;
                virtual label n2IndexCFD() const = 0;
                virtual label coIndexCFD() const = 0;
                virtual label h2IndexCFD() const = 0;

                virtual label fuelIndex() const = 0;
                virtual label co2Index() const = 0;
                virtual label h2oIndex() const = 0;
                virtual label o2Index() const = 0;
                virtual label n2Index() const = 0;
                virtual label coIndex() const = 0;
                virtual label h2Index() const = 0;

                virtual const labelList& outputSpeciesIndexes() const = 0;
                virtual const labelList& RRSpeciesIndexes() const = 0;

                virtual const bool& computedVirtualSpeciesDistribution() const = 0;
                virtual bool& computedVirtualSpeciesDistribution() = 0;

                virtual Switch includeFuelEvaporationOnRR() const = 0;
                virtual Switch useApproximatedPow() const = 0;

                virtual Switch deltaPDF() const = 0;

                virtual scalar maxAlpha() const = 0;
                virtual scalar maxBeta() const = 0;
                virtual scalar minSegZ() const = 0;

                virtual scalar errMaxBetaPDF() const = 0;

                virtual Switch integrateSootInBetaPDF() const = 0;
                virtual Switch writeBetaPDFStats() const = 0;
                virtual Switch useInterpolationForBetaPDFIntegration() const = 0;
                virtual Switch correctMeshError() const = 0;

                virtual label nInterpolationLevels() const = 0;
                virtual scalar epsilonPdfInterp() const = 0;

                virtual label NPdfInterp() const = 0;
                virtual label MPdfInterp() const = 0;

                virtual scalar maxMeshError() const = 0;

                virtual const scalarField& nInterp() const = 0;
                virtual const scalarField& deltaInterp() const = 0;

                virtual const scalarField& zArrayInterp() const = 0;
                virtual const scalarField& deltaZArrayInterp() const = 0;

                // parallel vectors

                virtual label globalMeshSize() const = 0;
                virtual const PtrList<scalarField>& Ypar() const = 0;

                virtual const scalarField& Zpar() const = 0;
                virtual const scalarField& volPar() const = 0;
                virtual const scalarField& rhoPar() const = 0;

                virtual const scalarField& sootPar() const = 0;
                virtual const scalarField& nsootPar() const = 0;
                virtual const scalarField& fvPar() const = 0;

                virtual const PtrList<scalarField>& YOutputPar() const = 0;

                virtual const scalarField& virtualFuelZPar() const = 0;
                virtual const scalarField& virtualCO2ZPar() const = 0;
                virtual const scalarField& virtualCOZPar() const = 0;
                virtual const scalarField& virtualH2OZPar() const = 0;
                virtual const scalarField& virtualO2ZPar() const = 0;
                virtual const scalarField& virtualN2ZPar() const = 0;
                virtual const scalarField& virtualH2ZPar() const = 0;

                virtual const scalarField& RRNOPar() const = 0;
                virtual const scalarField& RRNO2Par() const = 0;
                virtual const scalarField& RRN2OPar() const = 0;

                // vectors for interpolation

                virtual const SortableList<scalar>& Zsort() const = 0;

                virtual const scalarField& zInterp() const = 0;
                virtual const scalarField& virtualFuelZInterp() const = 0;
                virtual const scalarField& virtualCO2ZInterp() const = 0;
                virtual const scalarField& virtualCOZInterp() const = 0;
                virtual const scalarField& virtualH2OZInterp() const = 0;
                virtual const scalarField& virtualO2ZInterp() const = 0;
                virtual const scalarField& virtualN2ZInterp() const = 0;
                virtual const scalarField& virtualH2ZInterp() const = 0;


                virtual const PtrList<scalarField>& YOutputInterp() const = 0;
                virtual const PtrList<scalarField>& YInterp() const = 0;
                virtual const scalarField& RRNOInterp() const = 0;
                virtual const scalarField& RRNO2Interp() const = 0;
                virtual const scalarField& RRN2OInterp() const = 0;

                virtual const scalarField& sootInterp() const = 0;
                virtual const scalarField& nsootInterp() const = 0;
                virtual const scalarField& fvInterp() const = 0;

                // vectors for beta-pdf integration using interpolation

                virtual const scalarField& virtualFuelZForPDF() const = 0;
                virtual const scalarField& virtualCO2ZForPDF() const = 0;
                virtual const scalarField& virtualCOZForPDF() const = 0;
                virtual const scalarField& virtualH2OZForPDF() const = 0;
                virtual const scalarField& virtualO2ZForPDF() const = 0;
                virtual const scalarField& virtualN2ZForPDF() const = 0;
                virtual const scalarField& virtualH2ZForPDF() const = 0;

                virtual const PtrList<scalarField>& YOutputForPDF() const = 0;
                virtual const PtrList<scalarField>& YForPDF() const = 0;

                virtual const scalarField&  RRNOForPDF() const = 0;
                virtual const scalarField&  RRNO2ForPDF() const = 0;
                virtual const scalarField&  RRN2OForPDF() const = 0;

                virtual const scalarField&  sootForPDF() const = 0;
                virtual const scalarField&  nsootForPDF() const = 0;
                virtual const scalarField&  fvForPDF() const = 0;

                virtual scalar segZ2Min() const = 0;
                virtual scalar segZ2Max() const = 0;
                virtual scalar maxAlphaBetaValue() const = 0;

                virtual Switch coarseFuelInterpolation() const = 0;

                virtual scalar coeffZStoichForVirtualSpecies() const = 0;
                virtual Switch useCpCvRatioInVirtualSpecies() const = 0;


        // Evolution

                virtual bool isActive(const volScalarField& Z) const = 0;

                virtual void evolveRegion() = 0;

                virtual void evolveRegionSteadyState() = 0;

                virtual void updateTemperatureField() = 0;

                virtual void initialize
                (
                    const scalarField& speciesInAir,
                    const label& fuelIndex,
                    const scalar& Tair,
                    const scalar& Tfuel,
                    const scalar& fuelHv
                ) = 0;

                virtual  void initializeMultiFuel
                (
                    const scalarField& speciesInAir,
                    const labelList& fuelIndexes,
                    const scalarField& fuelMassFractions,
                    const scalar& Tair,
                    const scalar& Tfuel,
                    const scalar& fuelHv
                ) = 0;


                virtual void updateChemicalComposition
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Y,
                    const volScalarField& XSt,
                    volScalarField& soot,
                    volScalarField& nsoot,
                    volScalarField& fv
                ) = 0;

                virtual void updateChemicalCompositionParallel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Y,
                    const volScalarField& XSt,
                    volScalarField& soot,
                    volScalarField& nsoot,
                    volScalarField& fv
                ) = 0;


                virtual void updateChemicalCompositionVirtualFuel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Y,
                    PtrList<volScalarField>& Youtput,
                    const volScalarField& XSt,
                    volScalarField& soot,
                    volScalarField& nsoot,
                    volScalarField& fv,
                    const wordList& speciesToIntegrate,
                    const word& fuelName,
                    const scalar& cFuel,
                    const scalar& hFuel,
                    const scalar& oFuel,
                    const scalar& nFuel,
                    const scalar& stoichiometricMixtureFraction
                ) = 0;

                virtual void updateChemicalCompositionParallelVirtualFuel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Y,
                    PtrList<volScalarField>& Youtput,
                    const volScalarField& XSt,
                    volScalarField& soot,
                    volScalarField& nsoot,
                    volScalarField& fv,
                    const wordList& speciesToIntegrate,
                    const word& fuelName,
                    const scalar& cFuel,
                    const scalar& hFuel,
                    const scalar& oFuel,
                    const scalar& nFuel,
                    const scalar& stoichiometricMixtureFraction
                ) = 0;


                /*
                virtual void MZUpdateChemicalCompositionVirtualFuel
                (
                    const scalarField& Z,
                    const scalarField& Z2,
                    const scalarField& alpha,
                    const scalarField& beta,
                    label nActiveCells,
                    PtrList<scalarField>& YCFD,
                    PtrList<scalarField>& Youtput,
                    const volScalarField& XSt,
                    scalarField& sootCFD,
                    scalarField& nsoot,
                    scalarField& fv,
                    const wordList& speciesToIntegrate,
                    const word& fuelName,
                    const scalar& cFuel,
                    const scalar& hFuel,
                    const scalar& oFuel,
                    const scalar& nFuel,
                    const scalar& stoichiometricMixtureFraction
                ) = 0;
                */

                /*
                virtual void MZUpdateChemicalCompositionParallelVirtualFuel
                (
                    const scalarField& Z,
                    const scalarField& Z2,
                    const scalarField& alpha,
                    const scalarField& beta,
                    label nActiveCells,
                    PtrList<scalarField>& YCFD,
                    PtrList<scalarField>& Youtput,
                    const volScalarField& XSt,
                    scalarField& sootCFD,
                    scalarField& nsoot,
                    scalarField& fv,
                    const wordList& speciesToIntegrate,
                    const word& fuelName,
                    const scalar& cFuel,
                    const scalar& hFuel,
                    const scalar& oFuel,
                    const scalar& nFuel,
                    const scalar& stoichiometricMixtureFraction
                ) = 0;
                */

                virtual scalarField computePureMixingSolution
                (
                    const scalar& Z,
                    const bool& virtualFuel,
                    const label CFDYsize
                ) const = 0;

                virtual void cloneFlamelet
                (
                    const autoPtr<flameletCombustionModel>& Fm
                ) = 0;

                virtual wordList flameletSpecies() const = 0;

                virtual void setVirtualFuelIndexes(const wordList& allSpecies, const wordList& speciesToIntegrate, const word& fuelName) = 0;
                virtual void setRRCFDIndexes(const wordList& RRSpecies) = 0;

                virtual void getOutputSpecies
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Youtput,
                    const wordList& outputNames
                ) = 0;

                virtual void getOutputSpeciesParallel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    PtrList<volScalarField>& Youtput,
                    const wordList& outputNames
                ) = 0;

                virtual void NOxReactionRate
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    volScalarField& RRNOCFD,
                    volScalarField& RRNO2CFD,
                    volScalarField& RRN2OCFD
                ) const = 0;

                virtual void NOxReactionRateParallel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    volScalarField& RRNOCFD,
                    volScalarField& RRNO2CFD,
                    volScalarField& RRN2OCFD
                ) const = 0;

                virtual void updateRRSpecies
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alphaField,
                    const volScalarField& betaField,
                    PtrList<volScalarField>& RRiCFD
                ) const = 0;

                virtual void updateRRSpeciesParallel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alphaField,
                    const volScalarField& betaField,
                    PtrList<volScalarField>& RRiCFD
                ) const = 0;



                virtual void computeSootReactionRates
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alphaField,
                    const volScalarField& betaField,
                    volScalarField& sootRR,
                    volScalarField& rhosFvRR,
                    volScalarField& cNpRR
                ) const = 0;

                virtual void computeSootReactionRatesParallel
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alphaField,
                    const volScalarField& betaField,
                    volScalarField& sootRR,
                    volScalarField& rhosFvRR,
                    volScalarField& cNpRR
                ) const = 0;

                virtual void ignite() = 0;
                virtual void extinguish() = 0;

                virtual void getAverageMassFraction
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    volScalarField& Youtput,
                    const word name
                ) const = 0;

                virtual bool converged() const
                {
                    return false;
                }


                virtual void updateParallelVectors() = 0;
                virtual void updateInterpolationVectors() = 0;

                virtual void getVirtualSpeciesComposition
                (
                    scalar cFuel,
                    scalar hFuel,
                    scalar oFuel,
                    scalar nFuel,
                    scalar stoichiometricMixtureFraction
                ) = 0;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace flameletCombustionModels
} // End namespace regionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

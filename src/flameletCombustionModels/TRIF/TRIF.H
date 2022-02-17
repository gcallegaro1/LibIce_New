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
    Foam::TRIF

Description


SourceFiles
    TRIF.C

\*---------------------------------------------------------------------------*/

#ifndef TRIF_H
#define TRIF_H

#include "flameletCombustionModel.H"
#include "volFieldsFwd.H"

#include "psiReactionThermo.H"
#include "thermoPhysicsTypes.H"
#include "basicSpecieMixture.H"
#include "pdfFunctions.H"
#include "interpolation.H"
#include "flameletSootModel.H"
#include "SortableList.H"

#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"

#include "NOxLibrary.H"
#include "OFstream.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

class scalarDissipationRate;


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

/*---------------------------------------------------------------------------*\
                          Class TRIF Declaration
\*---------------------------------------------------------------------------*/


class TRIF
:
    public flameletCombustionModel
{
private:

    // Private member functions

        //- Disallow default bitwise copy construct
        TRIF(const TRIF&);

        //- Disallow default bitwise assignment
        void operator=(const TRIF&);

        autoPtr<psiReactionThermo> pThermo_;

        psiReactionThermo& thermo_;

        IOdictionary chemistry_;

        //- chemical composition
        basicSpecieMixture& composition_;

        PtrList<volScalarField>& Y_;

        PtrList<volScalarField> Ytracers_;

        PtrList<volScalarField> Youtput_;

        const volScalarField& T_;

        volScalarField Tu_;

        volScalarField& p_;

        volScalarField rho_;
        volScalarField rhou_;

        volScalarField h_;
        volScalarField hu_;

        volScalarField normalizedC_;
        volScalarField c_;
        volScalarField cPSR_;
        volScalarField c0_;
        volScalarField cMax_;

        volScalarField YI_;

        volScalarField Chi_;

        volScalarField Ydefault_;

        PtrList<volScalarField> RR_;

        volScalarField Sh_;

        volScalarField RRNO_;
        volScalarField RRNO2_;
        volScalarField RRN2O_;

        volVectorField U_;

        PtrList<gasHThermoPhysics> gasProperties_;

        PtrList<volScalarField> flameletRR_;

        volScalarField flameletSh_;

        autoPtr<NOxLibrary> NOxLib_;

        volScalarField NOx_;
        volScalarField maxNOx_;

        const word fuelInletName_;
        const word airInletName_;

        label fuelInletIndex_;
        label airInletIndex_;

        const label nSubCycles_;
        const label nMixingSubSteps_;

        word inertSpecie_;

        scalar chiEff_;

        scalar ChiIg_;

        Switch clone_;

        wordList speciesToIntegrate_;

        boolList integrateSpecies_;

        scalarField Y0air_;
        scalarField Y0fuel_;

        scalarField YOutputAir_;
        scalarField YOutputFuel_;

        autoPtr<flameletSootModel>  RIFSoot_;

        scalar minPdfErr_;

        scalar minMassFractionForIntegration_;

        label minPdfPoints_;

        Switch useParallelSolver_;

        Switch approximatePDF_;

        scalar maxZ_;

        scalar Scc_;

        Switch solveUpToMaxZ_;

        scalar zMaxForRR_;

        volScalarField zForLibrary_;
        volScalarField chiForLibrary_;
        volScalarField z2ForLibrary_;
        volScalarField c2ForLibrary_;
        volScalarField shSourceForLibrary_;

        volScalarField pvSource_;

//      Virtual fuel modeling

        PtrList<scalarField> spInfo_;

        volScalarField virtualFuelZ_;
        volScalarField virtualO2Z_;
        volScalarField virtualCO2Z_;
        volScalarField virtualCOZ_;
        volScalarField virtualH2OZ_;
        volScalarField virtualN2Z_;
        volScalarField virtualH2Z_;

        label fuelIndexCFD_;
        label co2IndexCFD_;
        label h2oIndexCFD_;
        label o2IndexCFD_;
        label n2IndexCFD_;
        label coIndexCFD_;
        label h2IndexCFD_;

        label fuelIndex_;
        label co2Index_;
        label h2oIndex_;
        label o2Index_;
        label n2Index_;
        label coIndex_;
        label h2Index_;

        labelList outputSpeciesIndexes_;
        labelList RRSpeciesIndexes_;

        bool computedVirtualSpeciesDistribution_;

        Switch includeFuelEvaporationOnRR_;
        scalar TMinForRR_;
        scalar fuelHl_;

        Switch verbose_;
        Switch useApproximatedPow_;

        Switch deltaPDF_;
        Switch limitPvSourceWithDelay_;

        static const scalar maxAlpha_;
        static const scalar maxBeta_;
        static const scalar minSegZ_;

        OFstream convergedCOut_;
        Switch constantPressure_;
        Switch computeNOx_;

        scalar residualsForConvergence_;
        bool convergedFlamelet_;

        scalar errMaxBetaPDF_;

        Switch integrateSootInBetaPDF_;
        Switch writeBetaPDFStats_;
        Switch useInterpolationForBetaPDFIntegration_;
        Switch correctMeshError_;

        label nInterpolationLevels_;
        scalar epsilonPdfInterp_;

        label NPdfInterp_;
        label MPdfInterp_;

        scalar maxMeshError_;

        scalarField nInterp_;
        scalarField deltaInterp_;

        scalarField zArrayInterp_;
        scalarField deltaZArrayInterp_;

        // parallel vectors

        label globalMeshSize_;
        PtrList<scalarField> Ypar_;

        scalarField Zpar_;
        scalarField volPar_;
        scalarField rhoPar_;

        scalarField sootPar_;
        scalarField nsootPar_;
        scalarField fvPar_;

        PtrList<scalarField> YOutputPar_;

        scalarField virtualFuelZPar_;
        scalarField virtualCO2ZPar_;
        scalarField virtualCOZPar_;
        scalarField virtualH2OZPar_;
        scalarField virtualO2ZPar_;
        scalarField virtualN2ZPar_;
        scalarField virtualH2ZPar_;

        scalarField RRNOPar_;
        scalarField RRNO2Par_;
        scalarField RRN2OPar_;

        // vectors for interpolation

        SortableList<scalar> Zsort_;

        scalarField zInterp_;
        scalarField virtualFuelZInterp_;
        scalarField virtualCO2ZInterp_;
        scalarField virtualCOZInterp_;
        scalarField virtualH2OZInterp_;
        scalarField virtualO2ZInterp_;
        scalarField virtualN2ZInterp_;
        scalarField virtualH2ZInterp_;


        PtrList<scalarField> YOutputInterp_;
        PtrList<scalarField> YInterp_;
        scalarField RRNOInterp_;
        scalarField RRNO2Interp_;
        scalarField RRN2OInterp_;

        scalarField sootInterp_;
        scalarField nsootInterp_;
        scalarField fvInterp_;

        // vectors for beta-pdf integration using interpolation

        scalarField virtualFuelZForPDF_;
        scalarField virtualCO2ZForPDF_;
        scalarField virtualCOZForPDF_;
        scalarField virtualH2OZForPDF_;
        scalarField virtualO2ZForPDF_;
        scalarField virtualN2ZForPDF_;
        scalarField virtualH2ZForPDF_;

        PtrList<scalarField> YOutputForPDF_;
        PtrList<scalarField> YForPDF_;

        scalarField RRNOForPDF_;
        scalarField RRNO2ForPDF_;
        scalarField RRN2OForPDF_;

        scalarField sootForPDF_;
        scalarField nsootForPDF_;
        scalarField fvForPDF_;

        scalar segZ2Min_;
        scalar segZ2Max_;
        scalar maxAlphaBetaValue_;

        Switch coarseFuelInterpolation_;

        scalar coeffZStoichForVirtualSpecies_;
        Switch useCpCvRatioInVirtualSpecies_;

        Switch StrangSplit_;

        Switch fullyImplicit_;
        scalar equivMaxForIgnition_;         
        scalar zMaxForIgnition_;        
        bool unlockIgnition_;
        scalar maxCUnlock_;
        void setParallelVectors();
//        void updateParallelVectors();
//        void updateInterpolationVectors();

        void checkBoundaries();
        void setGasProperties();
        void setRR();
        void checkSpecies();

        void setInterpolationVectors();
        void limitAlphaBeta(scalar& alpha, scalar& beta) const;

/*
        void getVirtualSpeciesComposition
        (
            scalar cFuel,
            scalar hFuel,
            scalar oFuel,
            scalar nFuel,
            scalar stoichiometricMixtureFraction
        );
*/

        label getClosestIndex(const scalar& Zi, const SortableList<scalar>& Zsort) const;
        void weigthingFactorsForInterpolation
        (
            scalar& f1,
            scalar& f2,
            label& zCloseLabel,
            label& zNeighbourLabel,
            const label& curLabel,
            const scalar& Zi,
            const SortableList<scalar>& Zsort,
            const scalarField& ZPar
        ) const;

        wordList hBoundaryTypes() const;

        wordList huBoundaryTypes() const;

        void initializeHHu();
        void updateHHu();
        void computeRhou();

        void initializeTracers();

protected:

    // Protected member functions


public:

    //- Runtime type information
    TypeName("TRIF");


    // Constructors


        //- Construct from type name and mesh
        TRIF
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
        TRIF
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


    //- Destructor
    virtual ~TRIF();


    // Member Functions

        // Fields

        virtual inline psiReactionThermo& thermo()
        {
            return thermo_;
        }

        virtual inline const psiReactionThermo& thermo() const
        {
            return thermo_;
        }

        const volScalarField& T() const
        {
            return T_;
        }

        const volScalarField& p() const
        {
            return p_;
        }

        const volScalarField& rho() const
        {
            return rho_;
        }

        volScalarField& Chi()
        {
            return Chi_;
        }

        const PtrList<gasHThermoPhysics>& gasProperties() const
        {
            return gasProperties_;
        }

        const PtrList<volScalarField>& RR() const
        {
            return RR_;
        }

        const volVectorField& U() const
        {
            return U_;
        }

        const volScalarField& Sh() const
        {
            return Sh_;
        }

        //
        const volScalarField& flameletSh() const
        {
            return flameletSh_;
        }

        //
        const PtrList<volScalarField>& flameletRR() const
        {
            return flameletRR_;
        }

        inline const Switch& cloning() const
        {
            return clone_;
        }

        // Evolution

            label nSpecie() const;

            void updateP();

            bool isActive(const volScalarField& Z) const;

            virtual void evolveRegion();

            virtual void evolveRegion(const autoPtr<flameletCombustionLibrary>& flameletCombustionLibrary)
            {
                notImplemented
                (
                    "TRIF::evolveRegion(const autoPtr<flameletCombustionLibrary>& flameletCombustionLibrary)"
                );

                abort(FatalError);
            }

            virtual void evolveRegionSteadyState()
            {
                notImplemented
                (
                    "TRIF::evolveRegionSteadyState()"
                );

                abort(FatalError);
            }


            virtual void updateTemperatureField();

            virtual void updateMixingFieldDistribution(const scalar& avgChiSt, const scalar& maxZ);

            virtual const PtrList<volScalarField>& Y() const;
            virtual PtrList<volScalarField>& Y();

            virtual void initialize
            (
                const scalarField& speciesInAir,
                const label& fuelIndex,
                const scalar& Tair,
                const scalar& Tfuel,
                const scalar& fuelLHV
            );


            virtual  void initializeMultiFuel
            (
                const scalarField& speciesInAir,
                const labelList& fuelIndexes,
                const scalarField& fuelMassFractions,
                const scalar& Tair,
                const scalar& Tfuel,
                const scalar& fuelLHV
            );

            void updateChemicalComposition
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
            )
            {
                notImplemented
                (
                    "void TRIF::updateChemicalComposition"
                );
            }

            void updateChemicalCompositionParallel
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
            )
            {
                notImplemented
                (
                    "void TRIF::updateChemicalCompositionParallel"
                );
            }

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

            );

            virtual void updateChemicalCompositionParallelVirtualFuel
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alpha,
                const volScalarField& beta,
                PtrList<volScalarField>& YCFD,
                PtrList<volScalarField>& Youtput,
                const volScalarField& XSt,
                volScalarField& sootCFD,
                volScalarField& nsoot,
                volScalarField& fv,
                const wordList& speciesToIntegrate,
                const word& fuelName,
                const scalar& cFuel,
                const scalar& hFuel,
                const scalar& oFuel,
                const scalar& nFuel,
                const scalar& stoichiometricMixtureFraction

            );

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
            )
            {
                notImplemented
                (
                    "void TRIF::MZUpdateChemicalCompositionVirtualFuel"
                );
            }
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
            )
            {
                notImplemented
                (
                    "void TRIF::MZUpdateChemicalCompositionParallelVirtualFuel"
                );
            }
            */

            scalarField computePureMixingSolution
            (
                const scalar& Z,
                const bool& virtualFuel,
                const label CFDYsize
            ) const;

            void cloneFlamelet
            (
                const autoPtr<flameletCombustionModel>& Fm
            );

            virtual wordList flameletSpecies() const;

            virtual void setVirtualFuelIndexes(const wordList& allSpecies, const wordList& speciesToIntegrate, const word& fuelName);

        //
            virtual volScalarField& virtualFuelZ()
            {
                return virtualFuelZ_;
            }
            virtual const volScalarField& virtualFuelZ() const
            {
                return virtualFuelZ_;
            }

        //
            virtual volScalarField& virtualO2Z()
            {
                return virtualO2Z_;
            }
            virtual const volScalarField& virtualO2Z() const
            {
                return virtualO2Z_;
            }

        //
            virtual volScalarField& virtualCO2Z()
            {
                return virtualCO2Z_;
            }
            virtual const volScalarField& virtualCO2Z() const
            {
                return virtualCO2Z_;
            }

        //
            virtual volScalarField& virtualCOZ()
            {
                return virtualCOZ_;
            }
            virtual const volScalarField& virtualCOZ() const
            {
                return virtualCOZ_;
            }

        //
            virtual volScalarField& virtualH2OZ()
            {
                return virtualH2OZ_;
            }
            virtual const volScalarField& virtualH2OZ() const
            {
                return virtualH2OZ_;
            }

        //
            virtual volScalarField& virtualN2Z()
            {
                return virtualN2Z_;
            }
            virtual const volScalarField& virtualN2Z() const
            {
                return virtualN2Z_;
            }

        //
            virtual volScalarField& virtualH2Z()
            {
                return virtualH2Z_;
            }
            virtual const volScalarField& virtualH2Z() const
            {
                return virtualH2Z_;
            }

            
            // access fields for flameletList

            virtual label fuelIndexCFD() const;
            virtual label co2IndexCFD() const;
            virtual label h2oIndexCFD() const;
            virtual label o2IndexCFD() const;
            virtual label n2IndexCFD() const;
            virtual label coIndexCFD() const;
            virtual label h2IndexCFD() const;

            virtual label fuelIndex() const;
            virtual label co2Index() const;
            virtual label h2oIndex() const;
            virtual label o2Index() const;
            virtual label n2Index() const;
            virtual label coIndex() const;
            virtual label h2Index() const;

            virtual const labelList& outputSpeciesIndexes() const;
            virtual const labelList& RRSpeciesIndexes() const;

            virtual const bool& computedVirtualSpeciesDistribution() const;
            virtual bool& computedVirtualSpeciesDistribution();

            virtual Switch includeFuelEvaporationOnRR() const;
            virtual Switch useApproximatedPow() const;

            virtual Switch deltaPDF() const;

            virtual scalar maxAlpha() const;
            virtual scalar maxBeta() const;
            virtual scalar minSegZ() const;

            virtual scalar errMaxBetaPDF() const;

            virtual Switch integrateSootInBetaPDF() const;
            virtual Switch writeBetaPDFStats() const;
            virtual Switch useInterpolationForBetaPDFIntegration() const;
            virtual Switch correctMeshError() const;

            virtual label nInterpolationLevels() const;
            virtual scalar epsilonPdfInterp() const;

            virtual label NPdfInterp() const;
            virtual label MPdfInterp() const;

            virtual scalar maxMeshError() const;

            virtual const scalarField& nInterp() const;
            virtual const scalarField& deltaInterp() const;

            virtual const scalarField& zArrayInterp() const;
            virtual const scalarField& deltaZArrayInterp() const;

            // parallel vectors

            virtual label globalMeshSize() const;
            virtual const PtrList<scalarField>& Ypar() const;

            virtual const scalarField& Zpar() const;
            virtual const scalarField& volPar() const;
            virtual const scalarField& rhoPar() const;

            virtual const scalarField& sootPar() const;
            virtual const scalarField& nsootPar() const;
            virtual const scalarField& fvPar() const;

            virtual const PtrList<scalarField>& YOutputPar() const;

            virtual const scalarField& virtualFuelZPar() const;
            virtual const scalarField& virtualCO2ZPar() const;
            virtual const scalarField& virtualCOZPar() const;
            virtual const scalarField& virtualH2OZPar() const;
            virtual const scalarField& virtualO2ZPar() const;
            virtual const scalarField& virtualN2ZPar() const;
            virtual const scalarField& virtualH2ZPar() const;

            virtual const scalarField& RRNOPar() const;
            virtual const scalarField& RRNO2Par() const;
            virtual const scalarField& RRN2OPar() const;

            // vectors for interpolation

            virtual const SortableList<scalar>& Zsort() const;

            virtual const scalarField& zInterp() const;
            virtual const scalarField& virtualFuelZInterp() const;
            virtual const scalarField& virtualCO2ZInterp() const;
            virtual const scalarField& virtualCOZInterp() const;
            virtual const scalarField& virtualH2OZInterp() const;
            virtual const scalarField& virtualO2ZInterp() const;
            virtual const scalarField& virtualN2ZInterp() const;
            virtual const scalarField& virtualH2ZInterp() const;


            virtual const PtrList<scalarField>& YOutputInterp() const;
            virtual const PtrList<scalarField>& YInterp() const;
            virtual const scalarField& RRNOInterp() const;
            virtual const scalarField& RRNO2Interp() const;
            virtual const scalarField& RRN2OInterp() const;

            virtual const scalarField& sootInterp() const;
            virtual const scalarField& nsootInterp() const;
            virtual const scalarField& fvInterp() const;

            // vectors for beta-pdf integration using interpolation

            virtual const scalarField& virtualFuelZForPDF() const;
            virtual const scalarField& virtualCO2ZForPDF() const;
            virtual const scalarField& virtualCOZForPDF() const;
            virtual const scalarField& virtualH2OZForPDF() const;
            virtual const scalarField& virtualO2ZForPDF() const;
            virtual const scalarField& virtualN2ZForPDF() const;
            virtual const scalarField& virtualH2ZForPDF() const;

            virtual const PtrList<scalarField>& YOutputForPDF() const;
            virtual const PtrList<scalarField>& YForPDF() const;

            virtual const scalarField&  RRNOForPDF() const;
            virtual const scalarField&  RRNO2ForPDF() const;
            virtual const scalarField&  RRN2OForPDF() const;

            virtual const scalarField&  sootForPDF() const;
            virtual const scalarField&  nsootForPDF() const;
            virtual const scalarField&  fvForPDF() const;

            virtual scalar segZ2Min() const;
            virtual scalar segZ2Max() const;
            virtual scalar maxAlphaBetaValue() const;

            virtual Switch coarseFuelInterpolation() const;

            virtual scalar coeffZStoichForVirtualSpecies() const;
            virtual Switch useCpCvRatioInVirtualSpecies() const;


            // end access fields for flameletList



            virtual void getOutputSpecies
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alpha,
                const volScalarField& beta,
                PtrList<volScalarField>& Youtput,
                const wordList& outputNames
            );

            virtual void getOutputSpeciesParallel
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alpha,
                const volScalarField& beta,
                PtrList<volScalarField>& Youtput,
                const wordList& outputNames
            );

            virtual void NOxReactionRate
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alpha,
                const volScalarField& beta,
                volScalarField& RRNOCFD,
                volScalarField& RRNO2CFD,
                volScalarField& RRN2OCFD
            ) const;

            virtual void NOxReactionRateParallel
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alpha,
                const volScalarField& beta,
                volScalarField& RRNOCFD,
                volScalarField& RRNO2CFD,
                volScalarField& RRN2OCFD
            ) const;


            virtual void computeSootReactionRates
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alphaField,
                const volScalarField& betaField,
                volScalarField& sootRR,
                volScalarField& rhosFvRR,
                volScalarField& cNpRR
            ) const;

            virtual void computeSootReactionRatesParallel
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alphaField,
                const volScalarField& betaField,
                volScalarField& sootRR,
                volScalarField& rhosFvRR,
                volScalarField& cNpRR
            ) const;

            virtual void setRRCFDIndexes(const wordList& RRSpecies) {};

            virtual void updateRRSpecies
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alphaField,
                const volScalarField& betaField,
                PtrList<volScalarField>& RRiCFD
            ) const;

            virtual void updateRRSpeciesParallel
            (
                const volScalarField& Z,
                const volScalarField& Z2,
                const volScalarField& alphaField,
                const volScalarField& betaField,
                PtrList<volScalarField>& RRiCFD
            ) const;

            void ignite();

            void extinguish();

                virtual void getAverageMassFraction
                (
                    const volScalarField& Z,
                    const volScalarField& Z2,
                    const volScalarField& alpha,
                    const volScalarField& beta,
                    volScalarField& Youtput,
                    const word name
                ) const;

            virtual bool converged() const
            {
                return convergedFlamelet_;
            };

            virtual void updateParallelVectors();
            virtual void updateInterpolationVectors();

            virtual void getVirtualSpeciesComposition
            (
                scalar cFuel,
                scalar hFuel,
                scalar oFuel,
                scalar nFuel,
                scalar stoichiometricMixtureFraction
            );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace flameletCombustionModels
} // End namespace regionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


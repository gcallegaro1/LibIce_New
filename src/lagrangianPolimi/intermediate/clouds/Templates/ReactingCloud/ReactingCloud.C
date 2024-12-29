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

#include "ReactingCloud.H"

#include "CompositionModel.H"
#include "PhaseChangeModel.H"
#include "FilmEvaporationModel.H"
#include "ConeInjection.H"
#include "ReactingConeInjection.H"
#include "FilmEvaporationModel.H"

// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

template<class CloudType>
void Foam::ReactingCloud<CloudType>::setModels()
{
    compositionModel_.reset
    (
        CompositionModel<ReactingCloud<CloudType>>::New
        (
            this->subModelProperties(),
            *this
        ).ptr()
    );

    phaseChangeModel_.reset
    (
        PhaseChangeModel<ReactingCloud<CloudType>>::New
        (
            this->subModelProperties(),
            *this
        ).ptr()
    );
    
    filmEvaporationModel_.reset
    (
        FilmEvaporationModel<ReactingCloud<CloudType>>::New
        (
            this->subModelProperties(),
            *this
        ).ptr()
    );
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::checkSuppliedComposition
(
    const scalarField& YSupplied,
    const scalarField& Y,
    const word& YName
)
{
    if (YSupplied.size() != Y.size())
    {
        FatalErrorInFunction
            << YName << " supplied, but size is not compatible with "
            << "parcel composition: " << nl << "    "
            << YName << "(" << YSupplied.size() << ") vs required composition "
            << YName << "(" << Y.size() << ")" << nl
            << abort(FatalError);
    }
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::cloudReset(ReactingCloud<CloudType>& c)
{
    CloudType::cloudReset(c);

    compositionModel_.reset(c.compositionModel_.ptr());
    phaseChangeModel_.reset(c.phaseChangeModel_.ptr());
    filmEvaporationModel_.reset(c.filmEvaporationModel_.ptr());
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ReactingCloud<CloudType>::ReactingCloud
(
    const word& cloudName,
    const volScalarField& rho,
    const volVectorField& U,
    const dimensionedVector& g,
    const SLGThermo& thermo,
    bool readFields
)
:
    CloudType(cloudName, rho, U, g, thermo, false),
    reactingCloud(),
    cloudCopyPtr_(nullptr),
    constProps_(this->particleProperties()),
    compositionModel_(nullptr),
    phaseChangeModel_(nullptr),
    filmEvaporationModel_(nullptr),
    rhoTrans_(thermo.carrier().species().size()),
    rhoTransInjector_(this->subModelProperties().subDict("injectionModels").toc().size()),
    sCsiSTrans_(thermo.carrier().species().size()),
    sCsi2STrans_(thermo.carrier().species().size()),
    rhoTransSat_(thermo.carrier().species().size())

{
    if (this->solution().active())
    {
        setModels();

        if (readFields)
        {
            parcelType::readFields(*this, this->composition());
            this->deleteLostParticles();
        }
    }

    // Set storage for mass source fields and initialise to zero
    forAll(rhoTrans_, i)
    {
        const word& specieName = thermo.carrier().species()[i];
        rhoTrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":rhoTrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                this->mesh(),
                dimensionedScalar(dimMass, 0)
            )
        );
    }


    forAll(rhoTransInjector_, i)
    {
        rhoTransInjector_.set
        (
            i,
            new PtrList<volScalarField::Internal>
            (
                thermo.carrier().species().size()
            )
        );

        forAll(rhoTransInjector_[i], j)
        {
            const word& specieName = thermo.carrier().species()[j];
            rhoTransInjector_[i].set
            (
                j,
                new volScalarField::Internal
                (
                    IOobject
                    (
                        this->name() + ":rhoTransInjector_" + name(i) + specieName,
                        this->db().time().timeName(),
                        this->db(),
                        IOobject::READ_IF_PRESENT,
                        IOobject::NO_WRITE
                    ),
                    this->mesh(),
                    dimensionedScalar(dimMass, 0)
                )
            );
        }
    }

    // Set storage for mass source fields and initialise to zero
    forAll(sCsiSTrans_, i)
    {
        const word& specieName = thermo.carrier().species()[i];
        sCsiSTrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":sCsiSTrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                this->mesh(),
                dimensionedScalar(dimMass, 0)
            )
        );
    }

    // Set storage for mass source fields and initialise to zero
    forAll(sCsi2STrans_, i)
    {
        const word& specieName = thermo.carrier().species()[i];
        sCsi2STrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":sCsi2STrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                this->mesh(),
                dimensionedScalar(dimMass, 0)
            )
        );
    }

    // Set storage for mass source fields and initialise to zero
    forAll(rhoTransSat_, i)
    {
        const word& specieName = thermo.carrier().species()[i];
        rhoTransSat_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":rhoTransSat_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                this->mesh(),
                dimensionedScalar(dimMass, 0)
            )
        );
    }

    if (this->solution().resetSourcesOnStartup())
    {
        resetSourceTerms();
    }
}


template<class CloudType>
Foam::ReactingCloud<CloudType>::ReactingCloud
(
    ReactingCloud<CloudType>& c,
    const word& name
)
:
    CloudType(c, name),
    reactingCloud(),
    cloudCopyPtr_(nullptr),
    constProps_(c.constProps_),
    compositionModel_(c.compositionModel_->clone()),
    phaseChangeModel_(c.phaseChangeModel_->clone()),
    filmEvaporationModel_(c.filmEvaporationModel_->clone()),
    rhoTrans_(c.rhoTrans_.size()),
    rhoTransInjector_(c.rhoTransInjector_.size()),
    sCsiSTrans_(c.sCsiSTrans_.size()),
    sCsi2STrans_(c.sCsi2STrans_.size()),
    rhoTransSat_(c.rhoTransSat_.size())
{
    forAll(c.rhoTrans_, i)
    {
        const word& specieName = this->thermo().carrier().species()[i];
        rhoTrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":rhoTrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                c.rhoTrans_[i]
            )
        );
    }

    forAll(c.rhoTransInjector_, i)
    {
        rhoTransInjector_.set
        (
            i,
            new PtrList<volScalarField::Internal>
            (
                this->thermo().carrier().species().size()
            )
        );

        forAll(rhoTransInjector_[i], j)
        {
            const word& specieName = this->thermo().carrier().species()[j];
            rhoTransInjector_[i].set
            (
                j,
                new volScalarField::Internal
                (
                    IOobject
                    (
                        this->name() + ":rhoTransInjector_" + name(i) + specieName,
                        this->db().time().timeName(),
                        this->db(),
                        IOobject::READ_IF_PRESENT,
                        IOobject::NO_WRITE
                    ),
                    c.rhoTransInjector_[i][j]
                )
            );
        }
    }

    // Set storage for mass source fields and initialise to zero
    forAll(c.sCsiSTrans_, i)
    {
        const word& specieName = this->thermo().carrier().species()[i];
        sCsiSTrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":sCsiSTrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                c.sCsiSTrans_[i]
            )
        );
    }

    // Set storage for mass source fields and initialise to zero
    forAll(c.sCsi2STrans_, i)
    {
        const word& specieName = this->thermo().carrier().species()[i];
        sCsi2STrans_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":sCsi2STrans_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                c.sCsi2STrans_[i]
            )
        );
    }

    // Set storage for mass source fields and initialise to zero
    forAll(c.rhoTransSat_, i)
    {
        const word& specieName = this->thermo().carrier().species()[i];
        rhoTransSat_.set
        (
            i,
            new volScalarField::Internal
            (
                IOobject
                (
                    this->name() + ":rhoTransSat_" + specieName,
                    this->db().time().timeName(),
                    this->db(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE
                ),
                c.rhoTransSat_[i]
            )
        );
    }

}


template<class CloudType>
Foam::ReactingCloud<CloudType>::ReactingCloud
(
    const fvMesh& mesh,
    const word& name,
    const ReactingCloud<CloudType>& c
)
:
    CloudType(mesh, name, c),
    reactingCloud(),
    cloudCopyPtr_(nullptr),
    constProps_(),
    compositionModel_(c.compositionModel_->clone()),
//    compositionModel_(nullptr),
    phaseChangeModel_(nullptr),
    filmEvaporationModel_(nullptr),
    rhoTrans_(0)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ReactingCloud<CloudType>::~ReactingCloud()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::ReactingCloud<CloudType>::setParcelThermoProperties
(
    parcelType& parcel,
    const scalar lagrangianDt
)
{
    CloudType::setParcelThermoProperties(parcel, lagrangianDt);

    parcel.Y() = composition().YMixture0();

    typedef typename CloudType::kinematicCloudType kinematicCloudType;
    
    const InjectionModel<kinematicCloudType>& refInjectorPlume = this->injectors()[parcel.injector()];

    if(isA<ReactingConeInjection<kinematicCloudType>>(refInjectorPlume))
    {
            
        const ReactingConeInjection<kinematicCloudType>& refConeInjectorPlume =  dynamic_cast<const ReactingConeInjection<kinematicCloudType>&>(refInjectorPlume);           

        scalar Tinj = refConeInjectorPlume.T();
        scalarField Y = refConeInjectorPlume.Y();
        
        parcel.Y() = Y;
        parcel.T() = Tinj;
        
        const liquidMixtureProperties& liquids = this->thermo().liquids();
        
        scalarField X = liquids.X(Y);
        
        scalar Cp = liquids.Cp(1e5, Tinj, X);
        scalar rho = liquids.rho(1e5, Tinj, X);

        parcel.Cp() = Cp;
        parcel.rho() = rho;
                        
    }
    
        
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::checkParcelProperties
(
    parcelType& parcel,
    const scalar lagrangianDt,
    const bool fullyDescribed
)
{
    CloudType::checkParcelProperties(parcel, lagrangianDt, fullyDescribed);

    if (fullyDescribed)
    {
        checkSuppliedComposition
        (
            parcel.Y(),
            composition().YMixture0(),
            "YMixture"
        );
    }

    // derived information - store initial mass
    parcel.mass0() = parcel.mass();
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::storeState()
{
    cloudCopyPtr_.reset
    (
        static_cast<ReactingCloud<CloudType>*>
        (
            clone(this->name() + "Copy").ptr()
        )
    );
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::restoreState()
{
    cloudReset(cloudCopyPtr_());
    cloudCopyPtr_.clear();
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::resetSourceTerms()
{
    CloudType::resetSourceTerms();
    forAll(rhoTrans_, i)
    {
        rhoTrans_[i].field() = 0.0;
    }
    forAll(rhoTransInjector_, i)
    {
        forAll(rhoTransInjector_[i], j)
        {
            rhoTransInjector_[i][j].field() = 0.0;
        }
    }
    forAll(sCsiSTrans_, i)
    {
        sCsiSTrans_[i].field() = 0.0;
    }
    forAll(sCsi2STrans_, i)
    {
        sCsi2STrans_[i].field() = 0.0;
    }
    forAll(rhoTransSat_, i)
    {
        rhoTransSat_[i].field() = 0.0;
    }


}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::relaxSources
(
    const ReactingCloud<CloudType>& cloudOldTime
)
{
    CloudType::relaxSources(cloudOldTime);

    typedef volScalarField::Internal dsfType;

    forAll(rhoTrans_, fieldi)
    {
        dsfType& rhoT = rhoTrans_[fieldi];
        const dsfType& rhoT0 = cloudOldTime.rhoTrans()[fieldi];
        this->relax(rhoT, rhoT0, "rho");
    }

    forAll(sCsiSTrans_, fieldi)
    {
        dsfType& rhoT = sCsiSTrans_[fieldi];
        const dsfType& rhoT0 = cloudOldTime.sCsiSTrans()[fieldi];
        this->relax(rhoT, rhoT0, "rho");
    }

    forAll(sCsi2STrans_, fieldi)
    {
        dsfType& rhoT = sCsi2STrans_[fieldi];
        const dsfType& rhoT0 = cloudOldTime.sCsi2STrans()[fieldi];
        this->relax(rhoT, rhoT0, "rho");
    }

    forAll(rhoTransSat_, fieldi)
    {
        dsfType& rhoT = rhoTransSat_[fieldi];
        const dsfType& rhoT0 = cloudOldTime.rhoTransSat()[fieldi];
        this->relax(rhoT, rhoT0, "rho");
    }

}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::scaleSources()
{
    CloudType::scaleSources();

    typedef volScalarField::Internal dsfType;

    forAll(rhoTrans_, fieldi)
    {
        dsfType& rhoT = rhoTrans_[fieldi];
        this->scale(rhoT, "rho");
    }

    forAll(sCsiSTrans_, fieldi)
    {
        dsfType& rhoT = sCsiSTrans_[fieldi];
        this->scale(rhoT, "rho");
    }

    forAll(sCsi2STrans_, fieldi)
    {
        dsfType& rhoT = sCsi2STrans_[fieldi];
        this->scale(rhoT, "rho");
    }

    forAll(rhoTransSat_, fieldi)
    {
        dsfType& rhoT = rhoTransSat_[fieldi];
        this->scale(rhoT, "rho");
    }

}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::evolve()
{
    if (this->solution().canEvolve())
    {
        typename parcelType::trackingData td(*this);

        this->solve(*this, td);
    }
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::autoMap(const mapPolyMesh& mapper)
{
    Cloud<parcelType>::autoMap(mapper);

    this->updateMesh();
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::info()
{
    CloudType::info();

    this->phaseChange().info(Info);
    this->filmEvaporation().info(Info);
}


template<class CloudType>
void Foam::ReactingCloud<CloudType>::writeFields() const
{
    if (compositionModel_.valid())
    {
        CloudType::particleType::writeFields(*this, this->composition());
    }
}

template<class CloudType>
Foam::scalar Foam::ReactingCloud<CloudType>::vaporPenetration
(
    const volScalarField& Z,
    const scalar prc
) const
{

    //Info << "Vapor penetration, 1" << endl;
       
    typedef typename CloudType::kinematicCloudType kinematicCloudType;

    label holesNumber = this->injectors().size();

    //scalar vapPen = 0.0;
    scalar maxLiqPen = -GREAT;


    if(holesNumber > 1)
    {        

        const InjectionModel<kinematicCloudType>& refInjectorPlume = this->injectors()[0];
    
        if(isA<ReactingConeInjection<kinematicCloudType>>(refInjectorPlume))
        {

            const ReactingConeInjection<kinematicCloudType>& refConeInjectorPlume =  dynamic_cast<const ReactingConeInjection<kinematicCloudType>&>(refInjectorPlume);           

            vector dirPlume = normalised(refConeInjectorPlume.direction().value(0));
           
            vector injectorAxis(vector::zero);

            for(label i=0; i < holesNumber; i++)
            {
                if(isA<ReactingConeInjection<kinematicCloudType>>(refInjectorPlume))
                {
                    //const InjectionModel<kinematicCloudType>& refInjectorDir = this->injectors()[i];
                    const ReactingConeInjection<kinematicCloudType>& refConeInjectorPlumeDir =  dynamic_cast<const ReactingConeInjection<kinematicCloudType>&>(this->injectors()[i]);           
                    injectorAxis += normalised(refConeInjectorPlumeDir.direction().value(0));
                }
            }


            injectorAxis = injectorAxis/mag(injectorAxis);

            scalar cosAngle = mag(injectorAxis & dirPlume);

            //scalar vapPen = 0.0;

            scalar maxLiqPen = -GREAT;
            scalar holePen = -GREAT;
               
            for(label i=0;i<holesNumber;i++)
            {       

                const InjectionModel<kinematicCloudType>& refInjector = this->injectors()[i];
                    
                if(isA<ReactingConeInjection<kinematicCloudType>>(refInjector))
                {
                             
                    const ReactingConeInjection<kinematicCloudType>& refConeInjector =  dynamic_cast<const ReactingConeInjection<kinematicCloudType>&>(refInjectorPlume);           
                                           
                    vector posInjector = refConeInjector.position().value(0);
                    vector dirInjection = normalised(refConeInjector.direction().value(0));

                    forAll(Z, celli)
                    {           
                        vector posCells = (Z.mesh().cellCentres()[celli] - posInjector);

                        if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
                        {
                            if((mag(posCells) > maxLiqPen) && (Z[celli] > prc))
                            {
                                maxLiqPen = mag(posCells);
                            }
                        } 
                    }   
                       
                    if(maxLiqPen > holePen)
                    {
                        holePen = maxLiqPen;   
                    } 
                        
                }
                    
            }

            reduce(holePen, maxOp<scalar>());

            scalar outputMaxLiqPen = max(holePen, 0.0)*cosAngle;

            return outputMaxLiqPen;

        
        }
        else
        {
    

            const InjectionModel<kinematicCloudType>& refInjectorPlume = this->injectors()[0];
            
            if(isA<ConeInjection<kinematicCloudType>>(refInjectorPlume))
            {
            
                const ConeInjection<kinematicCloudType>& refConeInjectorPlume =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(refInjectorPlume);           

                vector dirPlume = normalised(refConeInjectorPlume.direction().value(0));
               
                vector injectorAxis(vector::zero);

                for(label i=0; i < holesNumber; i++)
                {
                    if(isA<ConeInjection<kinematicCloudType>>(refInjectorPlume))
                    {
                        //const InjectionModel<kinematicCloudType>& refInjectorDir = this->injectors()[i];
                        const ConeInjection<kinematicCloudType>& refConeInjectorPlumeDir =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(this->injectors()[i]);           
                        injectorAxis += normalised(refConeInjectorPlumeDir.direction().value(0));
                    }
                }


                injectorAxis = injectorAxis/mag(injectorAxis);

                scalar cosAngle = mag(injectorAxis & dirPlume);

                //scalar vapPen = 0.0;

                scalar maxLiqPen = -GREAT;
                scalar holePen = -GREAT;

                   
                for(label i=0;i<holesNumber;i++)
                {       

                    const InjectionModel<kinematicCloudType>& refInjector = this->injectors()[i];
                        
                    if(isA<ConeInjection<kinematicCloudType>>(refInjector))
                    {
                                 
                        const ConeInjection<kinematicCloudType>& refConeInjector =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(refInjectorPlume);           
                                               
                        vector posInjector = refConeInjector.position().value(0);
                        vector dirInjection = normalised(refConeInjector.direction().value(0));

                        forAll(Z, celli)
                        {           
                            vector posCells = (Z.mesh().cellCentres()[celli] - posInjector);

                            if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
                            {
                                if((mag(posCells) > maxLiqPen) && (Z[celli] > prc))
                                {
                                    maxLiqPen = mag(posCells);
                                }
                            } 
                        }   
                           
                        if(maxLiqPen > holePen)
                        {
                            holePen = maxLiqPen;   
                        } 
                            
                    }
                        
                }

                reduce(holePen, maxOp<scalar>());

                scalar outputMaxLiqPen = max(holePen, 0.0)*cosAngle;

                return outputMaxLiqPen;
               
            }
        
        }

    }
    else
    {   

            
        const InjectionModel<kinematicCloudType>& refInjector = this->injectors()[0];



        if(isA<ReactingConeInjection<kinematicCloudType>>(refInjector))
        {

            const ReactingConeInjection<kinematicCloudType>& refConeInjector =  dynamic_cast<const ReactingConeInjection<kinematicCloudType>&>(refInjector);           

            vector posInjector = refConeInjector.position().value(0);
            vector dirInjection = normalised(refConeInjector.direction().value(0));


            forAll(Z, celli)
            {
                vector posCells = (Z.mesh().cellCentres()[celli] - posInjector);

                if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
                {
                    if((mag(posCells) > maxLiqPen) && (Z[celli] > prc))
                    {
                         maxLiqPen = mag((posCells));
                    }
                }
            }

            reduce(maxLiqPen, maxOp<scalar>());
        
        }
        else
        {


            if(isA<ConeInjection<kinematicCloudType>>(refInjector))
            {

                const ConeInjection<kinematicCloudType>& refConeInjector =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(refInjector);           

                vector posInjector = refConeInjector.position().value(0);
                vector dirInjection = normalised(refConeInjector.direction().value(0));



                forAll(Z, celli)
                {
                    vector posCells = (Z.mesh().cellCentres()[celli] - posInjector);

                    if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
                    {
                        if((mag(posCells) > maxLiqPen) && (Z[celli] > prc))
                        {
                             maxLiqPen = mag((posCells));
                        }
                    }
                }

                reduce(maxLiqPen, maxOp<scalar>());

            }           

        }

    }


    return max(maxLiqPen, 0);        
}


template<class CloudType>
Foam::scalar Foam::ReactingCloud<CloudType>::vaporPenetration
(
    label nozzlei,
    const volScalarField& Z,
    const scalar prc
) const
{

    typedef typename CloudType::kinematicCloudType kinematicCloudType;
        
    //scalar vapPen = 0.0;

    const InjectionModel<kinematicCloudType>& refInjector = this->injectors()[nozzlei];
    
    if(isA<ConeInjection<kinematicCloudType>>(refInjector))
    {

        const ConeInjection<kinematicCloudType>& refConeInjector =  dynamic_cast<const ConeInjection<kinematicCloudType>&>(refInjector);           

        vector posInjector = refConeInjector.position().value(0);
        vector dirInjection = normalised(refConeInjector.direction().value(0));

        scalar maxVapPen = -GREAT;

        forAll(Z, celli)
        {
            vector posCells = (Z.mesh().cellCentres()[celli] - posInjector);

            if(mag(posCells/mag(posCells) & dirInjection/mag(dirInjection)) > 0.98)
            {
                if((mag(posCells) > maxVapPen) && (Z[celli] > prc))
                {
                    maxVapPen = mag((posCells));
                }
            }
        }

        reduce(maxVapPen, maxOp<scalar>());

        return max(maxVapPen, 0);
    }
    
    return 0;


}

// ************************************************************************* //

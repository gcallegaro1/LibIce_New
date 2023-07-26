/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

#include "SprayParcel.H"
#include "IOstreams.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ParcelType>
const std::size_t Foam::SprayParcel<ParcelType>::sizeofFields_
(
    sizeof(SprayParcel<ParcelType>) - sizeof(ParcelType)
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ParcelType>
Foam::SprayParcel<ParcelType>::SprayParcel
(
    const polyMesh& mesh,
    Istream& is,
    bool readFields
)
:
    ParcelType(mesh, is, readFields),
    d0_(0.0),
    position0_(Zero),
    U0_(Zero),
    sigma_(0.0),
    mu_(0.0),
    liquidCore_(0.0),
    KHindex_(0.0),
    y_(0.0),
    yDot_(0.0),
    tc_(0.0),
    tcRT_(0.0),
    ms_(0.0),
    //injector_(1.0),
    tMom_(great),
    user_(0.0),
    tcEb_(0.0),
	Ri0_(0.0),
	Ur_(0.0, 0.0, 0.0),
	kbt_(0.0),
    eta0_(0.0), //GGG
    Ro0_(0.0) //GGG
    
{
    if (readFields)
    {
        if (is.format() == IOstream::ASCII)
        {
            d0_ = readScalar(is);
            is >> position0_;
            is >> U0_;
            sigma_ = readScalar(is);
            mu_ = readScalar(is);
            liquidCore_ = readScalar(is);
            KHindex_ = readScalar(is);
            y_ = readScalar(is);
            yDot_ = readScalar(is);
            tc_ = readScalar(is);
            tcRT_ = readScalar(is);
            ms_ = readScalar(is);
            //injector_ = readScalar(is);
            tMom_ = readScalar(is);
            user_ = readScalar(is);
            tcEb_ = readScalar(is);
            Ri0_ = readScalar(is);
            is >> Ur_;
            kbt_ = readScalar(is);
            eta0_ = readScalar(is); //GGG
            Ro0_ = readScalar(is); //GGG
        }
        else
        {
            is.read(reinterpret_cast<char*>(&d0_), sizeofFields_);
        }
    }

    // Check state of Istream
    is.check
    (
        "SprayParcel<ParcelType>::SprayParcel"
        "("
            "const polyMesh, "
            "Istream&, "
            "bool"
        ")"
    );
}


template<class ParcelType>
template<class CloudType>
void Foam::SprayParcel<ParcelType>::readFields(CloudType& c)
{
    ParcelType::readFields(c);
}


template<class ParcelType>
template<class CloudType, class CompositionType>
void Foam::SprayParcel<ParcelType>::readFields
(
    CloudType& c,
    const CompositionType& compModel
)
{
    bool write = c.size();

    ParcelType::readFields(c, compModel);

    IOField<scalar> d0(c.fieldIOobject("d0", IOobject::MUST_READ), write);
    c.checkFieldIOobject(c, d0);

    IOField<vector> position0
    (
        c.fieldIOobject("position0", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, position0);

    IOField<vector> U0
    (
        c.fieldIOobject("U0", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, U0);

    IOField<scalar> sigma(c.fieldIOobject("sigma", IOobject::MUST_READ), write);
    c.checkFieldIOobject(c, sigma);

    IOField<scalar> mu(c.fieldIOobject("mu", IOobject::MUST_READ), write);
    c.checkFieldIOobject(c, mu);

    IOField<scalar> liquidCore
    (
        c.fieldIOobject("liquidCore", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, liquidCore);

    IOField<scalar> KHindex
    (
        c.fieldIOobject("KHindex", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, KHindex);

    IOField<scalar> y
    (
        c.fieldIOobject("y", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, y);

    IOField<scalar> yDot
    (
        c.fieldIOobject("yDot", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, yDot);

    IOField<scalar> tc
    (
        c.fieldIOobject("tc", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, tc);
    
    IOField<scalar> tcRT
    (
        c.fieldIOobject("tcRT", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, tcRT);

    IOField<scalar> ms
    (
        c.fieldIOobject("ms", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, ms);

/*
    IOField<scalar> injector
    (
        c.fieldIOobject("injector", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, injector);
*/

    IOField<scalar> tMom
    (
        c.fieldIOobject("tMom", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, tMom);

    IOField<scalar> user
    (
        c.fieldIOobject("user", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, user);

    IOField<scalar> tcEb
    (
        c.fieldIOobject("tcEb", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, tcEb);

    IOField<scalar> Ri0
    (
        c.fieldIOobject("Ri0", IOobject::MUST_READ),
		write
    );
    c.checkFieldIOobject(c, Ri0);

    IOField<vector> Ur
    (
        c.fieldIOobject("Ur", IOobject::MUST_READ),
		write
    );
    c.checkFieldIOobject(c, Ur);

    IOField<scalar> kbt
    (
        c.fieldIOobject("kbt", IOobject::MUST_READ),
		write
    );
    c.checkFieldIOobject(c, kbt);

    IOField<scalar> eta0 //GGG
    (
        c.fieldIOobject("eta0", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, eta0);

    IOField<scalar> Ro0 //GGG
    (
        c.fieldIOobject("Ro0", IOobject::MUST_READ),
        write
    );
    c.checkFieldIOobject(c, Ro0);


    label i = 0;
    forAllIter(typename Cloud<SprayParcel<ParcelType>>, c, iter)
    {
        SprayParcel<ParcelType>& p = iter();
        p.d0_ = d0[i];
        p.position0_ = position0[i];
        p.U0_ = U0[i];
        p.sigma_ = sigma[i];
        p.mu_ = mu[i];
        p.liquidCore_ = liquidCore[i];
        p.KHindex_ = KHindex[i];
        p.y_ = y[i];
        p.yDot_ = yDot[i];
        p.tc_ = tc[i];
        p.tcRT_ = tcRT[i];
        p.ms_ = ms[i];
        //p.injector_ = injector[i];
        p.tMom_ = tMom[i];
        p.user_ = user[i];
        p.tcEb_ = tcEb[i];
        p.Ri0_ = Ri0[i];
        p.Ur_ = Ur[i];
        p.kbt_ = kbt[i];
        p.eta0_ = eta0[i]; //GGG
        p.Ro0_ = Ro0[i]; //GGG
        i++;
    }
}


template<class ParcelType>
template<class CloudType>
void Foam::SprayParcel<ParcelType>::writeFields(const CloudType& c)
{
    ParcelType::writeFields(c);
}


template<class ParcelType>
template<class CloudType, class CompositionType>
void Foam::SprayParcel<ParcelType>::writeFields
(
    const CloudType& c,
    const CompositionType& compModel
)
{
    ParcelType::writeFields(c, compModel);

    label np = c.size();

    IOField<scalar> d0(c.fieldIOobject("d0", IOobject::NO_READ), np);
    IOField<vector> position0
    (
        c.fieldIOobject("position0", IOobject::NO_READ),
        np
    );
    IOField<vector> U0
    (
        c.fieldIOobject("U0", IOobject::NO_READ),
        np
    );
    IOField<scalar> sigma(c.fieldIOobject("sigma", IOobject::NO_READ), np);
    IOField<scalar> mu(c.fieldIOobject("mu", IOobject::NO_READ), np);
    IOField<scalar> liquidCore
    (
        c.fieldIOobject("liquidCore", IOobject::NO_READ),
        np
    );
    IOField<scalar> KHindex(c.fieldIOobject("KHindex", IOobject::NO_READ), np);
    IOField<scalar> y(c.fieldIOobject("y", IOobject::NO_READ), np);
    IOField<scalar> yDot(c.fieldIOobject("yDot", IOobject::NO_READ), np);
    IOField<scalar> tc(c.fieldIOobject("tc", IOobject::NO_READ), np);
    IOField<scalar> tcRT(c.fieldIOobject("tcRT", IOobject::NO_READ), np);
    IOField<scalar> ms(c.fieldIOobject("ms", IOobject::NO_READ), np);

    /*
    IOField<scalar> injector
    (
        c.fieldIOobject("injector", IOobject::NO_READ),
        np
    );
    */
    
    IOField<scalar> tMom(c.fieldIOobject("tMom", IOobject::NO_READ), np);
    IOField<scalar> user(c.fieldIOobject("user", IOobject::NO_READ), np);
    IOField<scalar> tcEb(c.fieldIOobject("tcEb", IOobject::NO_READ), np);

    IOField<scalar> Ri0(c.fieldIOobject("Ri0", IOobject::NO_READ), np);

    IOField<vector> Ur
    (
        c.fieldIOobject("Ur", IOobject::NO_READ),
        np
    );

    IOField<scalar> kbt(c.fieldIOobject("kbt", IOobject::NO_READ), np);

    IOField<scalar> eta0(c.fieldIOobject("eta0", IOobject::NO_READ), np); //GGG

    IOField<scalar> Ro0(c.fieldIOobject("Ro0", IOobject::NO_READ), np); //GGG

    label i = 0;
    forAllConstIter(typename Cloud<SprayParcel<ParcelType>>, c, iter)
    {
        const SprayParcel<ParcelType>& p = iter();
        d0[i] = p.d0_;
        position0[i] = p.position0_;
        U0[i] = p.U0_;
        sigma[i] = p.sigma_;
        mu[i] = p.mu_;
        liquidCore[i] = p.liquidCore_;
        KHindex[i] = p.KHindex_;
        y[i] = p.y_;
        yDot[i] = p.yDot_;
        tc[i] = p.tc_;
        tcRT[i] = p.tcRT_;
        ms[i] = p.ms_;
        //injector[i] = p.injector_;
        tMom[i] = p.tMom_;
        user[i] = p.user_;
        tcEb[i] = p.tcEb_;
        Ri0[i] = p.Ri0_;
        Ur[i] = p.Ur_;
        kbt[i] = p.kbt_;
        eta0[i] = p.eta0_; //GGG
        Ro0[i] = p.Ro0_; //GGG
        i++;
    }

    const bool write = np > 0;

    d0.write(write);
    position0.write(write);
    U0.write(write);
    sigma.write(write);
    mu.write(write);
    liquidCore.write(write);
    KHindex.write(write);
    y.write(write);
    yDot.write(write);
    tc.write(write);
    tcRT.write(write);
    ms.write(write);
    //injector.write(write);
    tMom.write(write);
    user.write(write);
    tcEb.write(write);
    Ri0.write(write);
    Ur.write(write);
    kbt.write(write);
    eta0.write(write); //GGG
    Ro0.write(write); //GGG

}


// * * * * * * * * * * * * * * * IOstream Operators  * * * * * * * * * * * * //

template<class ParcelType>
Foam::Ostream& Foam::operator<<
(
    Ostream& os,
    const SprayParcel<ParcelType>& p
)
{
    if (os.format() == IOstream::ASCII)
    {
        os  << static_cast<const ParcelType&>(p)
        << token::SPACE << p.d0()
        << token::SPACE << p.position0()
        << token::SPACE << p.U0()
        << token::SPACE << p.sigma()
        << token::SPACE << p.mu()
        << token::SPACE << p.liquidCore()
        << token::SPACE << p.KHindex()
        << token::SPACE << p.y()
        << token::SPACE << p.yDot()
        << token::SPACE << p.tc()
        << token::SPACE << p.tcRT()
        << token::SPACE << p.ms()
        //<< token::SPACE << p.injector()
        << token::SPACE << p.tMom()
        << token::SPACE << p.user()
        << token::SPACE << p.tcEb()
        << token::SPACE << p.user()
        << token::SPACE << p.Ri0()
        << token::SPACE << p.Ur()
        << token::SPACE << p.kbt()
        << token::SPACE << p.eta0() //GGG
        << token::SPACE << p.Ro0(); //GGG
        
    }
    else
    {
        os  << static_cast<const ParcelType&>(p);
        os.write
        (
            reinterpret_cast<const char*>(&p.d0_),
            SprayParcel<ParcelType>::sizeofFields_
        );
    }

    // Check state of Ostream
    os.check
    (
        "Ostream& operator<<(Ostream&, const SprayParcel<ParcelType>&)"
    );

    return os;
}


// ************************************************************************* //

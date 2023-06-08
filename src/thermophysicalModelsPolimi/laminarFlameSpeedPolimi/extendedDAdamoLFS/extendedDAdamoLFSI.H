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

\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

inline scalar extendedDAdamoLFS::SuRef
(
    scalar phi
) const
{
    if(uniformEqvr_)
    {
        phi = uniformEqvrValue_;
    }

    if (phi > SMALL)
    {
        scalar logphi = log(max(phiLimInf_, min(phiLimSup_,phi))); 
        
        scalar su0 = 0.0;
        forAll(a_, ii)
        {
            su0 += a_[ii] * pow(logphi, ii);
        }
        
        return su0;
    }
    else
    {
        return 0.0;
    }
}

inline scalar extendedDAdamoLFS::alphaCoef
(
    scalar phi
) const
{
    scalar logphi = log(max(phiLimInf_, min(phiLimSup_,phi)));
    
    scalar b = 0.0;
    forAll(b_, ii)
    {
        b += b_[ii] * pow(logphi, ii);
    }
    
    return b;
}

inline scalar extendedDAdamoLFS::betaCoef
(
    scalar phi
) const
{
    scalar logphi = log(max(phiLimInf_, min(phiLimSup_,phi)));
    
    scalar c = 0.0;
    forAll(c_, ii)
    {
        c += c_[ii] * pow(logphi, ii);
    }
    
    return c;
}
    
inline scalar extendedDAdamoLFS::TSF
(
    scalar p,
    scalar Tu,
    scalar phi
) const
{
    scalar TuLow =    interpolateXY(p, pRange_, TRangeLow_);
    scalar TuMedium = interpolateXY(p, pRange_, TRangeMedium_);
    scalar TuHigh =   interpolateXY(p, pRange_, TRangeHigh_);
    
    scalar mLow   = 0.0;
    scalar mMedium = 0.0;
    scalar mHigh = 0.0;
    
    scalar qLow   = 0.0;
    scalar qMedium = 0.0;
    scalar qHigh = 0.0;
    
    if (phi < phiLimInf_)
    {
        forAll(mlLow_, ii)
        {
            mLow += mlLow_[ii] * pow(phi, ii);
        }
        forAll(mlMedium_, ii)
        {
            mMedium += mlMedium_[ii] * pow(phi, ii);
        }
        forAll(mlHigh_, ii)
        {
            mHigh += mlHigh_[ii] * pow(phi, ii);
        }
        
        forAll(qlLow_, ii)
        {
            qLow += qlLow_[ii] * pow(phi, ii);
        }
        forAll(qlMedium_, ii)
        {
            qMedium += qlMedium_[ii] * pow(phi, ii);
        }
        forAll(qlHigh_, ii)
        {
            qHigh += qlHigh_[ii] * pow(phi, ii);
        }
    }
    else if (phi > phiLimSup_)
    {
        forAll(mrLow_, ii)
        {
            mLow += mrLow_[ii] * pow(phi, ii);
        }
        forAll(mrMedium_, ii)
        {
            mMedium += mrMedium_[ii] * pow(phi, ii);
        }
        forAll(mrHigh_, ii)
        {
            mHigh += mrHigh_[ii] * pow(phi, ii);
        }
        
        forAll(qrLow_, ii)
        {
            qLow += qrLow_[ii] * pow(phi, ii);
        }
        forAll(qrMedium_, ii)
        {
            qMedium += qrMedium_[ii] * pow(phi, ii);
        }
        forAll(qrHigh_, ii)
        {
            qHigh += qrHigh_[ii] * pow(phi, ii);
        }
    }
    else
    {
        return 1.0;
    }
    
    scalar TSFLow  =   mLow * (Tu/TRef_) + qLow;
    scalar TSFMedium = mMedium * (Tu/TRef_) + qMedium;
    scalar TSFHigh =   mHigh * (Tu/TRef_) + qHigh;
    
    return interpolateXY(Tu, scalarField(scalarList{TuLow, TuMedium, TuHigh}), scalarField(scalarList{TSFLow, TSFMedium, TSFHigh}));
}

inline scalar extendedDAdamoLFS::PSF
(
    scalar p,
    scalar phi
) const
{
    scalar blend = 0.0;
    scalar corr = 0.0;
    
    if(phi < phiLimInf_)
    {
        scalar phiDiff =  mag(phi - phiLimInf_);
        
        blend = 1.0 + m2_ * (p - pRef_)/pRef_ * phiDiff/mag(phiLimInf_ - extremeLean_);
        
        forAll(l_, ii)
        {
            corr += l_[ii] * pow(phiDiff, ii);
        }
        corr /= l_[0];
    }
    else if(phi > phiLimSup_)
    {
        scalar phiDiff =  mag(max(extremeRich_,phi) - phiLimSup_);
        
        blend = 1.0 + m1_ * (p - pRef_)/pRef_ * phiDiff/mag(extremeRich_ - phiLimSup_);
        
        forAll(r_, ii)
        {
            corr += r_[ii] * pow(phiDiff, ii);
        }
        corr /= r_[0];
    }
    else
    {
        blend = 1.0;
        corr = 1.0;
    }
    
    return blend*corr;
}
    
inline scalar extendedDAdamoLFS::blendCoef
(
    scalar p,
    scalar Tu,
    scalar phi
) const
{
    if (phi < phiLimInf_)
    {
        return (TSF(p, Tu, phi)*TWLean_ + PSF(p,phi)*pWLean_)/(TWLean_ + pWLean_);
    }
    else if (phi > phiLimSup_)
    {
        return (TSF(p, Tu, phi)*TWRich_ + PSF(p,phi)*pWRich_)/(TWRich_ + pWRich_);
    }
    else
    {
        return 1.0;
    }
}

inline scalar extendedDAdamoLFS::Su0pTphi
(
    scalar p,
    scalar Tu,
    scalar phi,
    scalar Yres
) const
{
    if (phi < phiLimInf_)
    {
        if (not leanExtension_)
        {
            FatalErrorIn("extendedDAdamoLFS::Su0pTphi(scalar p, scalar Tu, scalar phi, scalar Yred)")
            << "Encountered phi value in ultra lean region, while lean extension was not active."
            << " (phi: " << phi << " phiLimInf: " << phiLimInf_ << ")"
            << abort(FatalError);
        }
        
        return 
            1e-2 *
            SuRef(phiLimInf_) *
            pow((Tu/T0_), alphaCoef(phiLimInf_)) *
            pow((p/p0_), betaCoef(phiLimInf_)) *
            (1 - f_*Yres) *
            blendCoef(p, Tu, phi);
    }
    else if (phi > phiLimSup_)
    {
        if (not richExtension_)
        {
            FatalErrorIn("extendedDAdamoLFS::Su0pTphi(scalar p, scalar Tu, scalar phi, scalar Yred)")
            << "Encountered phi value in ultra rich region, while rich extension was not active."
            << " (phi: " << phi << " phiLimSup: " << phiLimSup_ << ")"
            << abort(FatalError);
        }
        
        return 
            1e-2 *
            SuRef(phiLimSup_) *
            pow((Tu/T0_), alphaCoef(phiLimSup_)) *
            pow((p/p0_), betaCoef(phiLimSup_)) *
            (1 - f_*Yres) *
            blendCoef(p, Tu, phi);
    }
    else
    {
        return
            1e-2 *
            SuRef(phi) *
            pow((Tu/T0_), alphaCoef(phi)) *
            pow((p/p0_), betaCoef(phi)) *
            (1 - f_*Yres);
    }
    
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

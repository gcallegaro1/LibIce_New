/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "engineCamlessValve0D.H"
#include "splitCycleFunctions.H"
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

void Foam::engineCamlessValve0D::update()
{
    
    //Info << "engineCamlessValve0D::update(), isClosed = " << isClosed_ << endl;
    
    if(engineTime_.pistonHeadDistance() > HPistonOpen_ && isClosed_== true && !actuating_)   // prima era !isClosed
    {
        
        Info << "VALVE IS OPENING" << endl;

        tInit_ = engineTime_.value();
        curValveTime_ = tInit_;
        
        isClosed_ = false;
        actuating_ = true;
    }
    
    if(engineTime_.pistonHeadDistance() < HPistonOpen_)
    {
        actuating_ = false;
    }
    
       
    if(!isClosed_)
    {
        
        Info << "initial servo-valve lift" << hServoValve_ << endl;
        Info << "initial valve lift" << hValve_ << endl;

        scalar nSteps = 1;
        scalar dtInt = engineTime_.deltaTValue()/nSteps;
 
        for(label kk = 0; kk < nSteps; kk++)    // rimesso il ciclo for
        {
      
            scalarField yStart(4);

            yStart[0] = max(hServoValve_, 0);
            yStart[1] = hValve_;
            yStart[2] = valveVelocity_;
            yStart[3] = valveP_;
            
            scalarField dyStart(4);

            scalar dtEst = dtInt;

            odeSolver_->relTol() = 1e-2;
            //odeSolver_->maxSteps() = 1000000;

            odeSolver_->solve(curValveTime_, curValveTime_ + dtInt, yStart, 0, dtEst);
                            
            curValveTime_ = curValveTime_ + dtInt;
            
            // does not move the hydraulic piston until the displacement is positive
            if ((curValveTime_-tInit_) >= delta_ && yStart[1] < 0) 
            {
                yStart[1] = 0; 
                yStart[2] = 0;
            } 
                        
            hServoValve_ = yStart[0];  
            hValve_ = yStart[1];
            valveVelocity_ = yStart[2];
            valveP_ = yStart[3];
            
            //Info << "valve, t = " << curValveTime_ << ", hServoValve_ = " << hServoValve_ << endl;
            //Info << "valve, t = " << curValveTime_ << ", hValve_ = " << hValve_ << endl;
            //Info << "valve, t = " << curValveTime_ << ", valveVelocity_ = " << valveVelocity_ << endl;
            //Info << "valve, t = " << curValveTime_ << ", valveP_ = " << valveP_ << endl;            
        }

        Info << "final servo-valve lift" << hServoValve_ << endl;
        Info << "final valve lift" << hValve_ << endl;

        if(hValve_ < SMALL && curValveTime_ - tInit_ > Ta_)  // qui c'era solo hServoValve_ < SMALL
        {
            isClosed_ = true;  // questo era commentato
        }      
        
        valveSummary_ << engineTime_.value() << "\t" << hServoValve_ << "\t" << hValve_ << "\t" << valveVelocity_ << "\t" << valveP_ << endl;   
    }                    
}

void Foam::engineCamlessValve0D::derivatives 
(
	const scalar x,   
	const scalarField& y,
	const label li,
	scalarField& dydx
) const
{
    
    if ( x <= tInit_ + delta_ )
    {
        derivatives1(x, y, li, dydx);	
    }
    else if ( x > tInit_ + delta_ && x <= tInit_ + delta_ + Ta_ )
    {
         derivatives2(x, y, li, dydx);
	}
	else if (x > tInit_ + delta_ + Ta_ && y[0] >= 0)
	{
	    derivatives3(x, y, li, dydx);			
	}
    else if (x > tInit_ + delta_ + Ta_ && y[0] < 0 && y[1] >= 0)
	{
	    derivatives4(x, y, li, dydx);			
	}
    else 
    {
        derivatives5(x,y,li,dydx);
    }
}

void Foam::engineCamlessValve0D::jacobian
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    if ( x <= tInit_ + delta_ )
    {
        jacobian1(x, y, li, dfdx, dfdy);	
    }
    else if ( x > tInit_ + delta_ && x <= tInit_ + delta_ + Ta_ )
    {
	    jacobian2(x, y, li, dfdx, dfdy);
	}
	else if (x > tInit_ + delta_ + Ta_ && y[0] >= 0)
	{
	    jacobian3(x, y, li, dfdx, dfdy);			
	}
    else if (x > tInit_ + delta_ + Ta_ && y[0] < 0 && y[1] >= 0)
	{
	    jacobian4(x, y, li, dfdx, dfdy);			
	}
    else 
    {
        jacobian5(x, y, li, dfdx, dfdy);
    }
}

void Foam::engineCamlessValve0D::derivatives1  
(
	const scalar x,  
	const scalarField& y,
	const label li,
	scalarField& dydx
) const
{
	dydx[0] = 0;
    dydx[1] = 0;
    dydx[2] = 0;
    dydx[3] = 0;
}

void Foam::engineCamlessValve0D::derivatives2 
(
	const scalar x,  
	const scalarField& y,
    const label li,
	scalarField& dydx
) const
{	
    scalar sL = lowPressureActivationLaw(y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw(y[0], sHOn_, sHOff_);

    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2.0 * rho_ * mag(Ph_ - y[3]) ) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2.0 * rho_ * mag(y[3] - Pl_) ) * sign(y[3] - Pl_);

    dydx[0] = -(1.0/tauOn_) * (y[0] - 1);
    dydx[1] = y[2];      
    dydx[2] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );
    dydx[3] = (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]);

    //Info << "derivatives2: tempo = " << x << ", y[0] = " <<  y[0] << ", y[1] = " <<  y[1] << ", y[2] = " <<  y[2] << ", T1 = " <<  -K_ * y[1] << ", T2 = " << - C_ * y[2] << ", T3 = " << - Fpreload_ << ", T4 = " <<  Ap_ * y[3] << ", sL = " <<  sL << ", sH = " <<  sH << ", dydx[2] = " <<  dydx[2] << endl;
}

void Foam::engineCamlessValve0D::derivatives3 
(
	const scalar x,  
	const scalarField& y,
    const label li,
	scalarField& dydx
) const
{	
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);

    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2.0 * rho_ * mag(Ph_ - y[3]) ) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2.0 * rho_ * mag(y[3] - Pl_) ) * sign(y[3] - Pl_);

    dydx[0] = -(1.0/tauOff_);
    dydx[1] = y[2];
    dydx[2] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );
    dydx[3] = (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]); 
}

void Foam::engineCamlessValve0D::derivatives4 
(
	const scalar x,  
	const scalarField& y,
    const label li,
	scalarField& dydx
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
	
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dydx[0] = 0;
    dydx[1] = y[2];
    dydx[2] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );
    dydx[3] = (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]); 
}

void Foam::engineCamlessValve0D::derivatives5 
(
	const scalar x,  
	const scalarField& y,
    const label li,
	scalarField& dydx
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);

    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dydx[0] = 0;
    dydx[1] = y[2];
    dydx[2] = (1.0/ m_) * (-Fpreload_ + Ap_ * y[3]);
    dydx[3] = (Eb_ / rho_) * (1.0/ Vpd_) * (mdot_h - mdot_l); 
}

void Foam::engineCamlessValve0D::jacobian1
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
    
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dfdx[0] = 0.0;
    dfdx[1] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );      
dfdx[2] = -1.0 * ( rho_ * Ap_ * y[2] / sqr(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[2] - C_ * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + Ap_ * (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) );  
 dfdx[3] = -1.0 * Eb_ * Ap_ * y[2] * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) ) + ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * ( (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) ) -1.0 * (Eb_ * Ap_ / (Vpd_ + Ap_ * y[1]) ) * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ); 

	dfdy(0, 0) = 0.0;
    dfdy(0, 1) = 0.0;
    dfdy(0, 2) = 0.0;
    dfdy(0, 3) = 0.0;

	dfdy(1, 0) = 0.0;
    dfdy(1, 1) = 0.0;
    dfdy(1, 2) = 0.0;
    dfdy(1, 3) = 0.0;

	dfdy(2, 0) = 0.0;
    dfdy(2, 1) = 0.0;
    dfdy(2, 2) = 0.0;
    dfdy(2, 3) = 0.0;

	dfdy(3, 0) = 0.0;
    dfdy(3, 1) = 0.0;
    dfdy(3, 2) = 0.0;
    dfdy(3, 3) = 0.0;
}

void Foam::engineCamlessValve0D::jacobian2
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
    
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dfdx[0] = 0.0;
    dfdx[1] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );      
    dfdx[2] = -1.0 * ( rho_ * Ap_ * y[2] / sqr(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[2] - C_ * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + Ap_ * (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) );  
    dfdx[3] = -1.0 * Eb_ * Ap_ * y[2] * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) ) + ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * ( (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) ) -1.0 * (Eb_ * Ap_ / (Vpd_ + Ap_ * y[1]) ) * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ); 

    dfdy(0, 0) = -(1.0/tauOn_);
    dfdx[1] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );      
    dfdx[2] = -1.0 * ( rho_ * Ap_ * y[2] / sqr(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[2] - C_ * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + Ap_ * (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) );  
    dfdx[3] = -1.0 * Eb_ * Ap_ * y[2] * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) ) + ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * ( (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) ) -1.0 * (Eb_ * Ap_ / (Vpd_ + Ap_ * y[1]) ) * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ); 

	dfdy(1, 0) = 0.0;
    dfdy(1, 1) = 0.0;
    dfdy(1, 2) = 1.0;
    dfdy(1, 3) = 0.0;

	dfdy(2, 0) = 0.0;
    dfdy(2, 1) = ( -K_ / (m_ + rho_ * Ap_ * y[1]) ) + (rho_ * Ap_) * (K_ * y[1] + C_ * y[2] + Fpreload_ - Ap_ * y[3]) / ( sqr(m_ + rho_ * Ap_ * y[1]) ) ;
    dfdy(2, 2) = -C_ / (m_ + rho_ * Ap_ * y[1]);
    dfdy(2, 3) = Ap_ / (m_ + rho_ * Ap_ * y[1]);

	dfdy(3, 0) = 0.0;
    dfdy(3, 1) = -1.0 * (Eb_ * Ap_) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) );
    dfdy(3, 2) = -1.0 * (Eb_ * Ap_) / (Vpd_ + Ap_ * y[1]) ;
    dfdy(3, 3) = ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) );
}

void Foam::engineCamlessValve0D::jacobian3
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
    
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dfdx[0] = 0.0;
    dfdx[1] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );      
    dfdx[2] = -1.0 * ( rho_ * Ap_ * y[2] / sqr(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[2] - C_ * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + Ap_ * (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) );  
    dfdx[3] = -1.0 * Eb_ * Ap_ * y[2] * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) ) + ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * ( (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) ) -1.0 * (Eb_ * Ap_ / (Vpd_ + Ap_ * y[1]) ) * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ); 

    dfdy(0, 0) = 0.0;
    dfdy(0, 1) = 0.0;
    dfdy(0, 2) = 0.0;
    dfdy(0, 3) = 0.0;

	dfdy(1, 0) = 0.0;
    dfdy(1, 1) = 0.0;
    dfdy(1, 2) = 1.0;
    dfdy(1, 3) = 0.0;

	dfdy(2, 0) = 0.0;
    dfdy(2, 1) = ( -K_ / (m_ + rho_ * Ap_ * y[1]) ) + (rho_ * Ap_) * (K_ * y[1] + C_ * y[2] + Fpreload_ - Ap_ * y[3]) / ( sqr(m_ + rho_ * Ap_ * y[1]) ) ;
    dfdy(2, 2) = -C_ / (m_ + rho_ * Ap_ * y[1]);
    dfdy(2, 3) = Ap_ / (m_ + rho_ * Ap_ * y[1]);

	dfdy(3, 0) = 0.0;
    dfdy(3, 1) = -1.0 * (Eb_ * Ap_) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) );
    dfdy(3, 2) = -1.0 * (Eb_ * Ap_) / (Vpd_ + Ap_ * y[1]) ;
    dfdy(3, 3) = ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) );
}

void Foam::engineCamlessValve0D::jacobian4
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
    
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dfdx[0] = 0.0;
    dfdx[1] = ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] );      
    dfdx[2] = -1.0 * ( rho_ * Ap_ * y[2] / sqr(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[2] - C_ * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ) + Ap_ * (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) );  
    dfdx[3] = -1.0 * Eb_ * Ap_ * y[2] * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) ) + ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * ( (Eb_ / rho_) * ( 1.0/( Vpd_ + Ap_ * y[1]) ) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) ) -1.0 * (Eb_ * Ap_ / (Vpd_ + Ap_ * y[1]) ) * ( 1.0 /(m_ + rho_ * Ap_ * y[1]) ) * ( -K_ * y[1] - C_ * y[2] - Fpreload_ + Ap_ * y[3] ); 

    dfdy(0, 0) = 0.0;
    dfdy(0, 1) = 0.0;
    dfdy(0, 2) = 0.0;
    dfdy(0, 3) = 0.0;

	dfdy(1, 0) = 0.0;
    dfdy(1, 1) = 0.0;
    dfdy(1, 2) = 1.0;
    dfdy(1, 3) = 0.0;

	dfdy(2, 0) = 0.0;
    dfdy(2, 1) = ( -K_ / (m_ + rho_ * Ap_ * y[1]) ) + (rho_ * Ap_) * (K_ * y[1] + C_ * y[2] + Fpreload_ - Ap_ * y[3]) / ( sqr(m_ + rho_ * Ap_ * y[1]) ) ;
    dfdy(2, 2) = -C_ / (m_ + rho_ * Ap_ * y[1]);
    dfdy(2, 3) = Ap_ / (m_ + rho_ * Ap_ * y[1]);

	dfdy(3, 0) = 0.0;
    dfdy(3, 1) = -1.0 * (Eb_ * Ap_) * (mdot_h - mdot_l - rho_ * Ap_ * y[2]) / ( rho_ * sqr(Vpd_ + Ap_ * y[1]) );
    dfdy(3, 2) = -1.0 * (Eb_ * Ap_) / (Vpd_ + Ap_ * y[1]) ;
    dfdy(3, 3) = ( Eb_ / (Vpd_ + Ap_ * y[1]) ) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) );

}

void Foam::engineCamlessValve0D::jacobian5
(
	const scalar x,
	const scalarField& y,
    const label li,
	scalarField& dfdx,
	scalarSquareMatrix& dfdy
) const
{
    scalar sL = lowPressureActivationLaw (y[0], sLOn_, sLOff_);
    scalar sH = highPressureActivationLaw (y[0], sHOn_, sHOff_);
    
    scalar mdot_h = CdH_ * A0h_ * sH * sqrt(2 * rho_ * mag(Ph_ - y[3])) * sign(Ph_ - y[3]);
    scalar mdot_l = CdL_ * A0l_ * sL * sqrt(2 * rho_ * mag(y[3] - Pl_)) * sign(y[3] - Pl_);

    dfdx[0] = 0.0;
    dfdx[1] = (1.0/ m_ ) * (-Fpreload_ + Ap_ * y[3]);    
    dfdx[2] = (Ap_ / m_) * (Eb_ / rho_) * (1.0/ Vpd_) * (mdot_h - mdot_l);
    dfdx[3] = (Eb_ / Vpd_) * ( (-1.0 * A0h_ * CdH_ * sH) / sqrt(2.0 * rho_ * mag(Ph_ - y[3])) - (1.0 * A0l_ * CdL_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) ) * (Eb_ / rho_) * (1.0/ Vpd_) * (mdot_h - mdot_l);

	dfdy(0, 0) = 0.0;
    dfdy(0, 1) = 0.0;
    dfdy(0, 2) = 0.0;
    dfdy(0, 3) = 0.0;

	dfdy(1, 0) = 0.0;
    dfdy(1, 1) = 0.0;
    dfdy(1, 2) = 1.0;
    dfdy(1, 3) = 0.0;

	dfdy(2, 0) = 0.0;
    dfdy(2, 1) = 0.0;
    dfdy(2, 2) = 0.0;
    dfdy(2, 3) = Ap_ / m_;

	dfdy(3, 0) = 0.0;
    dfdy(3, 1) = 0.0;
    dfdy(3, 2) = 0.0;
    dfdy(3, 3) = ( Eb_ / (rho_ * Vpd_) ) * ( (-1.0 * A0h_ * CdH_ * rho_ * sH) / sqrt(2.0 * rho_ * mag(y[3] -Ph_)) - (1.0 * A0l_ * CdL_ * rho_ * sL) / sqrt(2.0 * rho_ * mag(y[3] -Pl_)) );

}
  
scalar Foam::engineCamlessValve0D::lowPressureActivationLaw   // cambiato i valori perchè erano sbagliati
(
    const scalar hServoValve,
    const scalar sLOn,   
    const scalar sLOff
    ) const
{    
    if ( hServoValve <= sLOn )
    {
        return 1.0;	
    }
    else if ( hServoValve >  sLOn && hServoValve < sLOff )
    {
        return 1.0 - ( 1.0 / (sLOff - sLOn)) * (hServoValve - sLOn);
    }
    else 
    {	
        return 0;		
    }
}

scalar Foam::engineCamlessValve0D::highPressureActivationLaw  // cambiato i valori perchè erano sbagliati
(
    const scalar hServoValve,
    const scalar sHOn,   
    const scalar sHOff
) const
{ 
    if ( hServoValve <= sHOff )
    {
        return 0;	
    }
    else if ( hServoValve > sHOff && hServoValve < sHOn )
    {
        return ( 1.0 / (sHOn - sHOff)) * (hServoValve - sHOff);
    }
    else 
    {
        return 1;			
    }
}

// ************************************************************************* //

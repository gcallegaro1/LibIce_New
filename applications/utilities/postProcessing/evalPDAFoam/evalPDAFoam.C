// The FOAM Project // File: evalSprayFoam.C
/*
-------------------------------------------------------------------------------
 =========         | Application
 \\      /         |
  \\    /          | Name:   evapSprayFoam
   \\  /           | Family: CFD Engine
    \\/            |
    F ield         | FOAM version: 2.2
    O peration     |
    A and          | Copyright (C) 1991-2000 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
APPLICATION
    evalSprayFoam

DESCRIPTION
    create Matlab file for certain spray data

AUTHOR
    Niklas Nordin.

-------------------------------------------------------------------------------
*/

#include "fvCFD.H"
#include "argList.H"
#include "timeSelector.H"
#include "ReadFields.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "uniformDimensionedFields.H"

#include "Cloud.H"
#include "passiveParticle.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{

#   include "setRootCase.H"
#   include "createTime.H"
    Foam::instantList timeDirs = Foam::timeSelector::select0(runTime, args);
#   include "createMesh.H"
    mesh.weights();
#   include "createFields.H"

    word postProcDir = "Matlab";
    mkDir(args.rootPath()/args.caseName()/postProcDir);

    fileName d10("d10");
    fileName d32("d32");  
    fileName vel("vel");

    fileName velx("velx");
    fileName vely("vely");
    fileName velz("velz");

    OFstream matlabFiled10(args.path()/postProcDir/d10);
    OFstream matlabFiled32(args.path()/postProcDir/d32);
    OFstream matlabFilevel(args.path()/postProcDir/vel);
    OFstream matlabFilevelx(args.path()/postProcDir/velx);
    OFstream matlabFilevely(args.path()/postProcDir/vely);
    OFstream matlabFilevelz(args.path()/postProcDir/velz);

    matlabFiled10.setf(ios_base::scientific, ios_base::floatfield);
    matlabFiled32.setf(ios_base::scientific, ios_base::floatfield);
    matlabFilevel.setf(ios_base::scientific, ios_base::floatfield);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // get the available time-steps
    instantList Times = runTime.times();

#   include "checkTimeOptions.H"

    IOobjectList sprayObjects(runTime, runTime.timeName(), "lagrangian");

    forAll(timeDirs, timei)
    {
        runTime.setTime(timeDirs[timei], timei);

        if (runTime.value() >= tStart)
        {

            mesh.readUpdate();
            
            Info << "Time = " << runTime.value() << endl;

            IOobject lagrangianHeader
            (
                "positions",
                runTime.timeName(),
                "lagrangian/sprayCloud",
                mesh,
                IOobject::NO_READ
            );
           
            if (lagrangianHeader.typeHeaderOk<Cloud<passiveParticle>>(true))
            {

                Cloud<passiveParticle> *sprayPtr = new Cloud<passiveParticle>
                (
                    mesh,"sprayCloud" ,false
                );



                IOobject fieldU
                (
                    "U",
                    runTime.timeName(),
                    "lagrangian/sprayCloud",
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );
                
                IOobject fieldd
                (
                    "d",
                    runTime.timeName(),
                    "lagrangian/sprayCloud",
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                IOobject fieldm
                (
                    "mass0",
                    runTime.timeName(),
                    "lagrangian/sprayCloud",
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                IOobject fieldT
                (
                    "T",
                    runTime.timeName(),
                    "lagrangian/sprayCloud",
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                IOobject fieldrho
                (
                    "rho",
                    runTime.timeName(),
                    "lagrangian/sprayCloud",
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                IOField<vector> vf(fieldU);
                IOField<scalar> sfd(fieldd);
                IOField<scalar> sfm(fieldm);
                IOField<scalar> sfT(fieldT);
                IOField<vector> xp(fieldU);
                IOField<scalar> sfrho(fieldrho);
		
                matlabFiled10 << runTime.value() << "\t";
                matlabFiled32 << runTime.value() << "\t";
		        matlabFilevel << runTime.value() << "\t";

		        matlabFilevelx  << runTime.value() << "\t";
		        matlabFilevely  << runTime.value() << "\t";
		        matlabFilevelz  << runTime.value() << "\t";

                forAll(pdaPoints, i)
                {
                    label n = 0;
                    scalar d3 = 0.0;
                    scalar d2 = 0.0;
                    scalar d10 =0.0;
		            scalar Npvel =0.0;


		            scalar Npvelx =0.0;
		            scalar Npvely =0.0;
		            scalar Npvelz =0.0;
		    
		            scalar totNp = 0.0;		    

                    forAllConstIter(Cloud<passiveParticle>, *sprayPtr, pIter)
                    {
                        vector p = pIter().position();
			            scalar x = p[0];
			            scalar y = p[1];
			            scalar z = p[2];
			            scalar dist = mag(p-pdaPoints[i]);			             

                        if (dist < probeRadius)                        
			            {

                            scalar rho = sfrho[n];
                            scalar d = sfd[n];
				            scalar vel = vf[n][2];	

                            scalar vx = vf[n][0];
                            scalar vy = vf[n][1];
                            scalar vz = vf[n][2];
				            
                            scalar md = rho*M_PI*::pow(d, 3.0)/6.0;
                            scalar Np = sfm[n]/md;
				            d10 += Np*d;
				            Npvel +=Np*vel;

				            Npvelx +=Np*vx;
				            Npvely +=Np*vy;
				            Npvelz +=Np*vz;

				            totNp += Np;
                            scalar d2Np = Np*d*d;
                            d3 += d2Np*d;
                            d2 += d2Np;
                        }
                        n++;
                    }
                    scalar d32 = d3;
		
                    if (d2 < SMALL)
                    {
                        d32 = 0.0;
                    }
                    else
                    {
                        d32 /= d2;
                    }

                    if (d10 < SMALL)
                    {
                        d10 = 0.0;
                    }
                    else
                    {
                        d10 /= totNp;
                    }

                 
 			        if (Npvel < SMALL)
                    {
                        Npvel = 0.0;
                        Npvelx = 0.0;
                        Npvely = 0.0;
                        Npvelz = 0.0;
                    }
                    else
                    {
                        Npvel /= totNp;
                        Npvelx /= totNp;
                        Npvely /= totNp;
                        Npvelz /= totNp;
                    }

                    matlabFiled32 << d32 << "\t";
                    matlabFiled10 << d10 << "\t";
		            matlabFilevel << Npvel << "\t";

		            matlabFilevelx << Npvelx << "\t";
		            matlabFilevely << Npvely << "\t";
		            matlabFilevelz << Npvelz << "\t";
                    
                    Info << "Sampled " << totNp << " droplets in this time-step" << endl;

                }


                matlabFiled32 << endl;
                matlabFiled10 << endl;
		        matlabFilevel << endl;

		        matlabFilevelx << endl;
		        matlabFilevely << endl;
		        matlabFilevelz << endl;
                
            }

        }
    
        
    }

    Info << "\n end\n"; 

    return(0);
}


// ************************************************************************* //

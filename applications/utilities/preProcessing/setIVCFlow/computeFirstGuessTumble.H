// Computing shape parameters
Info << "Computing first-guess tumble flow-field" << endl;
{
    forAll(mesh.C(), celli)
    {
        vector cCelli = mesh.C()[celli];
        scalar rCelli = ::pow(sqr(cCelli.x()) + sqr(cCelli.y()), 0.5);
        scalar dimCharCelli = ::pow(mesh.V()[celli], 1.0/3.0);
        
        if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
        {
            vector c = cCelli - tumbleCenter;
            scalar r = ::pow(sqr(c & xTtum) + sqr(c & yTtum), 0.5);
            
            scalar H = 0.0;
            scalar W = 0.0;
            
            if (!useSimplifiedGeometryForTumble)
            {
                // Computing H:
                scalar yMax(0.0);
                scalar yMin(0.0);
                
                if (rCelli >= pistonRadius)
                {
                    yMin = creviceMaxZ;
                }
                else
                {
                    bool isFound = false;
                    forAll(pistonPatches, patchi)   //Searching yMin on piston patches under cell
                    {
                        word patchName = pistonPatches[patchi];
                        label patchID = mesh.boundaryMesh().findPatchID(patchName);
                        
                        forAll(mesh.boundaryMesh()[patchID], facei)
                        {
                            vector cFacei = mesh.boundary()[patchID].Cf()[facei];
                            if (
                                (((cCelli - cFacei) & xTtum) < dimCharCelli)
                                &&
                                (((cCelli - cFacei) & zTtum) < dimCharCelli)
                            )
                            {
                                yMin = min(yMin, (cFacei & yTtum));
                                isFound = 1;
                                break;
                            }
                        }
                        
                        if (isFound)
                        {
                            break;
                        }
                    }
                    
                    if (!isFound)
                    {
                        Info << "WARNING, yMin NOT FOUND for cell " << celli << " ! "
                        << endl
                        << "Skipping this cell for computation of Uref."
                        << endl;
                        
                        break;
                    }
                }
                
                bool isFound = false;
                forAll(headPatches, patchi)         //Searching yMin on cylinder head patches over cell
                {
                    word patchName = headPatches[patchi];
                    label patchID = mesh.boundaryMesh().findPatchID(patchName);
                    
                    forAll(mesh.boundaryMesh()[patchID], facei)
                    {
                        vector cFacei = mesh.boundary()[patchID].Cf()[facei];
                        if (
                            (((cCelli - cFacei) & xTtum) < dimCharCelli)
                            &&
                            (((cCelli - cFacei) & zTtum) < dimCharCelli)
                        )
                        {
                            yMax = max(yMax, (cFacei & yTtum));
                            isFound = 1;
                            break;
                        }
                    }
                    
                    if (isFound)
                    {
                        break;
                    }
                }
                
                if (!isFound)
                {
                    Info << "WARNING, yMax NOT FOUND for cell " << celli << " ! "
                    << endl
                    << "Skipping this cell for computation of Uref."
                    << endl;
                    
                    break;
                }
                
                H = yMax - yMin;
            }
            else
            {
//                 H = maxZliner - minZpiston;
                H = maxZhead - minZpiston;
            }
            
            // Computing W:
//             W = 2.0 * ::sqrt(::max(sqr(cylinderRadius) - sqr(c & zTtum), SMALL));
            
            scalar R = ::sqrt(sqr(H/2.0) + sqr(cylinderRadius));    //Sbagliato, da correggere
            scalar PhiXY = radialShapeFunc(R, r, betaTumble);
            scalar PhiZ = tumbAxialShapeFunc(cylinderRadius, (c & zTtum) ,alphaTumble);
            vector tanDir = computeTumbleTanDir(c, xTtum, yTtum, zTtum, bore.value(), H);
            
            PhiX[celli] = PhiXY * PhiZ * tanDir.x();
            PhiY[celli] = PhiXY * PhiZ * tanDir.y();
            
//             PhiX[celli] = -2.0*(1.0 - sqr((c & zTtum)/cylinderRadius))* (c & yTtum)/H;
            //             PhiY[celli] = 2.0*(1.0 - sqr((c & zTtum)/cylinderRadius))* (c & xTtum)/W * (H/W);
//             PhiY[celli] = 2.0*(1.0 - sqr((c & zTtum)/cylinderRadius))* (c & xTtum)/(2.0*cylinderRadius) * (H/(2.0*cylinderRadius));
            
            A += (-PhiX[celli]*(c & yTtum) + PhiY[celli]*(c & xTtum)) * mesh.V()[celli];
            B += sqr(r) * mesh.V()[celli];
        }
    }
}

scalar Uref = tumbleRPMRatio.value() * (B/A) * (rpm/60.0*2.0*constant::mathematical::pi).value();
Info << "Uref = " << Uref << " [m/s] " << endl;

//Create first guess field:
Info << "Initializing first guess tumble flow-field" << endl;

forAll(mesh.C(), celli)
{
    vector cCelli = mesh.C()[celli];
    scalar rCelli = ::pow(sqr(cCelli.x()) + sqr(cCelli.y()), 0.5);

    if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
    {                    
        Utum[celli] = Uref * 
        (PhiX[celli]*xTtum + PhiY[celli]*yTtum);
    }
}

// Set zero tumble velocity at cells close to boundary (Used to increase stability)
if (engineGeometry.subDict("tumbleDict").lookupOrDefault<Switch>("zeroVelocityAtWalls", false))
{
    forAll(mesh.boundary(), patchi)
    {
        if (isA<wallFvPatch>(mesh.boundary()[patchi]))
        {
            forAll(mesh.boundary()[patchi], facei)
            {
                label celli = mesh.boundary()[patchi].faceCells()[facei];
                Utum[celli] = vector(0, 0, 0);
            }
        }
    }
}

//Checking tumble ratio:
{
    scalar newTumbRat = computeTumbRatio(mesh, xTtum, yTtum, tumbleCenter, zTtum, pistonRadius, creviceMaxZ, Utum, rpm.value(), computeTumbleOnPlane);
    Info << "Tumble ratio: " << newTumbRat << endl;
}

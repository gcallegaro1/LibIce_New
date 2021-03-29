
vector zAxis(0.0,0.0,-1.0);

vector xAxis(-1.0,0.0,0.0);

tensor T(tensor::I);

T = rotationTensor(cylinderAxis, zAxis);

oldPoints = transform(T, oldPoints);

combinedSurf.movePoints
(
	oldPoints
);

/*
//orient the STL as the X axis - experimental
Info << "Calculate normal for rotation over z... " << endl;

vector patchToOrientVec = calcPatchNormal(combinedSurf,orientPatchAsX);

tensor T2(tensor::I);

T2 = 

	 patchToOrientVec.x(), patchToOrientVec.y(), 0.0,
	-patchToOrientVec.y(), patchToOrientVec.x(), 0.0,
	 0.0,                  0.0,                  1.0; 

oldPoints = transform(T2, oldPoints);

combinedSurf.movePoints
(
	oldPoints
);
*/

if(convertToMeters != 1.0)
{
	// scale STL
	combinedSurf.scalePoints
	(
		convertToMeters
	);
}

// implicit conversion from triSurface to faceList (see class primitivePatch)
List<labelledTri> labelledCombSurfNew(combinedSurf);

labelledCombSurf= labelledCombSurfNew;

combinedSurf.write(runTime.constant()/"triSurface"/outFileName); 	

Info<< "STL geometry rotated and scaled ... \n" << endl;

Info << endl;


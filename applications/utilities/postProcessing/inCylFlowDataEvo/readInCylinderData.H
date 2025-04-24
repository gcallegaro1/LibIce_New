dictionary inCylinderFlowData
(
	runTime.engineDict().subDict("inCylinderFlowData")
);

vector pistonCentre
(
	inCylinderFlowData.lookup("pistonCentre")
);

scalar swirlTol
(
	readScalar(inCylinderFlowData.lookup("swirlTol"))
);

scalar tumbleTol
(
	readScalar(inCylinderFlowData.lookup("tumbleTol"))	
);

word linerName
(
	runTime.engineDict().lookupOrDefault<word>("linerName","liner")
);

vector tumbleAxis
(
	inCylinderFlowData.lookup("tumbleAxis")
);

vector swirlAxis
(
	inCylinderFlowData.lookup("swirlAxis")
);

//- Cross tumble axis and tolerance

vector crossTumbleAxis = tumbleAxis ^ swirlAxis;
scalar crossTumbleTol = tumbleTol;

if(inCylinderFlowData.found("crossTumbleAxis"))
{
    vector readCrossTumbleAxis(inCylinderFlowData.lookup("crossTumbleAxis"));
    crossTumbleAxis = readCrossTumbleAxis;
    
    Info << "crossTumbleAxis read from inCylinderFlowData dicitionary as : " << crossTumbleAxis << endl;
}
else
{
    Info << "crossTumbleAxis calculated as cross product 'tumbleAxis ^ swirlAxis' : " << crossTumbleAxis << endl;
}

if(inCylinderFlowData.found("crossTumbleTol"))
{
    scalar readCrossTumbleTol(readScalar(inCylinderFlowData.lookup("crossTumbleTol")));
    crossTumbleTol = readCrossTumbleTol;
    
    Info << "crossTumbleTol read from inCylinderFlowData dicitionary as : " << crossTumbleTol << endl;
}
else
{
    Info << "crossTumbleTol imposed equal to tumbleTol : " << crossTumbleTol << endl;
}


//- Tumble centre

vector userTumbleCentre = pistonCentre;

if(inCylinderFlowData.found("tumbleCentre"))
{
    vector readTumbleCentre(inCylinderFlowData.lookup("tumbleCentre"));
    userTumbleCentre = readTumbleCentre;
    
    Info << "tumbleCentre read from inCylinderFlowData dicitionary as : " << userTumbleCentre << endl;
}
else
{
    Info << "tumbleCentre imposed equal to pistonCentre : " << userTumbleCentre << endl;
}


//- Swirl centre

vector userSwirlCentre = pistonCentre;

if(inCylinderFlowData.found("swirlCentre"))
{
    vector readSwirlCentre(inCylinderFlowData.lookup("swirlCentre"));
    userSwirlCentre = readSwirlCentre;
    
    Info << "swirlCentre read from inCylinderFlowData dicitionary as : " << userSwirlCentre << endl;
}
else
{
    Info << "swirlCentre imposed equal to pistonCentre : " << userSwirlCentre << endl;
}


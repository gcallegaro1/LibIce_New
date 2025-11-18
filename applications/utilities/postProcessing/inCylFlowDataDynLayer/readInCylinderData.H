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
	runTime.engineDict().lookup("linerName")
);

vector tumbleAxis
(
	inCylinderFlowData.lookup("tumbleAxis")
);

vector swirlAxis
(
	inCylinderFlowData.lookup("swirlAxis")
);

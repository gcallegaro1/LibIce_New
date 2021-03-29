List<scalarField> A(meshParametersDict.lookup("A"));
List<scalarField> B(meshParametersDict.lookup("B"));
List<scalarField> C(meshParametersDict.lookup("C"));
List<scalarField> D(meshParametersDict.lookup("D"));

List<scalarField> allCylinderPoints2D(A.size()+B.size()+C.size()+D.size());

curPoint = 0;

forAll(A, ai)
{
    allCylinderPoints2D[curPoint] = A[ai];
    curPoint++;
}

forAll(B, ai)
{
    allCylinderPoints2D[curPoint] = B[ai];
    curPoint++;
}

forAll(C, ai)
{
    allCylinderPoints2D[curPoint] = C[ai];
    curPoint++;
}

forAll(D, ai)
{
    allCylinderPoints2D[curPoint] = D[ai];
    curPoint++;
}

Info << "allCylinderPoints2D = " << allCylinderPoints2D << endl;

scalarField cylMeshResX(meshParametersDict.lookup("cx"));

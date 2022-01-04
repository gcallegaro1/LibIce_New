    // check if the spray is two-d and define properties for multiple flamelets

    // Check if the case is 2D wedge

    bool twoDSpray = false;
    vector axisOfSymmetry(vector::zero);
    vector axisOfWedge(vector::zero);
    vector axisOfWedgeNormal(vector::zero);
    scalar angleOfWedge = 0;

    const polyBoundaryMesh& bMesh = mesh.boundaryMesh();
    bool symPlaneExist = false;
    bool wedgeExist = false;
    label patches[2];
    label n=0;

    // check for the type of boundary condition
    forAll(bMesh, patchi)
    {
        if (isA<symmetryPolyPatch>(bMesh[patchi]))
        {
            symPlaneExist = true;
        }
        else if (isA<wedgePolyPatch>(bMesh[patchi]))
        {
            wedgeExist = true;
            patches[n++] = patchi;
        }
    }

    // if wedge exist we assume that this is a 2D run.
    twoDSpray = wedgeExist;

    if (twoDSpray)
    {
        if (n<2)
        {
            FatalErrorIn
            ("spray::(...) only one wedgePolyPatch found. ")
            <<
                "Please check you BC-setup."
            << abort(FatalError);
        }

        Info<< "Constructing two dimensional spray injection.";

        vector v1 = bMesh[patches[0]].faceAreas()[0];
        vector v2 = bMesh[patches[1]].faceAreas()[0];
        v1 /= mag(v1);
        v2 /= mag(v2);
        axisOfSymmetry = v1 ^ v2;
        axisOfSymmetry /= mag(axisOfSymmetry);

        // assuming that 'v2' is the 'front' face
        axisOfWedge = axisOfSymmetry ^ v2;
        axisOfWedge /= mag(axisOfWedge);

        axisOfWedgeNormal = axisOfSymmetry ^ axisOfWedge;
        axisOfWedgeNormal /= mag(axisOfWedgeNormal);

        scalar arcCos = (v1 & v2)/mag(v1);
        angleOfWedge = constant::mathematical::pi - ::acos(arcCos);

        Info<< "Calculated angle of wedge is "
            << angleOfWedge*180/constant::mathematical::pi << " deg."
            << endl;
    }
    else
    {
        if (symPlaneExist)
        {
            angleOfWedge = constant::mathematical::pi;
        }
    }



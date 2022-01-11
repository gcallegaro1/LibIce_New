    if (piston1().patch1ID().active())
    {

        // add faces for piston 1 layering

        faceSet piston1FaceSet(*this, piston1().piston1FaceSetName());

//        labelList pistonLabels(pistonFaceSet.toc());

//        Info << pistonLabels << endl;



//        SortableList<label> pistonFacesSort(pistonLabels);

//        Info << "1" << endl;

//        Info << pistonFacesSort << endl;

//        Info << "2" << endl;

//        pistonFacesSort.sort();

//        Info << pistonFacesSort << endl;

//        boolList flipPistonFaces(pistonFaceSet.size(), false);
        boolList flipPiston1Faces(piston1FaceSet.toc().size(), false);
//        label nSet = pistonFaceSet.size();
        label nSet = piston1FaceSet.toc().size();
        label nFlip = 0;

        forAll (flipPiston1Faces, facei)
        {
            scalar scalProd =
                (faceAreas()[piston1FaceSet.toc()[facei]] & vector(0, 0, 1));

            if (scalProd < 0)
            {
                flipPiston1Faces[facei] = true;
                nFlip++;
            }
        }

        Info << "nSet = " << nSet << endl;
        Info << "nFlip = " << nFlip << endl;

        fz.append
        (
            new faceZone
            (
                "piston1LayerFaces",
//                pistonFaceSet.toc(),
                piston1FaceSet.toc(),
//                boolList(pistonFaceSet.size(), true),
                flipPiston1Faces,
                nFaceZones,
                faceZones()
            )
        );

        nFaceZones++;

    }
    
    if (piston2().patch2ID().active())
    {

        // add faces for piston 2 layering

        faceSet piston2FaceSet(*this, piston2().piston2FaceSetName());

//        labelList pistonLabels(pistonFaceSet.toc());

//        Info << pistonLabels << endl;



//        SortableList<label> pistonFacesSort(pistonLabels);

//        Info << "1" << endl;

//        Info << pistonFacesSort << endl;

//        Info << "2" << endl;

//        pistonFacesSort.sort();

//        Info << pistonFacesSort << endl;

//        boolList flipPistonFaces(pistonFaceSet.size(), false);
        boolList flipPiston2Faces(piston2FaceSet.toc().size(), false);
//        label nSet = pistonFaceSet.size();
        label nSet = piston2FaceSet.toc().size();
        label nFlip = 0;

        forAll (flipPiston2Faces, facei)
        {
            scalar scalProd =
                (faceAreas()[piston2FaceSet.toc()[facei]] & vector(0, 0, 1));

            if (scalProd > 0)
            {
                flipPiston2Faces[facei] = true;
                nFlip++;
            }
        }

        Info << "nSet = " << nSet << endl;
        Info << "nFlip = " << nFlip << endl;

        fz.append
        (
            new faceZone
            (
                "piston2LayerFaces",
//                pistonFaceSet.toc(),
                piston2FaceSet.toc(),
//                boolList(pistonFaceSet.size(), true),
                flipPiston2Faces,
                nFaceZones,
                faceZones()
            )
        );

        nFaceZones++;

    }

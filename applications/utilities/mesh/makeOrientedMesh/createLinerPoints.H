List<vectorField> pointsToAdd(pointLabelsInSlices.size());

forAll(pointLabelsInSlices, slicei)
{

    scalar p7r = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][7]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][7]].y()));

    scalar p7x = ptsPrechamber[pointLabelsInSlices[slicei][7]].x();
    scalar p7y = ptsPrechamber[pointLabelsInSlices[slicei][7]].y();
    scalar p7z = ptsPrechamber[pointLabelsInSlices[slicei][7]].z();

    scalar r0Ratio = rLiner[0]/p7r;
    
    vector p12(r0Ratio*p7x, r0Ratio*p7y, p7z);    
    pointsToAdd[slicei].append(p12);
       
    vector p13(p12.x(), p12.y(), ptsPrechamber[pointLabelsInSlices[slicei][4]].z());
    pointsToAdd[slicei].append(p13);
    
    vector p14(p12.x(), p12.y(), ptsPrechamber[pointLabelsInSlices[slicei][11]].z());
    pointsToAdd[slicei].append(p14);

    vector p15 = (p14)-vector(0,0,hCrevices);
    pointsToAdd[slicei].append(p15);

    scalar r1Ratio = rLiner[1]/p7r;

    vector p16(r1Ratio*p7x, r1Ratio*p7y, p7z);    
    pointsToAdd[slicei].append(p16);
       
    vector p17(p16.x(), p16.y(), ptsPrechamber[pointLabelsInSlices[slicei][4]].z());
    pointsToAdd[slicei].append(p17);
    
    vector p18(p16.x(), p16.y(), ptsPrechamber[pointLabelsInSlices[slicei][11]].z());
    pointsToAdd[slicei].append(p18);

    vector p19 = (p18)-vector(0,0,hCrevices);
    pointsToAdd[slicei].append(p19);

    scalar rHeadRatio = rHeadExt/p7r;

    vector p20(rHeadRatio*p7x, rHeadRatio*p7y, p7z);    
    pointsToAdd[slicei].append(p20);
       
    vector p21(p20.x(), p20.y(), ptsPrechamber[pointLabelsInSlices[slicei][4]].z());
    pointsToAdd[slicei].append(p21);
    
    vector p22(p20.x(), p20.y(), ptsPrechamber[pointLabelsInSlices[slicei][11]].z());
    pointsToAdd[slicei].append(p22);


/*
    vector p16 = ptsPrechamber[pointLabelsInSlices[slicei][7]]*(rLiner[1]/mag(ptsPrechamber[pointLabelsInSlices[slicei][7]]));
    p16.x() = ptsPrechamber[pointLabelsInSlices[slicei][7]].x()*rLiner[1]/mag(ptsPrechamber[pointLabelsInSlices[slicei][7]]);
    p16.y() = ptsPrechamber[pointLabelsInSlices[slicei][7]].y()*rLiner[1]/mag(ptsPrechamber[pointLabelsInSlices[slicei][7]]);
    p16.z() = ptsPrechamber[pointLabelsInSlices[slicei][7]].z();
    pointsToAdd[slicei].append(p16);

    vector p17 = ptsPrechamber[pointLabelsInSlices[slicei][4]]*(rLiner[1]/mag(ptsPrechamber[pointLabelsInSlices[slicei][4]]));
    p17.x() = p16.x(); 
    p17.y() = p16.y(); 
    p17.z() = ptsPrechamber[pointLabelsInSlices[slicei][4]].z();
    pointsToAdd[slicei].append(p17);
    
    vector p18 = ptsPrechamber[pointLabelsInSlices[slicei][11]]*(rLiner[1]/mag(ptsPrechamber[pointLabelsInSlices[slicei][11]]));
    p18.x() = p16.x(); 
    p18.y() = p16.y(); 
    p18.z() = ptsPrechamber[pointLabelsInSlices[slicei][11]].z();
    pointsToAdd[slicei].append(p18);

    vector p19 = vector(p18)-vector(0,0,hCrevices);
    p19.x() = p16.x(); 
    p19.y() = p16.y(); 
    pointsToAdd[slicei].append(p19);

    vector p20 = ptsPrechamber[pointLabelsInSlices[slicei][7]]*(rHeadExt/mag(ptsPrechamber[pointLabelsInSlices[slicei][7]]));
    p20.z() = ptsPrechamber[pointLabelsInSlices[slicei][7]].z();
    pointsToAdd[slicei].append(p20);

    vector p21 = ptsPrechamber[pointLabelsInSlices[slicei][4]]*(rHeadExt/mag(ptsPrechamber[pointLabelsInSlices[slicei][4]]));
    p21.x() = p20.x(); 
    p21.y() = p20.y(); 
    p21.z() = ptsPrechamber[pointLabelsInSlices[slicei][4]].z();
    pointsToAdd[slicei].append(p21);
    
    vector p22 = ptsPrechamber[pointLabelsInSlices[slicei][11]]*(rHeadExt/mag(ptsPrechamber[pointLabelsInSlices[slicei][11]]));
    p22.x() = p20.x(); 
    p22.y() = p20.y(); 
    p22.z() = ptsPrechamber[pointLabelsInSlices[slicei][11]].z();
    pointsToAdd[slicei].append(p22);
*/
}

label curPointLabel = ptsPrechamber.size();

forAll(pointsToAdd, slicei)
{
    
    Info << "pre pointLabels size =  " << pointLabelsInSlices[slicei].size() << endl;

    forAll(pointsToAdd[slicei], pointi)
    {
        vector curPoint = pointsToAdd[slicei][pointi];
        ptsPrechamber.append(curPoint);
        pointLabelsInSlices[slicei].append(curPointLabel);
        
        //Info << "curPoint = " << curPoint << endl;
        //Info << "curPointLabel = " << curPointLabel  << endl;

        curPointLabel++;
    }

    Info << "post pointLabels size =  " << pointLabelsInSlices[slicei].size() << endl;

}




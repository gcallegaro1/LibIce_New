{    
    volScalarField& transpEGRRef = transpEGR();
    
    fvScalarMatrix EGREqn
    (
        fvm::ddt(rho, transpEGRRef)
      + mvConvection->fvmDiv(phi, transpEGRRef)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), transpEGRRef)
      ==
        fvOptions(rho, transpEGRRef)
    );
   
    
    if(solveEGRTransport)
    {
        EGREqn.solve("Yi");
        
        transpEGRRef.max(0.0);
        transpEGRRef.min(1.0);
        
        transpEGRRef.correctBoundaryConditions(); 

        Info << "EGR field transported: max = " << max(transpEGRRef).value()*100.0 << " [%], min = " << min(transpEGRRef).value()*100.0 << " [%]" << endl;
    }
    
}


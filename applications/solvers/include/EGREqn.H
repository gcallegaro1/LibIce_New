    
    
    fvScalarMatrix EGREqn
    (
        fvm::ddt(rho, transpEGR)
      + mvConvection->fvmDiv(phi, transpEGR)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), transpEGR)
      ==
        fvOptions(rho, transpEGR)
    );
   
    
    if(solveEGRTransport)
    {
        EGREqn.solve("Yi");
        
        transpEGR.max(0.0);
        transpEGR.min(1.0);
        
        transpEGR.correctBoundaryConditions(); 

        Info << "EGR field transported: max = " << max(transpEGR).value()*100.0 << " [%], min = " << min(transpEGR).value()*100.0 << " [%]" << endl;
    }


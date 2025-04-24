forAll(flowPatches, i)
{
                
    if(mesh.boundaryMesh().findPatchID(flowPatches[i]) > 0)
    {
        label patchID = mesh.boundaryMesh().findPatchID(flowPatches[i]);
        scalar flow = 0.0;
        scalar p_ = 0.0;
        scalar T_ = 0.0;
        scalar A_ = 0.0;
        scalar rho_ = 0.0;
        scalar U_ = 0.0;

        forAll(U.boundaryField()[patchID], facei)
        {
            flow += mesh.boundary()[patchID].Sf()[facei] & U.boundaryField()[patchID][facei]
            *
            rho.boundaryField()[patchID][facei];

            U_ += mesh.boundary()[patchID].Sf()[facei] & U.boundaryField()[patchID][facei];
            p_ += mesh.boundary()[patchID].magSf()[facei] * p.boundaryField()[patchID][facei];
            T_ += mesh.boundary()[patchID].magSf()[facei] *  T.boundaryField()[patchID][facei];
            A_ += mesh.boundary()[patchID].magSf()[facei];
            rho_ += mesh.boundary()[patchID].magSf()[facei] * rho.boundaryField()[patchID][facei];
        }

        reduce(flow, sumOp<scalar>());
        reduce(U_, sumOp<scalar>());
        reduce(p_, sumOp<scalar>());
        reduce(T_, sumOp<scalar>());
        reduce(A_, sumOp<scalar>());
        reduce(rho_, sumOp<scalar>());

        p_ /= A_;
        T_ /= A_;
        U_ /= A_;
        rho_ /= A_;

        if(Pstream::master())
        {
            FlowCyl << runTime.timeName() << "\t" << flow << "\t"<< p_ << "\t" << T_ << "\t" << U_ << "\t" << rho_ << "\t" << "\t" ;
        }

    }


}
if(Pstream::master())
{
    FlowCyl << endl;
}
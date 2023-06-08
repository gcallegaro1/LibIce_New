//Auxiliary functions and classes


//Count number of cells with given proc. index
const scalar countCellsInProc(const labelIOList& processorIndex, const label id)
{
    scalar numCells(0.);
    
    forAll(processorIndex, celli)
    {
        if (processorIndex[celli] == id)
        {
            numCells ++;
        }
    }
    
    return numCells;
};

bool isPrismaticCell(const fvMesh& mesh, const label masterCellLabel, const label masterFaceLabel, bool checkOpposite=false)
{
    const faceUList& meshFaces{mesh.faces()};
    const face& masterFace = meshFaces[masterFaceLabel];
    
    const labelList& curFaceLabels = mesh.cells()[masterCellLabel];
    
    // Algorithm:
    // Go through all the faces of the cell and find the one which
    // does not share a single vertex with the master face.
    
    label oppositeFaceLabel = -1;
    forAll(curFaceLabels, facei)
    {
        // Compare the face with the master
        const face& curFace = meshFaces[curFaceLabels[facei]];
        
        // Skip the master face
        if
            (
                curFaceLabels[facei] != masterFaceLabel
                && curFace.size() == masterFace.size()
            )
            {
                bool sharedPoint = false;
                
                // Compare every vertex of the current face against the
                // vertices of the master face
                forAll(curFace, pointi)
                {
                    const label l = curFace[pointi];
                    
                    forAll(masterFace, masterPointi)
                    {
                        if (masterFace[masterPointi] == l)
                        {
                            sharedPoint = true;
                            break;
                        }
                    }
                    
                    if (sharedPoint) break;
                }
                
                // If no points are shared, this is the opposite face
                if (!sharedPoint)
                {
                    if (oppositeFaceLabel == -1)
                    {
                        // Found opposite face
                        oppositeFaceLabel = curFaceLabels[facei];
                    }
                    else
                    {
                        // There has already been an opposite face.
                        // Non-prismatic cell
                        return false;
                    }
                }
            }
    }
    
    //Check if opposing face has same number of vertices
    if (masterFace.size() != mesh.faces()[oppositeFaceLabel].size())
    {
        return false;
    }
    
    //Double check on opposite face:
    if (checkOpposite)
    {
        bool doubleCheck
        {
            isPrismaticCell
            (
                mesh, 
                masterCellLabel, 
                mesh.cells()[masterCellLabel].opposingFaceLabel(masterFaceLabel, mesh.faces()) 
            )
        };
        return doubleCheck;
    }
    else
    {
        return true;
    }
}

//Class for handling informations about cell columns:
#include "prismMatcher.H"
#include "cellColumn.H"

//Empty constructor
cellColumn::cellColumn      
    (
        const fvMesh& mesh,
        const enginePiston& piston
    ):
    mesh_{mesh},
    piston_{piston},
    pistonDir_{piston.cs().R().e3()},
    procID_{-1},
    bottomFaceLabel_{-1},
    topFaceLabel_{-1},
    cellBelowLabel_{-1},
    cellAboveLabel_{-1},
    prismaticCellAbove_{false},
    prismaticCellBelow_{false}
    {};

//Construct from face:
cellColumn::cellColumn
    (
        const label face,
        const fvMesh& mesh,
        const enginePiston& piston
    ):
    cellColumn(mesh,piston)
    {
        cellColumn::initialize(face);
        cellColumn::computeColumnCells();
    };
    
//Initialize the data:
void cellColumn::initialize(label facei)
    {
        bottomFaceLabel_ = facei;
        topFaceLabel_ = facei;
        cells_ = labelList();
        
        //Find cells below and above:
        label owner{mesh_.owner()[bottomFaceLabel_]};
        label neighbour{mesh_.neighbour()[bottomFaceLabel_]};
        
        cellBelowLabel_ = 
        ((mesh_.C()[owner] & pistonDir_) < (mesh_.C()[neighbour] & pistonDir_))
        ? owner : neighbour;
        
        cellAboveLabel_ = 
        ((mesh_.C()[owner] & pistonDir_) > (mesh_.C()[neighbour] & pistonDir_))
        ? owner : neighbour;
        
        //Check if they are prismatic:
        prismaticCellAbove_ = isPrismaticCell(mesh_, cellAboveLabel_, topFaceLabel_, true);
        prismaticCellBelow_ = isPrismaticCell(mesh_, cellBelowLabel_, topFaceLabel_, true);
    };
    
//Find cells of column:
void cellColumn::computeColumnCells()
    {
        
//         scalar maxNum{1};
        //Construct the column:
        while(prismaticCellAbove_ /*and (cells_.size() < maxNum)*/)
        {
            //Add cell to list
            cells_.append(cellAboveLabel_);
            
            //Look for opposing face
            topFaceLabel_ = mesh_.cells()[cellAboveLabel_].opposingFaceLabel(topFaceLabel_, mesh_.faces());
            
            //Check if at boundary
            if (!mesh_.isInternalFace(topFaceLabel_))
            {
                cellAboveLabel_ = -1;
                break;
            }
            
            //Set new cellAbove
            label owner = mesh_.owner()[topFaceLabel_];
            label neighbour = mesh_.neighbour()[topFaceLabel_];
            cellAboveLabel_ = (owner != cellAboveLabel_) ? owner : neighbour;
            
            //Check for prismatic cell
            prismaticCellAbove_ = isPrismaticCell(mesh_, cellAboveLabel_, topFaceLabel_, true);
        }
    };

//Correct processor index:
void cellColumn::correctProcID(labelIOList& processorIndexes)
{
    //Extract list of proc. indexes
    scalarList procIDs(cells_.size(), -1.);
    forAll(cells_, ii)
    {
        procIDs[ii] = processorIndexes[cells_[ii]];
    }
    
    if (cellAboveLabel_ > -1)
    {
        procIDs.append(processorIndexes[cellAboveLabel_]);
    }
    procIDs.append(processorIndexes[cellBelowLabel_]);
    
    //Check if they are all equal
    label minProc = min(procIDs);
    label maxProc = max(procIDs);
    
    if (minProc < 0)
    {
        FatalErrorIn("cellColumn::correctProcID(labelIOList&)") << endl <<"Negative processor index found." << abort(FatalError);
    }
    
    if (minProc != maxProc)
    {
//         //Allocate to deficent processor:
//         label reciverProc = 
//             (countCellsInProc(processorIndexes, maxProc) > countCellsInProc(processorIndexes, minProc))
//             ? minProc : maxProc;
        //Allocate with cell index of cellBelow
        label reciverProc = processorIndexes[cellBelowLabel_];
        procID_ = reciverProc;
    }
    else
    {
        procID_ = minProc;
    }
    
    cellColumn::setProcID(processorIndexes, procID_);
    
    
}

//Set processor index:
void cellColumn::setProcID(labelIOList& processorIndexes, label procID)
{
    forAll(cells_, ii)
    {
        processorIndexes[cells_[ii]] = procID;
    }
    
    procID_ = procID;
    
    //Cell below:
    processorIndexes[cellBelowLabel_] = procID;
    
    //Cell above:
    if (cellAboveLabel_ > -1)
    {
        processorIndexes[cellAboveLabel_] = procID;
    }
}

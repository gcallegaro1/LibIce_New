class cellColumn
{
private:
    
    //Data:
    const fvMesh&           mesh_;               //Mesh
    
    label                   bottomFaceLabel_;    //Lowest face of the column (always in pistonLayerFaces face zone)
    label                   topFaceLabel_;       //Highest face of the column
    
    label                   cellBelowLabel_;     //Cell just below the column (always exists)
    label                   cellAboveLabel_;     //Cell just above the column (could not exist if reached the boundary)
    
    bool                    prismaticCellAbove_;
    bool                    prismaticCellBelow_;
    
    labelList               cells_;              //List of cells in the column
    
    const enginePiston&     piston_;             //Piston class
    vector                  pistonDir_;          //Orientation of the piston
    
    label                   procID_;             //Processor index of the column
    
public:
    //Constructors:
    cellColumn      //Empty constructor
    (
        const fvMesh&,
        const enginePiston&
    );
    
    cellColumn      //Construct from face
    (
        const label,
        const fvMesh&,
        const enginePiston&
    );
    
    //Destructor
    ~cellColumn(){};
    
    //Member functions:
    void initialize(label);
    void computeColumnCells();
    void correctProcID(labelIOList&);
    void setProcID(labelIOList&, label);
    
    //Access:
    const label bottomFaceLabel()
    {
        return bottomFaceLabel_;
    }
    
    const label topFaceLabel()
    {
        return topFaceLabel_;
    }
    
    const label cellBelowLabel()
    {
        return cellBelowLabel_;
    }
    
    const label cellAboveLabel()
    {
        return cellAboveLabel_;
    }
    
    const bool prismaticCellAbove()
    {
        return prismaticCellAbove_;
    }
    
    const bool prismaticCellBelow()
    {
        return prismaticCellBelow_;
    }
    
    const label procID()
    {
        return procID_;
    }
    
    const labelList& cells()
    {
        return cells_;
    }
    
    //Operators
//     cellColumn& operator=(const cellColumn&);
};

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::tabulation

Description
    Class for storing and accessing a multi-dimensional table with multiple output fields

SourceFiles
    tabulation.C

\*---------------------------------------------------------------------------*/

#ifndef tabulation_H
#define tabulation_H

#include "NamedEnum.H"
#include "IOdictionary.H"
#include "Time.H"
#include "ListHashTable.H"
#include "scalarIOList.H"
#include "IFstream.H"
#include "volFieldsFwd.H"

#include <tuple>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class tabulation Declaration
\*---------------------------------------------------------------------------*/

class tabulation
{
public:
        // Verbosity level for out of bounds
        enum verbosityType
        {
            SILENT,         //!< No output
            WARNING,        //!< Output a warning
            ERROR           //!< Throw an error
        };
        static const NamedEnum<verbosityType, 3> verbosityNames_;

        // Bounds handling
        enum boundsHandlingType
        {
            CLAMP,          //!< Clamp to the nearest value (default)
            EXTRAPOLATE,    //!< Extrapolate
            FIXED           //!< Use a fixed value
        };
        static const NamedEnum<boundsHandlingType, 3> boundsHandlingNames_;

private:
        // The number of dimensions
        label nDimensions_;

        // The shape of the table
        labelList shape_;

        // The overall size of the table
        label size_;

        // The names of the input variables
        wordList variables_;

        // The root directory of the table
        fileName root_;

        // The name of the table
        fileName name_;

        // The time object of the table
        Time tableTime_;
        
        // The dictionary of the table properties
        dictionary tableProperties_;

        // The ranges for each variable
        ListHashTable<scalarField> ranges_;

        // The number of sampling points for each variable
        ListHashTable<label> nPoints_;

        // The output fields
        wordList fields_;

        // The data of the output fields
        ListHashTable<scalarList> data_;

        // The bounds handling
        boundsHandlingType boundsHandling_;

        // Value for fixed bounds handling
        ListHashTable<scalar> outOfBoundsValues_;

        // Verbosity level for out of bounds
        verbosityType outOfBoundsVerbosity_;

        //- Construct as copy (not yet implemented)
        tabulation(const tabulation&);

        void operator=(const tabulation&);

protected:
        // Get the interval where x is located in the range of the variable
        std::tuple<label, label> getInterval(const scalar& x, const word& variable) const;

        // Get the weights and nodes for the interpolation
        const std::tuple<scalarList,List<labelList>> weightsAndNodes
        (
            const List<std::tuple<label, label>>& intervals,
            const scalarList& queryPoint
        ) const;

        inline label getTableFullIndex
        (
            const labelList& index
        ) const
        {
            // Backwards looping over variables
            label fullI = 0;    // THIS MUST START FROM 0: first looping variable sees not shift, all the others impose the shift
            forAll(shape(), ii)
            {
                fullI = fullI*shape()[ii] + index[ii];
            }
            return fullI;
        }

        // Read a table from a given file in constant folder
        void readTable(const fileName& file);

        // Read table properties
        void readTableProperties();

        // Read fields
        void readFields();

        // Write access to tableProperties_ (only for child classes)
        inline dictionary& tableProperties()
        {
            return tableProperties_;
        }

public:
    
    TypeName("tabulation");

    // Constructors
        //- Construct from dictionary
        tabulation
        (
            const dictionary& dict,
            const bool read = true
        );
    
    //- Destructor
        ~tabulation();

    // Member Functions
        // Get the index of a given input variable
        inline label getVariableIndex(const word& variable) const
        {
            label index = findIndex(variables_, variable);

            if (index == -1)
            {
                FatalErrorIn("tabulation") << "Variable " << variable << " not found. Available variables are:\n" << variables_ << exit(FatalError);
            }

            return index;
        }

        // Get the index of a given output field
        inline label getFieldIndex(const word& field) const
        {
            label index = findIndex(fields_, field);

            if (index == -1)
            {
                FatalErrorIn("tabulation") << "Field " << field << " not found. Available fields are:\n" << fields_ << exit(FatalError);
            }

            return index;
        }

        // Interpolate the table of a given output field
        scalar interpolate
        (
            const List<scalar>& x,
            const word& field
        ) const;

        // Interpolate the table of a given list of output fields at a given point
        List<scalar> interpolate
        (
            const List<scalar>& x,
            const wordList& fields
        ) const;

        // Interpolate the table of a given output field
        tmp<volScalarField> interpolate
        (
            const List<const volScalarField*>& x,
            const word& field
        ) const;

        // Interpolate the table of a given list of output fields at a given point
        List<tmp<volScalarField>> interpolate
        (
            const List<const volScalarField*>& x,
            const wordList& fields
        ) const;

    // Access
        // Overall size of the table
        inline label size() const
        {
            return size_;
        }
    
        // Get the number of dimensions
        inline scalar nDimensions() const
        {
            return nDimensions_;
        }
        
        // Get the shape of the table
        inline labelList shape() const
        {
            return shape_;
        }

        // Get the names of the input variables
        inline const wordList& variables() const
        {
            return variables_;
        }

        // Get the names of the output fields
        inline const wordList& fields() const
        {
            return fields_;
        }

        // Get the root directory of the table
        inline const fileName& root() const
        {
            return root_;
        }

        // Get the name of the table
        inline const fileName& name() const
        {
            return name_;
        }

        // Get the path of the table
        inline const fileName path() const
        {
            return root() + "/" + name();
        }

        // Get the time object of the table
        inline const Time& tableTime() const
        {
            return tableTime_;
        }

        // Get the table properties
        inline const dictionary& tableProperties() const
        {
            return tableProperties_;
        }

        // Get range of a variable (by name)
        inline const scalarField& range(const word& variable) const
        {
            return ranges_[variable];
        }

        // Get range of a variable (by index)
        inline const scalarField& range(const label& index) const
        {
            return ranges_[variables_[index]];
        }

        // Get the number of sampling points for a variable (by name)
        inline label nPoints(const word& variable) const
        {
            return nPoints_[variable];
        }

        // Get the number of sampling points for a variable (by index)
        inline label nPoints(const label& index) const
        {
            return nPoints_[variables_[index]];
        }

        // Get the data
        inline const ListHashTable<scalarList>& data() const
        {
            return data_;
        }
        
        // Get the data of an output field (by name)
        inline const scalarList& data(const word& field) const
        {
            return data_[field];
        }

        // Get the data of an output field (by index)
        inline const scalarList& data(const label& index) const
        {
            return data_[fields_[index]];
        }

        // Get the bounds handling
        inline boundsHandlingType boundsHandling() const
        {
            return boundsHandling_;
        }

        // Get the value for fixed bounds handling (by name)
        inline scalar outOfBoundsValue(const word& field) const
        {
            return outOfBoundsValues_[field];
        }

        // Get the value for fixed bounds handling (by index)
        inline scalar outOfBoundsValue(const label& index) const
        {
            return outOfBoundsValues_[fields_[index]];
        }

        // Get the verbosity level for out of bounds
        inline verbosityType outOfBoundsVerbosity() const
        {
            return outOfBoundsVerbosity_;
        }
    
    // IO
        // Write the tabulation
        void write() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

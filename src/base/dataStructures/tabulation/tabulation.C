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

\*---------------------------------------------------------------------------*/

#include "tabulation.H"
#include <algorithm>
#include <vector>
#include <tuple>

#include <numeric>    // std::accumulate
#include <functional> // std::multiplies

#include "volFields.H"

// * * * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * * //


namespace Foam
{
    defineTypeNameAndDebug(tabulation, 0);

    template<>
    const char*
    NamedEnum
    <
        tabulation::boundsHandlingType,
        3
    >::names[] =
    {
        "clamp",
        "error",
        "warning"
    };

    const NamedEnum
    <
        tabulation::boundsHandlingType,
        3
    >
    tabulation::boundsHandlingNames_;

    template<>
    const char*
    NamedEnum
    <
        tabulation::verbosityType,
        3
    >::names[] =
    {
        "silent",
        "warning",
        "error"
    };

    const NamedEnum
    <
        tabulation::verbosityType,
        3
    >
    tabulation::verbosityNames_;
}



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tabulation::tabulation
(
    const dictionary& dict,
    const bool read
)
:
    nDimensions_(0),
    root_(fileName(dict.lookup("masterDir")).expand()),
    name_(dict.lookup("tableName")),
    tableTime_
    (
        root_,
        name_
    ),
    tableProperties_
    (
        IFstream(tableTime_.path()/"tableProperties")()
    )
{
    // Out of bounds handling
    if (dict.found("outOfBounds"))
    {
        dictionary boundsDict = dict.subDict("outOfBounds");
        boundsHandling_ = boundsHandlingNames_.read(boundsDict.lookup("handling"));
        if (boundsHandling_ == FIXED)
        {
            dictionary OoBValues = boundsDict.subDict("values");
            // Set the out of bounds value for each field
            for (const auto& field : fields())
            {
                if (OoBValues.found(field))
                {
                    outOfBoundsValues_.insert(field, OoBValues.lookup<scalar>(field));
                }
                else if (OoBValues.found("default"))
                {
                    outOfBoundsValues_.insert(field, OoBValues.lookup<scalar>("default"));
                }
                else
                {
                    FatalErrorInFunction
                        << "No out of bounds value found for field " << field 
                        << ". Either specify a value for this field or a default value" << endl;
                }
            }
        }
        outOfBoundsVerbosity_ = verbosityNames_.read(boundsDict.lookup("verbosity"));
    }
    else
    {
        boundsHandling_ = CLAMP;
        outOfBoundsVerbosity_ = WARNING;
    }

    Info << "Out of bounds handling: " << boundsHandlingNames_[boundsHandling_] << endl;
    if (boundsHandling_ == FIXED)
    {
        Info << "Out of bounds values: " << outOfBoundsValues_ << endl;
    }
    Info << "Out of bounds verbosity: " << verbosityNames_[outOfBoundsVerbosity_] << endl;

    // Read the table properties and fields
    if (read)
    {
        readTableProperties();
        readFields();
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::tabulation::~tabulation()
{
}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //
void Foam::tabulation::readTableProperties()
{
    Info << "Reading tabulation from " << path() << endl;

    // Read table properties
    Info << "Reading table properties" << endl;

    // Read the names of the input variables
    variables_ = tableProperties_.lookup<wordList>("inputVariables");
    Info << "Input variables: " << variables_ << endl;

    // Shape and number of dimensions
    shape_ = labelList(variables_.size(), 0);
    nDimensions_ = variables_.size();
    
    // Read the ranges for each variable
    label ii = 0;
    for (const auto& variable : variables_)
    {
        ranges_.insert(variable,tableProperties_.lookup<scalarField>(variable + "Values"));
        Info << "Range for " << variable << ": " << ranges_[variable] << endl;
        nPoints_.insert(variable,ranges_[variable].size());
        shape_[ii] = nPoints_[variable];
        ii++;
    }

    // The overall size of the table
    size_ = std::accumulate(shape_.begin(), shape_.end(), 1, std::multiplies<label>());

    Info << "Table shape: " << shape_ << endl;
    Info << "Table size: " << size_ << endl;

    // Read the output fields
    fields_ = tableProperties_.lookup<wordList>("fields");

    // ****** Sanity checks ****** //
    // Check that ranges are sorted and of size >= 1
    for (const auto& variable : variables_)
    {
        if (ranges_[variable].size() < 1)
        {
            FatalErrorInFunction
                << "Variable " << variable << " has less than 1 value" << endl
                << exit(FatalError);
        }
        if (!std::is_sorted(ranges_[variable].begin(), ranges_[variable].end()))
        {
            FatalErrorInFunction
                << "Values for variable " << variable << " are not sorted" << endl
                << exit(FatalError);
        }
    }
}

void Foam::tabulation::readFields()
{
    Info << "Reading fields" << endl;
    // Read fields
    for (const auto& field : fields())
    {
        readTable(field);
    }
}

void Foam::tabulation::readTable(const fileName& file)
{
    Info << "Reading tabulation from " << file << endl;

    // Check that data is not already loaded
    if (data_.found(file))
    {
        FatalErrorInFunction
            << "Data for file " << file << " is already loaded" << endl
            << exit(FatalError);
    }

    // Read the data
    data_.insert
    (
        file,
        scalarIOList
        (
            IOobject
            (
                file,
                tableTime_.constant(),
                tableTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    // Check consistency
    if (data_[file].size() != size())
    {
        FatalErrorInFunction
            << "Data for file " << file << " has inconsistent size (" << size() << " expected but " << data_[file].size() << " was found)" << endl
            << exit(FatalError);
    }
}

void Foam::tabulation::write() const
{
    // Not yet implemented
    NotImplemented;
}

// * * * * * * * * * * * * * * Interpolation * * * * * * * * * * * * * * //

std::tuple<Foam::label, Foam::label> Foam::tabulation::getInterval(const scalar& x, const word& variable) const
{
    //Get the interval in which x is located for the variable:
    // [x_{0}, x_{1}, ..., x_{n-1}]
    //   ^      ^           ^
    //   0      1          n-1
    //
    // If x is out of bounds, the interval is either the first or last one
    // If x is the last value, the interval is the last one
    //
    // x -> [ x_{i}, x_{i+1})
    // x_{i} <= x < x_{i+1}

    // The range of the variable
    const scalarField& variableRange = ranges_[variable];

    // Check if 1-length dimension
    if (variableRange.size() == 1)
    {
        return std::make_tuple(0, 0);
    }

    // If out of bounds, return either the first or last index
    if (x < variableRange[0])
    {
        if (outOfBoundsVerbosity_ == ERROR)
        {
            FatalErrorInFunction
                << "Value " << x << " is out of bounds for variable " << variable << " (" << variableRange[0] << " - " << variableRange[variableRange.size() - 1] << ")" << endl
                << exit(FatalError);
        }
        else if (outOfBoundsVerbosity_ == WARNING)
        {
            WarningInFunction
                << "Value " << x << " is out of bounds for variable " << variable << " (" << variableRange[0] << " - " << variableRange[variableRange.size() - 1] << ")" << endl;
        }

        if ((boundsHandling_ == EXTRAPOLATE) && (variableRange.size() > 1))
        {
            return std::make_tuple(0, 1);
        }
        return std::make_tuple(0, 0);
    }
    if (x >= variableRange[variableRange.size() - 1])
    {
        // If x is the last value, just return the last index
        if (x == variableRange[variableRange.size() - 1])
        {
            return std::make_tuple(variableRange.size() - 1, variableRange.size() - 1);
        }

        if (outOfBoundsVerbosity_ == ERROR)
        {
            FatalErrorInFunction
                << "Value " << x << " is out of bounds for variable " << variable << " (" << variableRange[0] << " - " << variableRange[variableRange.size() - 1] << ")" << endl
                << exit(FatalError);
        }
        else if (outOfBoundsVerbosity_ == WARNING)
        {
            WarningInFunction
                << "Value " << x << " is out of bounds for variable " << variable << " (" << variableRange[0] << " - " << variableRange[variableRange.size() - 1] << ")" << endl;
        }

        if ((boundsHandling_ == EXTRAPOLATE) && (variableRange.size() > 1))
        {
            return std::make_tuple(variableRange.size() - 2, variableRange.size() - 1);
        }
        return std::make_tuple(variableRange.size() - 1, variableRange.size() - 1);
    }
    
    // Find the upper and lower bounds
    const auto upper = std::upper_bound(variableRange.begin(), variableRange.end(), x);
    label upperIndex = std::distance(variableRange.begin(), upper);
    label lowerIndex = upperIndex - 1;

    return std::make_tuple(lowerIndex, upperIndex);
}

const std::tuple<Foam::scalarList,Foam::List<Foam::labelList>> Foam::tabulation::weightsAndNodes
(
    const List<std::tuple<label, label>>& intervals,
    const scalarList& queryPoint
) const
{
    #ifdef FULLDEBUG
    // Check input dimensions
    if (queryPoint.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of input coordinates (" << queryPoint.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    if (intervals.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of intervals (" << intervals.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    #endif

    // The computation is performed as follows:
    // 1) splitting the space in 2^n sub-volumens, where n is the number of input coordinates
    // 2) The weith of each node is given by the volume of the opposit diagonal sub-volume devided by the total volume
    // 3) Weighted interpolation of node values

    // With binary representation of index, where (0:lower) and (1:higher):
    //      W(0,...,0,0,0) = (p_{0} - x_{0,min})*...*(p_{n-1} - x_{n-1,min})*(p_{n} - x_{n,min})/prod_{i}(x_{i,max} - x_{i,min})
    //      W(0,...,0,0,1) = (p_{0} - x_{0,min})*...*(p_{n-1} - x_{n-1,min})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //      W(0,...,0,1,0) = (p_{0} - x_{0,min})*...*(x_{n-1,max} - p_{n-1})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //      ... 
    //      W(1,...,1,1,1) = (x_{0,max} - p_{0})*...*(x_{n-1,max} - p_{n-1})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //
    //      W_ii = W((ii)_2) = w_0 * w_1 * ... * w_ii for ii = {0..(2^n - 1)}

    // Normalize the query point to convert into a unit-volume domain
    scalarList normQueryPoint(nDimensions_, 0.0);
    scalarList conjNormQueryPoint(nDimensions_, 1.0); // The conjugate (1. - normQueryPoint)

    // Compute total volume and active dimensions
    labelList activeDimensions(nDimensions_, 0);    //Using int as bool
    labelList dimensionBound(nDimensions_,-1); // if query-point is close enough to one of the limits, project on that limit [reduce dimensionality]
    for (int jj = 0; jj < nDimensions_; jj++)
    {
        const std::tuple<label, label>& interval = intervals[jj];
        const label& lowerLim = std::get<0>(interval);
        const label& higherLim = std::get<1>(interval);
        const scalarField& variableRange = ranges_[variables_[jj]];

        // Skip dipension if it has 1-length
        if (lowerLim != higherLim)
        {
            normQueryPoint[jj] = 
                (queryPoint[jj] - variableRange[lowerLim])
                /
                (variableRange[higherLim] - variableRange[lowerLim]);
                conjNormQueryPoint[jj] = 1. - normQueryPoint[jj];
            
            // Check if the query-point collapses on one boundary
            if (normQueryPoint[jj] < SMALL)
            {
                // Bound to lower limit
                dimensionBound[jj] = lowerLim;
            }
            else if ((1. - normQueryPoint[jj]) < SMALL)
            {
                // Bound to higher higher
                dimensionBound[jj] = higherLim;
            }
            else
            {
                // This dimension is active
                activeDimensions[jj] = 1;
            }
        }
        else
        {
            dimensionBound[jj] = lowerLim; // Bound to lower limit
        }
    }

    // Compute the weights of active nodes
    scalarList weights(pow(2, sum(activeDimensions)), 1.0);
    List<labelList> nodes(pow(2, sum(activeDimensions)), labelList(nDimensions_, -1));
    
    // Check for the special case where no active dimension is found
    if (sum(activeDimensions) == 0)
    {
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            //Clamp
            nodes[0][jj] = dimensionBound[jj];
        }
        return std::tuple<Foam::scalarList,Foam::List<Foam::labelList>>{weights, nodes};
    }

    //NOTE: Potential for optimization
    // Note that the computation of two similar nodes can be optmized
    //      W(0,0,1,0,1,1) = w_0,0 * w_0,1 * ... * w_1,ii 
    //      W(1,0,1,0,1,1) = w_1,0 * w_0,1 * ... * w_1,ii 
    //
    //      Defining:
    //      ww(0,1,0,1,1) = w_1,0 * ... * w_1,ii 
    //      W(0,0,1,0,1,1) = w_0,0 * ww(1,0,1,1)
    //      W(1,0,1,0,1,1) = w_1,0 * ww(1,0,1,1)
    //
    // So the computation can be optimized by storing the value of ww(1,0,1,1) in a lookup table and
    // using it to compute all the later nodes that share the trailing 4 digits of the binary representation
    //
    // NOTE: this optimization makes sense only if there are at least 3 active dimensions

    if (sum(activeDimensions) > 2)
    {
        //0 0 0 0 0 = 0
        //0 0 0 0 1 = 1
        //0 0 0 1 0 = 2
        // ...
        //1 1 1 1 1 = 31

        // 0 = 00000 -> table[0] = [w[0], w[0,0], w[0,0,0] ...]
        // 1 = 00001 -> table[1] = [w[1], w[0,1], w[0,0,1] ...]

        // Switching to notation:
        //      w[binaryNumber] = w(<decimalNumber>,<totalBinaryDigits>)

        // 0 = 00000 -> table[0] = [w(0,1), w(0,2), w(0,3) ...]
        // 1 = 00001 -> table[1] = [w(1,1), w(1,2), w(1,3) ...]

        // index = 8 = 00100 = 2^3 + 0
        // weight = w_0,0 * w_0,1 * w[0,0]
        // 8 = 00100 -> table[8] = [-1, -1, w(8,3), w(8,4), w(8,5) ...]
        
        // index = 11 = 00111 = 2^3 + 3
        // weight = w_0,0 * w_0,1 * w[1,1]
        // 11 = 00111 -> table[11] = [-1, -1, w(11,3), w(11,4), w(11,5) ...]

        // index = ii = 2^k + jj
        // weight = w_0,0 * w_0,1 * w(jj,k) = w_0,0 * w_0,1 * table[jj][k-1]
        // 11 = 00111 -> table[ii] = [-1, -1, ..., w(ii,k), w(ii,k+1), w(ii,k), ...]
    }

    // Loop over sub-volumes
    for (int ii = 0; ii < pow(2, sum(activeDimensions)); ii++)
    {
        // Create variable with which looping in binary representation
        int binaryIndex{ii};

        // The node to which access
        labelList node(nDimensions_, -1);

        // Loop over number of dimensions for the product-loop
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            // Skip non-active dimensions
            if (activeDimensions[jj])
            {
                const std::tuple<label, label>& interval = intervals[jj];
                const label& lowerLim = std::get<0>(interval);
                const label& higherLim = std::get<1>(interval);

                // number has last digit equal to 1 in binary representation if it is odd
                weights[ii] *= ((binaryIndex % 2) == 1)
                ?
                normQueryPoint[jj]
                :
                conjNormQueryPoint[jj];
                
                // Node entry
                nodes[ii][jj] = ((binaryIndex % 2) == 1) ? higherLim : lowerLim;

                // Bit shift to switch to next bit in the binary representation of binaryIndex
                // 1101 -> 0110
                binaryIndex = binaryIndex >> 1;
            }
            else
            {
                //Clamp
                nodes[ii][jj] = dimensionBound[jj];
            }
        }
    }
    return std::tuple<Foam::scalarList,Foam::List<Foam::labelList>>{weights, nodes};
}

Foam::scalar Foam::tabulation::interpolate(const List<scalar>& x, const word& field) const
{
    #ifdef FULLDEBUG
    // Check if the field is found
    if (!data_.found(field))
    {
        FatalErrorInFunction
            << "Field " << field << " not found in tabulation. Available fields are: " << fields_ << endl
            << exit(FatalError);
    }

    // Check if the number of input coordinates is correct
    if (x.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of input coordinates (" << x.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    #endif

    // Get the intervals
    List<std::tuple<label, label>> intervals;
    for (int jj = 0; jj < nDimensions_; jj++)
    {
        const word& variable = variables_[jj];
        intervals.append(getInterval(x[jj], variable));
    }

    // Check if out of bounds and fixed bounds handling
    if (boundsHandling_ == FIXED)
    {
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            if (std::get<0>(intervals[jj]) == std::get<1>(intervals[jj]))
            {
                return outOfBoundsValue(field);
            }
        }
    }

    // Get the weights and nodes
    const std::tuple<scalarList,List<labelList>> WN{weightsAndNodes(intervals, x)};
    const scalarList& weights = std::get<0>(WN);
    const List<labelList>& nodes = std::get<1>(WN);

    // Interpolate
    scalar result = 0.0;
    for (int ii = 0; ii < weights.size(); ii++)
    {
        result += weights[ii]*data(field)[getTableFullIndex(nodes[ii])];
    }

    return result;
}

Foam::scalarList Foam::tabulation::interpolate(const List<scalar>& x, const wordList& fields) const
{
    // Implementing the interpolation for multiple fields is more 
    // efficient than calling the single field interpolation multiple 
    // times (the weights and nodes are computed only once)

    #ifdef FULLDEBUG
    // Check if the fields are found
    for (const auto& field : fields)
    {
        if (!data_.found(field))
        {
            FatalErrorInFunction
                << "Field " << field << " not found in tabulation. Available fields are: " << fields_ << endl
                << exit(FatalError);
        }
    }

    // Check if the number of input coordinates is correct
    if (x.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of input coordinates (" << x.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    #endif

    // Get the intervals
    List<std::tuple<label, label>> intervals;
    for (int jj = 0; jj < nDimensions_; jj++)
    {
        const word& variable = variables_[jj];
        intervals.append(getInterval(x[jj], variable));
    }

    // Check if out of bounds and fixed bounds handling
    if (boundsHandling_ == FIXED)
    {
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            if (std::get<0>(intervals[jj]) == std::get<1>(intervals[jj]))
            {
                scalarList OoBValues(fields.size(), 0.0);
                forAll(fields, kk)
                {
                    OoBValues[kk] = outOfBoundsValue(fields[kk]);
                }
                return OoBValues;
            }
        }
    }

    // Get the weights and nodes
    const std::tuple<scalarList,List<labelList>> WN{weightsAndNodes(intervals, x)};
    const scalarList& weights = std::get<0>(WN);
    const List<labelList>& nodes = std::get<1>(WN);

    // Interpolate for each field
    List<scalar> results(fields.size(), 0.0);
    forAll(weights, ii)
    {
        forAll(fields, jj)
        {
            results[jj] += weights[ii] * data(fields[jj])[getTableFullIndex(nodes[ii])];
        }
    }

    return results;
}

Foam::tmp<Foam::volScalarField> Foam::tabulation::interpolate(const List<const volScalarField*>& x, const word& field) const
{
    #ifdef FULLDEBUG
    // Check if the field is found
    if (!data_.found(field))
    {
        FatalErrorInFunction
            << "Field " << field << " not found in tabulation. Available fields are: " << fields_ << endl
            << exit(FatalError);
    }

    // Check if the number of input coordinates is correct
    if (x.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of input coordinates (" << x.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    #endif

    // Create the output field
    tmp<volScalarField> data
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::" + field,
                x[0]->time().timeName(),
                x[0]->time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            x[0]->mesh(),
            dimensionedScalar("zero", dimless, 0.0)
        )
    );

    // Loop over the mesh
    forAll(data->internalField(), ii)
    {
        // Get the coordinates
        List<scalar> coordinates(nDimensions_, 0.0);
        forAll(x, jj)
        {
            coordinates[jj] = (*(x[jj]))[ii];
        }

        // Interpolate
        data.ref()[ii] = interpolate(coordinates, field);
    }

    // Loop over the boundary patches
    forAll(data->boundaryField(), patchi)
    {
        forAll(data->boundaryField()[patchi], facei)
        {
            // Get the coordinates
            List<scalar> coordinates(nDimensions_, 0.0);
            forAll(x, jj)
            {
                coordinates[jj] = (x[jj]->boundaryField())[patchi][facei];
            }

            // Interpolate
            data->boundaryFieldRef()[patchi][facei] = interpolate(coordinates, field);
        }
    }

    return data;
}

Foam::List<Foam::tmp<Foam::volScalarField>> Foam::tabulation::interpolate(const List<const volScalarField*>& x, const wordList& fields) const
{
    #ifdef FULLDEBUG
    // Check if the fields are found
    for (const auto& field : fields)
    {
        if (!data_.found(field))
        {
            FatalErrorInFunction
                << "Field " << field << " not found in tabulation. Available fields are: " << fields_ << endl
                << exit(FatalError);
        }
    }

    // Check if the number of input coordinates is correct
    if (x.size() != nDimensions_)
    {
        FatalErrorInFunction
            << "Number of input coordinates (" << x.size() << ") does not match the number of dimensions (" << nDimensions_ << ")" << endl
            << exit(FatalError);
    }
    #endif

    // Create the output fields
    List<tmp<volScalarField>> output{};
    for (const auto& field : fields)
    {
        output.append
        (
            tmp<volScalarField>
            (
                new volScalarField
                (
                    IOobject
                    (
                        typeName + "::" + field,
                        x[0]->time().timeName(),
                        x[0]->time(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    x[0]->mesh(),
                    dimensionedScalar("zero", dimless, 0.0)
                )
            )
        );
    }

    // Loop over the mesh
    forAll(output[0]->internalField(), ii)
    {
        // Get the coordinates
        List<scalar> coordinates;
        forAll(x, jj)
        {
            coordinates.append(x[jj][ii]);
        }

        // Get the intervals
        List<std::tuple<label, label>> intervals;
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            const word& variable = variables_[jj];
            intervals.append(getInterval(coordinates[jj], variable));
        }

        // Get the weights and nodes
        const std::tuple<scalarList,List<labelList>> WN{weightsAndNodes(intervals, coordinates)};
        const scalarList& weights = std::get<0>(WN);
        const List<labelList>& nodes = std::get<1>(WN);

        // Interpolate for each field
        for (int jj = 0; jj < fields.size(); jj++)
        {
            scalar result = 0.0;
            for (int ii = 0; ii < weights.size(); ii++)
            {
                result += weights[ii] * data(fields[jj])[getTableFullIndex(nodes[ii])];
            }
            output[jj].ref()[ii] = result;
        }
    }

    // Loop over the boundary patches
    forAll(output[0]->boundaryField(), patchi)
    {
        forAll(output[0]->boundaryField()[patchi], facei)
        {
            // Get the coordinates
            List<scalar> coordinates;
            forAll(x, jj)
            {
                coordinates.append(x[jj]->boundaryField()[patchi][facei]);
            }

            // Get the intervals
            List<std::tuple<label, label>> intervals;
            for (int jj = 0; jj < nDimensions_; jj++)
            {
                const word& variable = variables_[jj];
                intervals.append(getInterval(coordinates[jj], variable));
            }

            // Get the weights and nodes
            const std::tuple<scalarList,List<labelList>> WN{weightsAndNodes(intervals, coordinates)};
            const scalarList& weights = std::get<0>(WN);
            const List<labelList>& nodes = std::get<1>(WN);

            // Interpolate for each field
            for (int jj = 0; jj < fields.size(); jj++)
            {
                scalar result = 0.0;
                for (int ii = 0; ii < weights.size(); ii++)
                {
                    result += weights[ii] * data(fields[jj])[getTableFullIndex(nodes[ii])];
                }
                output[jj]->boundaryFieldRef()[patchi][facei] = result;
            }
        }
    }

    return output;
}
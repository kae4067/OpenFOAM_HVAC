/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018 OpenCFD Ltd.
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

#include "transparentTau.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(transparentTau, 0);
        addToRunTimeSelectionTable
        (
            boundaryRadiationPropertiesPatch,
            transparentTau,
            dictionary
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::transparentTau::transparentTau
(
    const dictionary& dict,
    const polyPatch& pp
)
:
    boundaryRadiationPropertiesPatch(dict, pp),
    pp_(pp)
{
    const dictionary& absorptionDict =
        dict.subDict("wallAbsorptionEmissionModel");

    absorptionEmission_.reset
    (
        wallAbsorptionEmissionModel::New(absorptionDict, pp).ptr()
    );

     // NEW: read transmissivity model
    if (dict.found("wallTransmissivityModel"))
    {
        transmissivity_.reset
        (
            wallTransmissivityModel::New(dict, pp).ptr()
        );
    }

}
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField> Foam::radiation::transparentTau::e
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return(absorptionEmission_->e(bandI, dir, T));
}


Foam::scalar Foam::radiation::transparentTau::e
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return(absorptionEmission_->e(faceI, bandI, dir, T));
}


Foam::tmp<Foam::scalarField> Foam::radiation::transparentTau::a
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return(absorptionEmission_->a(bandI, dir, T));
}


Foam::scalar Foam::radiation::transparentTau::a
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return(absorptionEmission_->a(faceI, bandI, dir, T));
}


Foam::tmp<Foam::scalarField> Foam::radiation::transparentTau::t
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    if (transmissivity_)
    {
        return transmissivity_->t
        (
            bandI,
            dir,
            T
        );
    }

    return tmp<scalarField>::New(pp_.size(), 1.0);
}


Foam::scalar Foam::radiation::transparentTau::t
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const

{
    if (transmissivity_)
    {
        return transmissivity_->t
        (
            faceI,
            bandI,
            dir,
            T
        );
    }

    return 1.0;
}


Foam::tmp<Foam::scalarField> Foam::radiation::transparentTau::rSpec
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    // Absorptivity
    tmp<scalarField> alphaTmp = a(bandI, dir, T);

    // Transmissivity
    tmp<scalarField> tauTmp = t(bandI, dir, T);

    const scalarField& alpha = alphaTmp();
    const scalarField& tau = tauTmp();

    tmp<scalarField> rSpecTmp =
        tmp<scalarField>::New(pp_.size(), Zero);

    scalarField& rho = rSpecTmp.ref();

    forAll(rho, faceI)
    {
        // Energy conservation:
        // alpha + tau + rho = 1

        rho[faceI] =
            Foam::max
            (
                scalar(0),
                Foam::min
                (
                    scalar(1),
                    scalar(1) - alpha[faceI] - tau[faceI]
                )
            );
    }

    return rSpecTmp;
}


Foam::scalar Foam::radiation::transparentTau::rSpec
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    const scalar alpha =
        a
        (
            faceI,
            bandI,
            dir,
            T
        );

    const scalar tau =
        t
        (
            faceI,
            bandI,
            dir,
            T
        );

    const scalar rho =
        scalar(1) - alpha - tau;

    return
        Foam::max
        (
            scalar(0),
            Foam::min
            (
                scalar(1),
                rho
            )
        );
}


Foam::tmp<Foam::scalarField> Foam::radiation::transparentTau::rDiff
(
    const label bandI,
    const vectorField* dir,
    const scalarField* T
) const
{
    return tmp<scalarField>::New(pp_.size(), Zero);
}


Foam::scalar Foam::radiation::transparentTau::rDiff
(
    const label faceI,
    const label bandI,
    const vector& dir,
    const scalar T
) const
{
    return Zero;
}


bool Foam::radiation::transparentTau::isGrey() const
{
    return absorptionEmission_->isGrey();
}


Foam::label Foam::radiation::transparentTau::nBands() const
{
    return absorptionEmission_->nBands();
}


// ************************************************************************* //

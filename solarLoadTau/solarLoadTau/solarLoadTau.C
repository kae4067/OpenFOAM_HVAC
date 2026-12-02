/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "solarLoadTau.H"
#include "surfaceFields.H"
#include "vectorList.H"
#include "addToRunTimeSelectionTable.H"
#include "boundaryRadiationProperties.H"
#include "gravityMeshObject.H"
#include "cyclicAMIPolyPatch.H"
#include "mappedPatchBase.H"
#include "wallPolyPatch.H"
#include "constants.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "DynamicList.H"
#include "PstreamReduceOps.H"

using namespace Foam::constant;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    namespace radiation
    {
        defineTypeNameAndDebug(solarLoadTau, 0);
        addToRadiationRunTimeSelectionTables(solarLoadTau);
    }
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::radiation::solarLoadTau::updateReflectedRays
(
    const labelHashSet& includePatches
)
{
    if (!reflectedFaces_ && hitFaces_)
    {
        reflectedFaces_.reset
        (
            new faceReflectingTau
            (
                mesh_,
                hitFaces_(),
                solarCalc_,
                spectralDistribution_,
                dict_
            )
        );
    }

    reflectedFaces_->correct();

    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();
    const scalarField& V = mesh_.V();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();

    forAll(qrBf, patchID)
    {
        if (includePatches[patchID])
        {
            for (label bandi = 0; bandi < nBands_; ++bandi)
            {
                qrBf[patchID] +=
                reflectedFaces_->qreflective(bandi).boundaryField()[patchID];
            }
        }
        else
        {
            const scalarField& sf = mesh_.magSf().boundaryField()[patchID];
            const labelUList& cellis = patches[patchID].faceCells();

            for (label bandi = 0; bandi < nBands_; ++bandi)
            {
                forAll(cellis, i)
                {
                    const label celli = cellis[i];

                    Ru_[celli] +=
                        (
                            reflectedFaces_->qreflective(bandi).
                                boundaryField()[patchID][i] * sf[i]
                        )/V[celli];
                }
            }
        }
    }
}
void Foam::radiation::solarLoadTau::updateFluentScatteredReflection
(
    const labelList& hitFacesId,
    const scalarField& hitFacesTransmissivity,
    const labelHashSet& includePatches,
    const labelHashSet& includeMappedPatchBasePatches
)
{
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();

    const radiation::boundaryRadiationProperties& boundaryRadiation =
        radiation::boundaryRadiationProperties::New(mesh_);

    volScalarField::Boundary& qrBf =
        qr_.boundaryFieldRef();

    const scalarField& V = mesh_.V();

    const scalar scatteringFraction =
        dict_.lookupOrDefault<scalar>
        (
            "scatteringFraction",
            1.0
        );

    if
    (
        scatteringFraction < 0.0
     || scatteringFraction > 1.0
    )
    {
        FatalErrorInFunction
            << "scatteringFraction must be between 0 and 1. "
            << "Current value = " << scatteringFraction
            << exit(FatalError);
    }


    // ---------------------------------------------------------
    // STEP 1:
    // Calculate reflected power generated at directly hit
    // opaque surfaces
    // ---------------------------------------------------------

    scalar Qreflected = 0.0;

    const vector qPrim
    (
        solarCalc_.directSolarRad()
       *solarCalc_.direction()
    );

    for (label bandi = 0; bandi < nBands_; ++bandi)
    {
        forAll(hitFacesId, i)
        {
            const label facei = hitFacesId[i];

            const label patchID =
                patches.whichPatch(facei);

            if (patchID == -1)
            {
                continue;
            }

            const polyPatch& pp =
                patches[patchID];

            const label localFaceI =
                facei - pp.start();

            const vectorField& n =
                pp.faceNormals();

            // Cumulative transmissivity encountered by
            // the direct ray before reaching this surface
            const scalar rayTau =
                hitFacesTransmissivity[i];


            // Surface transmissivity
            const scalar tauSurface =
                boundaryRadiation.faceTransmissivity
                (
                    patchID,
                    localFaceI,
                    bandi,
                    solarCalc_.direction(),
                    0.0
                );


            // Fluent scattering-fraction treatment:
            // reflected direct energy from the first
            // opaque surface is added to the scattered budget
            if (tauSurface > SMALL)
            {
                continue;
            }


            const scalar alpha =
                boundaryRadiation.faceAbsorptivity
                (
                    patchID,
                    localFaceI,
                    bandi,
                    solarCalc_.direction(),
                    0.0
                );


            // Opaque surface:
            // rho = 1 - alpha
            const scalar rho =
                Foam::max
                (
                    scalar(0),
                    Foam::min
                    (
                        scalar(1),
                        scalar(1) - alpha
                    )
                );


            // Direct irradiation reaching the surface
            // IMPORTANT:
            // rayTau must be included because the beam may
            // already have passed through glass
            const scalar qIncident =
                Foam::max
                (
                    scalar(0),
                    (qPrim & n[localFaceI])
                )
               *rayTau
               *spectralDistribution_[bandi];


            const scalar area =
                mesh_.magSf().boundaryField()
                [patchID][localFaceI];


            // Reflected power [W]
            Qreflected +=
                qIncident
               *rho
               *area;
        }
    }


    // Sum reflected power over all processors
    reduce(Qreflected, sumOp<scalar>());


    // ---------------------------------------------------------
    // STEP 2:
    // Apply Fluent scattering fraction
    // ---------------------------------------------------------

    const scalar Qscattered =
        scatteringFraction
       *Qreflected;


    // ---------------------------------------------------------
    // STEP 3:
    // Calculate total participating surface area
    // ---------------------------------------------------------

    scalar participatingArea = 0.0;

    for (const label patchID : includePatches)
    {
        const scalarField& magSf =
            mesh_.magSf().boundaryField()[patchID];

        participatingArea += sum(magSf);
    }

    reduce(participatingArea, sumOp<scalar>());


    if (participatingArea <= VSMALL)
    {
        WarningInFunction
            << "Total participating area is zero. "
            << "Fluent-style scattered reflection skipped."
            << endl;

        return;
    }


    // ---------------------------------------------------------
    // STEP 4:
    // Uniform ambient reflected flux
    // ---------------------------------------------------------

    const scalar ambientReflectedFlux =
        Qscattered
       /participatingArea;


    Info<< nl
        << "FLUENT SCATTERED REFLECTION DEBUG" << nl
        << "    Qreflected          = "
        << Qreflected << " W" << nl
        << "    scatteringFraction  = "
        << scatteringFraction << nl
        << "    Qscattered          = "
        << Qscattered << " W" << nl
        << "    participatingArea   = "
        << participatingArea << " m2" << nl
        << "    ambientReflectedFlux= "
        << ambientReflectedFlux << " W/m2"
        << nl << endl;


    // ---------------------------------------------------------
    // STEP 5:
    // Add the same flux to every participating surface
    // ---------------------------------------------------------

    for (const label patchID : includePatches)
    {
        const polyPatch& pp =
            patches[patchID];

        const scalarField& sf =
            mesh_.magSf().boundaryField()[patchID];

        const labelUList& cellids =
            pp.faceCells();

        forAll(pp, faceI)
        {
            if (includeMappedPatchBasePatches[patchID])
            {
                // IMPORTANT:
                // Do NOT multiply by receiver absorptivity.
                // Fluent distributes internally scattered
                // solar load uniformly.
                qrBf[patchID][faceI] +=
                    ambientReflectedFlux;
            }
            else
            {
                const label celli =
                    cellids[faceI];

                Ru_[celli] +=
                    ambientReflectedFlux
                   *sf[faceI]
                   /V[celli];
            }
        }
    }
}


bool Foam::radiation::solarLoadTau::updateHitFaces()
{
    if (!hitFaces_)
    {
        const boundaryRadiationProperties& boundaryRadiation =
            boundaryRadiationProperties::New(mesh_);

        const labelList activeFaceZoneIds(boundaryRadiation.faceZoneIds());

        if (!activeFaceZoneIds.size())
        {
            hitFaces_.reset(new faceShading(mesh_, solarCalc_.direction()));
        }
        else
        {
            hitFaces_.reset
            (
                new faceShading
                (
                    mesh_,
                    faceShading::nonCoupledPatches(mesh_),
                    activeFaceZoneIds,
                    solarCalc_.direction()
                )
            );
        }

        return true;
    }
    else
    {
        switch (solarCalc_.sunDirectionModel())
        {
            case solarCalculator::mSunDirConstant:
            {
                return false;
                break;
            }
            case solarCalculator::mSunDirTracking:
            {
                const label updateIndex = label
                (
                    mesh_.time().value()/solarCalc_.sunTrackingUpdateInterval()
                );

                if (updateIndex > updateTimeIndex_)
                {
                    Info << "Updating Sun position..." << endl;
                    updateTimeIndex_ = updateIndex;
                    solarCalc_.correctSunDirection();
                    hitFaces_->direction() = solarCalc_.direction();
                    hitFaces_->correct();
                    return true;
                }
                break;
            }
        }
    }

    return false;
}


void Foam::radiation::solarLoadTau::updateAbsorptivity
(
    const labelHashSet& includePatches
)
{
    const boundaryRadiationProperties& boundaryRadiation =
        boundaryRadiationProperties::New(mesh_);

    for (const label patchID : includePatches)
    {
        absorptivity_[patchID].setSize(nBands_);
        for (label bandi = 0; bandi < nBands_; ++bandi)
        {
            absorptivity_[patchID][bandi] =
                boundaryRadiation.absorptivity(patchID, bandi);
        }
    }
}

Foam::labelList
Foam::radiation::solarLoadTau::filterVisibleHitFaces
(
    const labelList& hitFacesId
) const
{
    Info<< "SOLAR VISIBILITY CHECK: ENTER"
        << ", nCandidateFaces=" << hitFacesId.size()
        << endl;


    // ---------------------------------------------------------
    // No candidate direct-hit faces
    // ---------------------------------------------------------
    if (!hitFacesId.size())
    {
        return labelList();
    }


    const polyBoundaryMesh& patches =
        mesh_.boundaryMesh();


    const boundaryRadiationProperties& boundaryRadiation =
        boundaryRadiationProperties::New(mesh_);


    // ---------------------------------------------------------
    // 1. Find opaque boundary faces
    //
    // tau <= SMALL  -> opaque blocker
    // tau >  SMALL  -> transparent/semi-transparent,
    //                  therefore NOT used as a blocker here
    // ---------------------------------------------------------

    DynamicList<label> opaqueFaces;


    forAll(patches, patchI)
    {
        const polyPatch& pp =
            patches[patchI];


        // Skip processor / coupled boundaries
        if (pp.coupled())
        {
            continue;
        }


        const tmp<scalarField> tt =
            boundaryRadiation.transmissivity(patchI);


        const scalarField& t =
            tt.cref();


        forAll(t, localFaceI)
        {
            const scalar tau =
                max
                (
                    min(t[localFaceI], scalar(1)),
                    scalar(0)
                );


            const label meshFaceI =
                pp.start() + localFaceI;


            // Opaque surface
            if (tau <= SMALL)
            {
                opaqueFaces.append(meshFaceI);
            }
        }
    }


    Info<< "SOLAR VISIBILITY CHECK:"
        << " nOpaqueFaces=" << opaqueFaces.size()
        << endl;


    // ---------------------------------------------------------
    // No opaque surfaces -> all candidate faces remain visible
    // ---------------------------------------------------------
    if (!opaqueFaces.size())
    {
        labelList visible(hitFacesId.size());

        forAll(hitFacesId, i)
        {
            visible[i] = hitFacesId[i];
        }

        return visible;
    }


    // ---------------------------------------------------------
    // 2. Triangulate all opaque boundary faces
    // ---------------------------------------------------------

    const pointField& points =
        mesh_.points();


    const faceList& faces =
        mesh_.faces();


    DynamicList<labelledTri> triangles
    (
        2*opaqueFaces.size()
    );


    DynamicList<label> triToFace
    (
        2*opaqueFaces.size()
    );


    faceList triFaces;


    forAll(opaqueFaces, i)
    {
        const label meshFaceI =
            opaqueFaces[i];


        const face& f =
            faces[meshFaceI];


        triFaces.setSize
        (
            f.nTriangles(points)
        );


        label nTri = 0;


        f.triangles
        (
            points,
            nTri,
            triFaces
        );


        for (label triI = 0; triI < nTri; ++triI)
        {
            const face& tf =
                triFaces[triI];


            triangles.append
            (
                labelledTri
                (
                    tf[0],
                    tf[1],
                    tf[2],
                    0
                )
            );


            // Remember original OpenFOAM mesh face
            triToFace.append(meshFaceI);
        }
    }


    triangles.shrink();
    triToFace.shrink();


    // ---------------------------------------------------------
    // Build searchable opaque surface
    // ---------------------------------------------------------

    triSurface rawSurface
    (
        triangles,
        mesh_.points()
    );


    triSurface opaqueSurface
    (
        rawSurface.localFaces(),
        rawSurface.localPoints()
    );


    triSurfaceSearch opaqueSearch(opaqueSurface);


    // ---------------------------------------------------------
    // 3. Construct rays:
    //
    // candidate wall face -> Sun
    //
    // Same ray direction as calculateRayTransmissivity()
    // ---------------------------------------------------------

    const pointField& faceCentres =
        mesh_.faceCentres();


    const scalar domainSize =
        mesh_.bounds().mag();


    const scalar rayLength =
        5.0*domainSize;


    const vector sunDirection =
        solarCalc_.direction()
       /(mag(solarCalc_.direction()) + VSMALL);


    const scalar rayOffset =
        max
        (
            SMALL,
            1e-7*domainSize
        );


    pointField start(hitFacesId.size());
    pointField end(hitFacesId.size());


    forAll(hitFacesId, rayI)
    {
        const label faceI =
            hitFacesId[rayI];


        const point& fc =
            faceCentres[faceI];


        // Move slightly toward the Sun to avoid self-intersection
        start[rayI] =
            fc - sunDirection*rayOffset;


        end[rayI] =
            fc - sunDirection*rayLength;
    }


    // ---------------------------------------------------------
    // 4. Search all intersections with opaque boundaries
    // ---------------------------------------------------------

    List<List<pointIndexHit>> allHits
    (
        hitFacesId.size()
    );


    opaqueSearch.findLineAll
    (
        start,
        end,
        allHits
    );


    // ---------------------------------------------------------
    // 5. Keep only genuinely visible faces
    // ---------------------------------------------------------

    DynamicList<label> visibleFaces
    (
        hitFacesId.size()
    );


    label nBlocked = 0;


    forAll(hitFacesId, rayI)
    {
        const label targetFaceI =
            hitFacesId[rayI];


        const List<pointIndexHit>& hits =
            allHits[rayI];


        bool blocked = false;

        label blockerFaceI = -1;


        forAll(hits, hitI)
        {
            if (!hits[hitI].hit())
            {
                continue;
            }


            const label triI =
                hits[hitI].index();


            if
            (
                triI < 0
             || triI >= triToFace.size()
            )
            {
                continue;
            }


            const label hitMeshFaceI =
                triToFace[triI];


            // -------------------------------------------------
            // Ignore accidental intersection with the target
            // wall face itself
            // -------------------------------------------------
            if (hitMeshFaceI == targetFaceI)
            {
                continue;
            }


            blockerFaceI =
                hitMeshFaceI;


            blocked = true;

            break;
        }


        // -----------------------------------------------------
        // Get target patch information for debugging
        // -----------------------------------------------------

        const label targetPatchI =
            patches.whichPatch(targetFaceI);


        word targetPatchName("unknown");

        label targetLocalFaceI = -1;


        if (targetPatchI >= 0)
        {
            targetPatchName =
                patches[targetPatchI].name();


            targetLocalFaceI =
                targetFaceI
              - patches[targetPatchI].start();
        }


        // -----------------------------------------------------
        // Visible -> retain candidate direct-hit face
        // -----------------------------------------------------

        if (!blocked)
        {
            visibleFaces.append(targetFaceI);


            // Only print wall__4 for detailed debugging
            if (targetPatchName == "wall__4")
            {
                Info<< "VISIBILITY DEBUG:"
                    << " patch=" << targetPatchName
                    << ", localFace=" << targetLocalFaceI
                    << ", meshFace=" << targetFaceI
                    << ", result=VISIBLE"
                    << endl;
            }
        }


        // -----------------------------------------------------
        // Blocked -> remove from direct-hit list
        // -----------------------------------------------------

        else
        {
            ++nBlocked;


            const label blockerPatchI =
                patches.whichPatch(blockerFaceI);


            word blockerPatchName("unknown");

            label blockerLocalFaceI = -1;


            if (blockerPatchI >= 0)
            {
                blockerPatchName =
                    patches[blockerPatchI].name();


                blockerLocalFaceI =
                    blockerFaceI
                  - patches[blockerPatchI].start();
            }


            // Print all wall__4 blockage information
            if (targetPatchName == "wall__4")
            {
                Info<< "VISIBILITY DEBUG:"
                    << " patch=" << targetPatchName
                    << ", localFace=" << targetLocalFaceI
                    << ", meshFace=" << targetFaceI
                    << ", result=BLOCKED"
                    << ", blockerPatch=" << blockerPatchName
                    << ", blockerLocalFace=" << blockerLocalFaceI
                    << ", blockerMeshFace=" << blockerFaceI
                    << endl;
            }
        }
    }


    // ---------------------------------------------------------
    // Convert DynamicList -> labelList
    // ---------------------------------------------------------

    labelList filteredFaces
    (
        visibleFaces.size()
    );


    forAll(visibleFaces, i)
    {
        filteredFaces[i] =
            visibleFaces[i];
    }


    // ---------------------------------------------------------
    // Summary
    // ---------------------------------------------------------

    Info<< "SOLAR VISIBILITY CHECK:"
        << " candidates=" << hitFacesId.size()
        << ", visible=" << filteredFaces.size()
        << ", blocked=" << nBlocked
        << endl;


    return filteredFaces;
}

void Foam::radiation::solarLoadTau::fluentAngularOpticalProperties
(
    const scalar tau0In,
    const scalar alpha0In,
    const scalar muIn,
    scalar& tauTheta,
    scalar& rhoTheta,
    scalar& alphaTheta
) const
{
    // ---------------------------------------------------------
    // Clamp input properties
    // ---------------------------------------------------------

    const scalar tau0 =
        min(max(tau0In, scalar(0)), scalar(1));

    const scalar alpha0 =
        min(max(alpha0In, scalar(0)), scalar(1));

    const scalar mu =
        min(max(muIn, scalar(0)), scalar(1));


    // ---------------------------------------------------------
    // Normal-incidence reflectivity
    //
    // tau0 + alpha0 + rho0 = 1
    // ---------------------------------------------------------

    scalar rho0 =
        scalar(1) - tau0 - alpha0;


    if (rho0 < -SMALL)
    {
        WarningInFunction
            << "Invalid glazing optical properties: "
            << "tau0 + alpha0 = "
            << tau0 + alpha0
            << " > 1"
            << endl;
    }


    rho0 =
        min(max(rho0, scalar(0)), scalar(1));


    const scalar mu2 = mu*mu;
    const scalar mu3 = mu2*mu;
    const scalar mu4 = mu2*mu2;


    scalar fTau = 0.0;
    scalar fRho = 0.0;


    // ---------------------------------------------------------
    // Finlayson-Arasteh correlation
    //
    // tau0 > 0.645 : clear glass
    // tau0 <=0.645 : bronze glass
    // ---------------------------------------------------------

    if (tau0 > 0.645)
    {
        // Clear-glass transmissivity correction
        fTau =
            -0.0015
          + 3.355*mu
          - 3.840*mu2
          + 1.460*mu3
          + 0.0288*mu4;


        // Clear-glass reflectivity correction
        fRho =
             0.999
          - 0.563*mu
          + 2.043*mu2
          - 2.532*mu3
          + 1.054*mu4
          - fTau;
    }
    else
    {
        // Bronze-glass transmissivity correction
        fTau =
            -0.002
          + 2.813*mu
          - 2.341*mu2
          - 0.05725*mu3
          + 0.599*mu4;


        // Bronze-glass reflectivity correction
        fRho =
             0.997
          - 1.868*mu
          + 6.513*mu2
          - 7.862*mu3
          + 3.225*mu4
          - fTau;
    }


    // Numerical protection
    fTau =
        min(max(fTau, scalar(0)), scalar(1));

    fRho =
        min(max(fRho, scalar(0)), scalar(1));


    // ---------------------------------------------------------
    // Actual optical properties at incidence angle theta
    // ---------------------------------------------------------

    tauTheta =
        tau0*fTau;


    rhoTheta =
        rho0*(scalar(1) - fRho)
      + fRho;


    // Energy conservation
    alphaTheta =
        scalar(1)
      - tauTheta
      - rhoTheta;


    tauTheta =
        min(max(tauTheta, scalar(0)), scalar(1));

    rhoTheta =
        min(max(rhoTheta, scalar(0)), scalar(1));

    alphaTheta =
        min(max(alphaTheta, scalar(0)), scalar(1));
}
// add 
Foam::scalarField
Foam::radiation::solarLoadTau::calculateRayTransmissivity
(
    const labelList& hitFacesId
) const
{
    // ---------------------------------------------------------
    // Fluent-style angular transmissivity correlation
    //
    // tau0 : normal-incidence transmissivity
    // mu   : cos(theta), theta = incidence angle
    //
    // For tau0 > 0.645  -> clear-glass correlation
    // For tau0 <= 0.645 -> bronze-glass correlation
    // ---------------------------------------------------------
    const auto fluentAngularTau =
    []
    (
        const scalar tau0,
        const scalar muIn
    ) -> scalar
    {
        // Clamp cos(theta) to [0,1]
        const scalar mu =
            min
            (
                max(muIn, scalar(0)),
                scalar(1)
            );

        const scalar mu2 = mu*mu;
        const scalar mu3 = mu2*mu;
        const scalar mu4 = mu2*mu2;

        scalar angularFactor = 1.0;


        // -----------------------------------------------------
        // Clear-glass angular correlation
        // -----------------------------------------------------
        if (tau0 > 0.645)
        {
            angularFactor =
                -0.0015
              + 3.355*mu
              - 3.840*mu2
              + 1.460*mu3
              + 0.0288*mu4;
        }


        // -----------------------------------------------------
        // Bronze-glass angular correlation
        // -----------------------------------------------------
        else
        {
            angularFactor =
                -0.002
              + 2.813*mu
              - 2.341*mu2
              - 0.05725*mu3
              + 0.599*mu4;
        }


        // Numerical protection
        angularFactor =
            min
            (
                max(angularFactor, scalar(0)),
                scalar(1)
            );


        // Actual transmissivity at incidence angle theta
        scalar tauTheta =
            tau0*angularFactor;


        tauTheta =
            min
            (
                max(tauTheta, scalar(0)),
                scalar(1)
            );


        return tauTheta;
    };


    // Start with full transmission for every direct solar ray
    scalarField rayTau(hitFacesId.size(), 1.0);


    Info<< "SOLAR TAU CHECK: calculateRayTransmissivity ENTER"
        << ", nHitFaces=" << hitFacesId.size()
        << endl;


    if (!hitFacesId.size())
    {
        return rayTau;
    }


    const polyBoundaryMesh& patches =
        mesh_.boundaryMesh();


    const boundaryRadiationProperties& boundaryRadiation =
        boundaryRadiationProperties::New(mesh_);


    // Store normal-incidence transmissivity of every mesh face
    scalarField faceTau(mesh_.nFaces(), 0.0);


    // IMPORTANT:
    // Include every face with tau > 0.
    //
    // Previously:
    //     0 < tau < 1
    //
    // But Fluent applies angular correction even when tau0 = 1.
    //
    DynamicList<label> transmissiveFaces;


    // ---------------------------------------------------------
    // 1. Find transparent / semi-transparent boundary faces
    // ---------------------------------------------------------
    forAll(patches, patchI)
    {
        const polyPatch& pp =
            patches[patchI];


        // Skip processor/coupled boundaries
        if (pp.coupled())
        {
            continue;
        }


        const tmp<scalarField> tt =
            boundaryRadiation.transmissivity(patchI);


        const scalarField& t =
            tt.cref();


        forAll(t, localFaceI)
        {
            const scalar tau =
                max
                (
                    min(t[localFaceI], scalar(1)),
                    scalar(0)
                );


            const label meshFaceI =
                pp.start() + localFaceI;


            faceTau[meshFaceI] =
                tau;


            // -------------------------------------------------
            // IMPORTANT CHANGE:
            //
            // Fluent uses angular correction even for
            // normal-incidence tau0 = 1.
            //
            // Therefore do NOT use:
            //
            // tau < 1 - SMALL
            //
            // -------------------------------------------------
            if (tau > SMALL)
            {
                transmissiveFaces.append(meshFaceI);
            }
        }
    }


    Info<< "solarLoadTau: number of transmissive faces = "
        << transmissiveFaces.size()
        << endl;


    // No transmissive surface
    if (!transmissiveFaces.size())
    {
        return rayTau;
    }


    // ---------------------------------------------------------
    // 2. Convert transmissive mesh faces into triangles
    // ---------------------------------------------------------

    const pointField& points =
        mesh_.points();


    const faceList& faces =
        mesh_.faces();


    DynamicList<labelledTri> triangles
    (
        2*transmissiveFaces.size()
    );


    DynamicList<label> triToFace
    (
        2*transmissiveFaces.size()
    );


    faceList triFaces;


    forAll(transmissiveFaces, i)
    {
        const label meshFaceI =
            transmissiveFaces[i];


        const face& f =
            faces[meshFaceI];


        triFaces.setSize
        (
            f.nTriangles(points)
        );


        label nTri = 0;


        f.triangles
        (
            points,
            nTri,
            triFaces
        );


        for (label triI = 0; triI < nTri; ++triI)
        {
            const face& tf =
                triFaces[triI];


            triangles.append
            (
                labelledTri
                (
                    tf[0],
                    tf[1],
                    tf[2],
                    0
                )
            );


            // Remember which original mesh face generated
            // this triangle
            triToFace.append(meshFaceI);
        }
    }


    triangles.shrink();
    triToFace.shrink();


    // Global-point-numbered surface
    triSurface rawSurface
    (
        triangles,
        mesh_.points()
    );


    // Local-point-numbered surface
    triSurface glassSurface
    (
        rawSurface.localFaces(),
        rawSurface.localPoints()
    );


    // Search object for ray/glass intersections
    triSurfaceSearch glassSearch(glassSurface);


    // ---------------------------------------------------------
    // 3. Shoot a ray from every direct-hit face toward the Sun
    // ---------------------------------------------------------

    const pointField& faceCentres =
        mesh_.faceCentres();


    const scalar domainSize =
        mesh_.bounds().mag();


    const scalar rayLength =
        5.0*domainSize;


    const vector sunDirection =
        solarCalc_.direction()
       /(mag(solarCalc_.direction()) + VSMALL);


    // Small displacement avoids hitting the target face itself
    const scalar rayOffset =
        max
        (
            SMALL,
            1e-7*domainSize
        );


    pointField start(hitFacesId.size());
    pointField end(hitFacesId.size());


    forAll(hitFacesId, rayI)
    {
        const label faceI =
            hitFacesId[rayI];


        const point& fc =
            faceCentres[faceI];


        // solarCalc direction is the direction of incoming
        // radiation.
        //
        // Trace backwards toward the Sun.
        start[rayI] =
            fc - sunDirection*rayOffset;


        end[rayI] =
            fc - sunDirection*rayLength;
    }


    // ---------------------------------------------------------
    // 4. Find all glass intersections along each ray
    // ---------------------------------------------------------

    List<List<pointIndexHit>> allHits
    (
        hitFacesId.size()
    );


    glassSearch.findLineAll
    (
        start,
        end,
        allHits
    );


    // ---------------------------------------------------------
    // 5. Apply Fluent-style angle-dependent transmissivity
    // ---------------------------------------------------------

    label nAngularHits = 0;
    label nDebugPrint = 0;


    forAll(allHits, rayI)
    {
        const List<pointIndexHit>& hits =
            allHits[rayI];


        // -----------------------------------------------------
        // Prevent the same original mesh face from being
        // multiplied twice if the ray happens to intersect
        // a triangulation edge.
        // -----------------------------------------------------
        DynamicList<label> processedFaces;


        forAll(hits, hitI)
        {
            if (!hits[hitI].hit())
            {
                continue;
            }


            const label triI =
                hits[hitI].index();


            if
            (
                triI < 0
             || triI >= triToFace.size()
            )
            {
                continue;
            }


            const label meshFaceI =
                triToFace[triI];


            // -------------------------------------------------
            // Check whether this original mesh face has already
            // been processed for the current ray.
            // -------------------------------------------------
            bool alreadyProcessed = false;


            forAll(processedFaces, processedI)
            {
                if
                (
                    processedFaces[processedI]
                 == meshFaceI
                )
                {
                    alreadyProcessed = true;
                    break;
                }
            }


            if (alreadyProcessed)
            {
                continue;
            }


            processedFaces.append(meshFaceI);


            // -------------------------------------------------
            // Normal-incidence transmissivity from
            // boundaryRadiationProperties
            // -------------------------------------------------
            const scalar tau0 =
                faceTau[meshFaceI];


            // -------------------------------------------------
            // Glass face normal
            //
            // primitiveMesh::faceAreas() gives the mesh-face
            // area vector.
            // -------------------------------------------------
            const vector& Sf =
                mesh_.faceAreas()[meshFaceI];


            const vector nGlass =
                Sf/(mag(Sf) + VSMALL);


            // -------------------------------------------------
            // Incidence-angle cosine
            //
            // theta = angle between the solar ray and glass
            // normal.
            //
            // abs() makes the result independent of the
            // arbitrary orientation of the mesh face normal.
            // -------------------------------------------------
            const scalar mu =
                min
                (
                    max
                    (
                        mag(sunDirection & nGlass),
                        scalar(0)
                    ),
                    scalar(1)
                );


            // -------------------------------------------------
            // Fluent-style angle-dependent transmissivity
            // -------------------------------------------------
            const scalar tauTheta =
                fluentAngularTau
                (
                    tau0,
                    mu
                );


            // -------------------------------------------------
            // Multiple glazing surfaces along the same ray
            // multiply sequentially
            // -------------------------------------------------
            rayTau[rayI] *= tauTheta;


            ++nAngularHits;


            // -------------------------------------------------
            // Debug output - only first 10 intersections
            // -------------------------------------------------
            if (nDebugPrint < 10)
            {
                Info<< "GLAZING ANGLE DEBUG:"
                    << " ray=" << rayI
                    << ", meshFace=" << meshFaceI
                    << ", nGlass=" << nGlass
                    << ", mu=" << mu
                    << ", tau0=" << tau0
                    << ", tauTheta=" << tauTheta
                    << ", accumulatedRayTau="
                    << rayTau[rayI]
                    << endl;


                ++nDebugPrint;
            }
        }
    }


    // ---------------------------------------------------------
    // 6. Summary
    // ---------------------------------------------------------

    label nAttenuated = 0;


    scalar minRayTau = 1.0;
    scalar maxRayTau = 0.0;


    forAll(rayTau, rayI)
    {
        minRayTau =
            min
            (
                minRayTau,
                rayTau[rayI]
            );


        maxRayTau =
            max
            (
                maxRayTau,
                rayTau[rayI]
            );


        if
        (
            rayTau[rayI]
          < scalar(1) - SMALL
        )
        {
            ++nAttenuated;
        }
    }


    Info<< "solarLoadTau DEBUG:"
        << " nRays = " << rayTau.size()
        << ", nAngularHits = " << nAngularHits
        << ", nAttenuated = " << nAttenuated
        << ", minRayTau = " << minRayTau
        << ", maxRayTau = " << maxRayTau
        << endl;


    return rayTau;
}

void Foam::radiation::solarLoadTau::updateGlassDirectAbsorption
(
    const labelHashSet& includeMappedPatchBasePatches
)

{
    Info<< "GLASS ABSORPTION CHECK: ENTER" << endl;


    const polyBoundaryMesh& patches =
        mesh_.boundaryMesh();


    const boundaryRadiationProperties& boundaryRadiation =
        boundaryRadiationProperties::New(mesh_);


    // ---------------------------------------------------------
    // Store transmissivity for all mesh faces
    // ---------------------------------------------------------

    scalarField faceTau(mesh_.nFaces(), 0.0);


    DynamicList<label> glassFaces;


    // ---------------------------------------------------------
    // 1. Find transmissive glass faces
    // ---------------------------------------------------------

    forAll(patches, patchI)
    {
        const polyPatch& pp =
            patches[patchI];


        if (pp.coupled())
        {
            continue;
        }


        const tmp<scalarField> tt =
            boundaryRadiation.transmissivity(patchI);


        const scalarField& t =
            tt.cref();


        forAll(t, localFaceI)
        {
            const scalar tau0 =
                min
                (
                    max(t[localFaceI], scalar(0)),
                    scalar(1)
                );


            const label meshFaceI =
                pp.start() + localFaceI;


            faceTau[meshFaceI] =
                tau0;


            // tau > 0 -> transmissive surface
            if (tau0 > SMALL)
            {
                glassFaces.append(meshFaceI);
            }
        }
    }


    glassFaces.shrink();


    Info<< "GLASS ABSORPTION CHECK:"
        << " nGlassFaces=" << glassFaces.size()
        << endl;


    if (!glassFaces.size())
    {
        return;
    }


    // ---------------------------------------------------------
    // 2. Convert DynamicList to labelList
    // ---------------------------------------------------------

    labelList glassFaceList(glassFaces.size());


    forAll(glassFaces, i)
    {
        glassFaceList[i] =
            glassFaces[i];
    }


    // ---------------------------------------------------------
    // 3. Check whether glass faces actually see the Sun
    //
    // Re-use the opaque visibility filter already implemented
    // ---------------------------------------------------------

    const labelList visibleGlassFaces =
        filterVisibleHitFaces(glassFaceList);
    


    Info<< "GLASS ABSORPTION CHECK:"
        << " visibleGlassFaces="
        << visibleGlassFaces.size()
        << endl;
    
    const scalarField upstreamRayTau =
    calculateRayTransmissivity
    (
        visibleGlassFaces
    );
    // ---------------------------------------------------------
    // 4. Solar direction
    // ---------------------------------------------------------

    const vector sunDirection =
        solarCalc_.direction()
       /(mag(solarCalc_.direction()) + VSMALL);


    const scalar directSolarRad =
        solarCalc_.directSolarRad();


    // Existing qr boundary field
    volScalarField::Boundary& qrBf =
        qr_.boundaryFieldRef();


    const scalarField& V =
        mesh_.V();


    label nDebugPrint = 0;


    // ---------------------------------------------------------
    // 5. Calculate glass absorption for each spectral band
    // ---------------------------------------------------------

    for (label bandi = 0; bandi < nBands_; ++bandi)
    {
        volScalarField::Boundary& qprimaryBf =
            qprimaryRad_[bandi].boundaryFieldRef();


        forAll(visibleGlassFaces, i)
        {
            const label meshFaceI =
                visibleGlassFaces[i];


            const label patchI =
                patches.whichPatch(meshFaceI);


            if (patchI < 0)
            {
                continue;
            }


            const polyPatch& pp =
                patches[patchI];


            const label localFaceI =
                meshFaceI - pp.start();


            // -------------------------------------------------
            // Normal-incidence transmissivity
            // -------------------------------------------------

            const scalar tau0 =
                faceTau[meshFaceI];


            if (tau0 <= SMALL)
            {
                continue;
            }


            // -------------------------------------------------
            // Normal-incidence absorptivity
            //
            // Use the same absorptivity already used by
            // updateDirectHitRadiation()
            // -------------------------------------------------

            const scalar alpha0 =
                min
                (
                    max
                    (
                        absorptivity_[patchI][bandi]()
                        [localFaceI],
                        scalar(0)
                    ),
                    scalar(1)
                );


            // -------------------------------------------------
            // Glass face normal
            // -------------------------------------------------

            const vector& Sf =
                mesh_.faceAreas()[meshFaceI];


            const vector nGlass =
                Sf/(mag(Sf) + VSMALL);


            // -------------------------------------------------
            // Incidence angle
            //
            // mu = cos(theta) = |s . ng|
            // -------------------------------------------------

            const scalar mu =
                min
                (
                    max
                    (
                        mag(sunDirection & nGlass),
                        scalar(0)
                    ),
                    scalar(1)
                );


            // -------------------------------------------------
            // Angle-corrected optical properties
            // -------------------------------------------------

            scalar tauTheta = 0.0;
            scalar rhoTheta = 0.0;
            scalar alphaTheta = 0.0;


            fluentAngularOpticalProperties
            (
                tau0,
                alpha0,
                mu,
                tauTheta,
                rhoTheta,
                alphaTheta
            );


            // -------------------------------------------------
            // Incident direct solar flux on glass
            //
            // q_inc = DNI * cos(theta)
            // -------------------------------------------------

            const scalar rayTauUpstream =
            upstreamRayTau[i];


            const scalar qIncident =
            directSolarRad
            *mu
            *rayTauUpstream;


            // -------------------------------------------------
            // Absorbed solar flux
            //
            // q_abs = q_inc * alpha(theta)
            // -------------------------------------------------

            const scalar dqGlassAbs =
                qIncident
               *alphaTheta
               *spectralDistribution_[bandi];


            // -------------------------------------------------
            // Add to glass qprimaryRad
            // -------------------------------------------------

            qprimaryBf[patchI][localFaceI] +=
                dqGlassAbs;


            // -------------------------------------------------
            // Same energy-routing logic as direct solar wall
            // -------------------------------------------------

            if (includeMappedPatchBasePatches.found(patchI))
            {
                qrBf[patchI][localFaceI] +=
                    dqGlassAbs;
            }
            else
            {
                const vectorField& sf =
                    mesh_.Sf().boundaryField()[patchI];

                const label celli =
                    pp.faceCells()[localFaceI];

                Ru_[celli] +=
                    dqGlassAbs
                *mag(sf[localFaceI])
                /V[celli];
            }

            // -------------------------------------------------
            // Debug output
            // -------------------------------------------------

            if (nDebugPrint < 20)
            {
                Info<< "GLASS ABS DEBUG:"
                    << " patch=" << pp.name()
                    << ", face=" << localFaceI
                    << ", mu=" << mu
                    << ", tau0=" << tau0
                    << ", alpha0=" << alpha0
                    << ", tauTheta=" << tauTheta
                    << ", rhoTheta=" << rhoTheta
                    << ", upstreamTau=" << rayTauUpstream
                    << ", alphaTheta=" << alphaTheta
                    << ", qIncident=" << qIncident
                    << ", qAbs=" << dqGlassAbs
                    << endl;


                ++nDebugPrint;
            }
        }
    }
}




void Foam::radiation::solarLoadTau::updateDirectHitRadiation
(
    const labelList& hitFacesId,
    const scalarField& hitFacesTransmissivity,
    const labelHashSet& includeMappedPatchBasePatches
)
{
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();
    const scalarField& V = mesh_.V();
    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();

    // Reset qr and qrPrimary
    qrBf = 0.0;

    for (label bandi = 0; bandi < nBands_; ++bandi)
    {
        volScalarField::Boundary& qprimaryBf =
            qprimaryRad_[bandi].boundaryFieldRef();

        qprimaryBf = 0.0;

        forAll(hitFacesId, i)
        {
            const label facei = hitFacesId[i];

            const scalar rayTau =
                hitFacesTransmissivity[i];

            const label patchID =
                patches.whichPatch(facei);

            if (patchID == -1)
            {
                continue;
            }

            const polyPatch& pp = patches[patchID];
            const label localFaceI = facei - pp.start();

            const vector qPrim
            (
                solarCalc_.directSolarRad()
               *solarCalc_.direction()
            );

            Info<< "SOLAR INPUT DEBUG:"
                << " directSolarRad=" << solarCalc_.directSolarRad()
                << " direction=" << solarCalc_.direction()
                << endl;

            const vectorField& n = pp.faceNormals();

            const scalar dqPrimary =
                (qPrim & n[localFaceI])
               *rayTau
               *spectralDistribution_[bandi]
               *absorptivity_[patchID][bandi]()[localFaceI];

            Info<< "PRIMARY DEBUG:"
                << " patch=" << pp.name()
                << " face=" << localFaceI
                << " rayTau=" << rayTau
                << " qDotN=" << (qPrim & n[localFaceI])
                << " alpha="
                << absorptivity_[patchID][bandi]()[localFaceI]
                << " dqPrimary=" << dqPrimary
                << endl;

            qprimaryBf[patchID][localFaceI] += dqPrimary;

            if (includeMappedPatchBasePatches[patchID])
            {
                qrBf[patchID][localFaceI] += dqPrimary;
            }
            else
            {
                const vectorField& sf =
                    mesh_.Sf().boundaryField()[patchID];

                const label celli =
                    pp.faceCells()[localFaceI];

                Ru_[celli] +=
                    dqPrimary
                   *mag(sf[localFaceI])
                   /V[celli];
            }
        }
    }

    // Debug AFTER direct radiation has actually been calculated
    const label wall6PatchID =
        mesh_.boundaryMesh().findPatchID("wall__6");

    if
    (
        wall6PatchID >= 0
     && qr_.boundaryField()[wall6PatchID].size() > 20
    )
    {
        Info<< "AFTER DIRECT: wall__6 face20 qr = "
            << qr_.boundaryField()[wall6PatchID][20]
            << endl;
    }
}


void Foam::radiation::solarLoadTau::updateSkyDiffusiveRadiation
(
    const labelHashSet& includePatches,
    const labelHashSet& includeMappedPatchBasePatches
)
{
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();
    const scalarField& V = mesh_.V();
    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();

    switch(solarCalc_.sunLoadModel())
    {
        case solarCalculator::mSunLoadFairWeatherConditions:
        case solarCalculator::mSunLoadTheoreticalMaximum:
        {
            for (const label patchID : includePatches)
            {
                const polyPatch& pp = patches[patchID];
                const scalarField& sf = mesh_.magSf().boundaryField()[patchID];

                const vectorField n = pp.faceNormals();
                const labelList& cellids = pp.faceCells();

                // Calculate diffusive radiance
                // contribution from sky and ground
                tmp<scalarField> tdiffuseSolarRad =
                    solarCalc_.diffuseSolarRad(n);
                const scalarField& diffuseSolarRad = tdiffuseSolarRad.cref();

                forAll(n, facei)
                {
                    const label celli = cellids[facei];
                    if (includeMappedPatchBasePatches[patchID])
                    {
                        for (label bandi = 0; bandi < nBands_; ++bandi)
                        {
                            qrBf[patchID][facei] +=
                                diffuseSolarRad[facei]
                              * spectralDistribution_[bandi]
                              * absorptivity_[patchID][bandi]()[facei];
                        }
                    }
                    else
                    {
                        for (label bandi = 0; bandi < nBands_; ++bandi)
                        {
                            Ru_[celli] +=
                                diffuseSolarRad[facei]
                              * spectralDistribution_[bandi]
                              * absorptivity_[patchID][bandi]()[facei]
                              * sf[facei]/V[celli];
                        }
                    }
                }
            }
        }
        break;

        case solarCalculator::mSunLoadConstant:
        case solarCalculator::mSunLoadTimeDependent:
        {
            for (const label patchID : includePatches)
            {
                const polyPatch& pp = patches[patchID];
                const scalarField& sf = mesh_.magSf().boundaryField()[patchID];

                const labelList& cellids = pp.faceCells();
                forAll(pp, facei)
                {
                    const label celli = cellids[facei];
                    if (includeMappedPatchBasePatches[patchID])
                    {
                        for (label bandi = 0; bandi < nBands_; ++bandi)
                        {
                            qrBf[patchID][facei] +=
                                solarCalc_.diffuseSolarRad()
                              * spectralDistribution_[bandi]
                              * absorptivity_[patchID][bandi]()[facei];
                        }
                    }
                    else
                    {
                        for (label bandi = 0; bandi < nBands_; ++bandi)
                        {
                            Ru_[celli] +=
                                (
                                    spectralDistribution_[bandi]
                                  * absorptivity_[patchID][bandi]()[facei]
                                  * solarCalc_.diffuseSolarRad()
                                )*sf[facei]/V[celli];
                        }
                    }
                }
            }
            break;
        }
    }
}


void Foam::radiation::solarLoadTau::initialise(const dictionary& coeffs)
{
    spectralDistributions_.reset
    (
        Function1<scalarField>::New
        (
            "spectralDistribution",
            coeffs,
            &mesh_
        )
    );

    spectralDistribution_ =
        spectralDistributions_->value(mesh_.time().timeOutputValue());

    nBands_ = spectralDistribution_.size();

    spectralDistribution_ =
        spectralDistribution_/sum(spectralDistribution_);

    qprimaryRad_.setSize(nBands_);

    forAll(qprimaryRad_, bandi)
    {
        qprimaryRad_.set
        (
            bandi,
            new volScalarField
            (
                IOobject
                (
                    "qprimaryRad_" + Foam::name(bandi) ,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh_,
                dimensionedScalar(dimMass/pow3(dimTime), Zero)
            )
        );
    }

    coeffs.readIfPresent("solidCoupled", solidCoupled_);
    coeffs.readIfPresent("wallCoupled", wallCoupled_);
    coeffs.readIfPresent("updateAbsorptivity", updateAbsorptivity_);
    coeffs.readEntry("useReflectedRays", useReflectedRays_);
    coeffs.readIfPresent("useDirectSolar", useDirectSolar_);

    (void) updateHitFaces();
}

/*
void Foam::radiation::solarLoad::calculateQdiff
(
    const labelHashSet& includePatches,
    const labelHashSet& includeMappedPatchBasePatches
)
{
    scalarListIOList FmyProc
    (
        IOobject
        (
            "F",
            mesh_.facesInstance(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );


    if (!coarseMesh_ && !finalAgglom_.empty())
    {
        coarseMesh_.reset
        (
            new singleCellFvMesh
            (
                IOobject
                (
                    "coarse:" + mesh_.name(),
                    mesh_.polyMesh::instance(),
                    mesh_.time(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                finalAgglom_
            )
        );
    }

    label nLocalVFCoarseFaces = 0;
    forAll(includePatches_, i)
    {
        const label patchI = includePatches_[i];
        nLocalVFCoarseFaces += coarseMesh_->boundaryMesh()[patchI].size();
    }

    const label totalFVNCoarseFaces =
        returnReduce(nLocalVFCoarseFaces, sumOp<label>());

    // Calculate weighted absorptivity on coarse patches
    List<scalar> localCoarseEave(nLocalVFCoarseFaces);
    List<scalar> localTave(nLocalVFCoarseFaces);
    List<scalar> localCoarsePartialArea(nLocalVFCoarseFaces);
    List<vector> localCoarseNorm(nLocalVFCoarseFaces);

    scalarField compactCoarseEave(map_->constructSize(), 0.0);
    scalarField compactCoarseTave(map_->constructSize(), 0.0);

    scalarField compactCoarsePartialArea(map_->constructSize(), 0.0);

    vectorList compactCoarseNorm(map_->constructSize(), Zero);

    const boundaryRadiationProperties& boundaryRadiation =
        boundaryRadiationProperties::New(mesh_);

    coarseToFine_.setSize(includePatches_.size());

    const labelList& hitFacesId = hitFaces_->rayStartFaces();

    label startI = 0;
    label compactI = 0;
    forAll(includePatches_, i)
    {
        const label patchID = includePatches_[i];
        const polyPatch& pp = mesh_.boundaryMesh()[patchID];

        const polyPatch& cpp = coarseMesh_->boundaryMesh()[patchID];

        const labelList& agglom = finalAgglom_[patchID];

        if (agglom.size() > 0)
        {
            label nAgglom = max(agglom) + 1;
            coarseToFine_[i] = invertOneToMany(nAgglom, agglom);
        }

        // Weight emissivity by spectral distribution
        scalarField e(pp.size(), 0.0);

        for (label bandi = 0; bandi < nBands_; bandi++)
        {
            const tmp<scalarField> te =
                spectralDistribution_[bandi]
               *boundaryRadiation.diffReflectivity(patchID, bandi);
            e += te();
        }

        scalarList Eave(cpp.size(), 0.0);
        scalarList Tave(cpp.size(), 0.0);

        const scalarField& sf = mesh_.magSf().boundaryField()[patchID];
        const scalarField& Tf = T_.boundaryField()[patchID];

        const labelList& coarsePatchFace=coarseMesh_->patchFaceMap()[patchID];

        forAll(cpp, coarseI)
        {
            const label coarseFaceID = coarsePatchFace[coarseI];
            const labelList& fineFaces = coarseToFine_[i][coarseFaceID];

            UIndirectList<scalar> fineSf(sf, fineFaces);
            scalar fineArea = sum(fineSf());

            scalar fullArea = 0.0;
            forAll(fineFaces, j)
            {
                label facei = fineFaces[j];
                label globalFaceI = facei + pp.start();

                if (hitFacesId.found(globalFaceI))
                {
                    fullArea += sf[facei];
                }
                Eave[coarseI] += (e[facei]*sf[facei])/fineArea;
                Tave[coarseI] += (pow4(Tf[facei])*sf[facei])/fineArea;
            }
            localCoarsePartialArea[compactI++] = fullArea/fineArea;
        }

        SubList<scalar>
        (
            localCoarseEave,
            Eave.size(),
            startI
        ) = Eave;

        SubList<scalar>
        (
            localTave,
            Tave.size(),
            startI
        ) = Tave;

        const vectorList coarseNSf = cpp.faceNormals();
        SubList<vector>
        (
            localCoarseNorm,
            cpp.size(),
            startI
        ) = coarseNSf;

        startI += cpp.size();
    }


    SubList<scalar>(compactCoarsePartialArea, nLocalVFCoarseFaces) =
        localCoarsePartialArea;

    SubList<scalar>(compactCoarseEave, nLocalVFCoarseFaces) =
        localCoarseEave;

    SubList<scalar>(compactCoarseTave, nLocalVFCoarseFaces) =
        localTave;

    SubList<vector>(compactCoarseNorm, nLocalVFCoarseFaces) =
        localCoarseNorm;

    map_->distribute(compactCoarsePartialArea);
    map_->distribute(compactCoarseEave);
    map_->distribute(compactCoarseTave);
    map_->distribute(compactCoarseNorm);


    // Calculate coarse hitFaces and Sun direct hit heat fluxes
    scalarList localqDiffusive(nLocalVFCoarseFaces, Zero);

    label locaFaceI = 0;
    forAll(includePatches_, i)
    {
        const label patchID = includePatches_[i];
        const polyPatch& pp = coarseMesh_->boundaryMesh()[patchID];
        const polyPatch& ppf = mesh_.boundaryMesh()[patchID];

        const labelList& coarsePatchFace = coarseMesh_->patchFaceMap()[patchID];
        const scalarField& sf = mesh_.magSf().boundaryField()[patchID];


        scalarField a(ppf.size(), Zero);

        for (label bandi = 0; bandi < nBands_; bandi++)
        {
            const tmp<scalarField> ta =
                spectralDistribution_[bandi]
              * absorptivity_[patchID][bandi]();
            a += ta();
        }

        forAll(pp, coarseI)
        {
            const label coarseFaceID = coarsePatchFace[coarseI];
            const labelList& fineFaces = coarseToFine_[i][coarseFaceID];
            UIndirectList<scalar> fineSf(sf, fineFaces);
            scalar fineArea = sum(fineSf());

            // // Weighting absorptivity per area on secondary diffussive flux
            scalar aAve = 0.0;
            forAll(fineFaces, j)
            {
                label facei = fineFaces[j];
                aAve += (a[facei]*sf[facei])/fineArea;
            }

            const scalarList& vf = FmyProc[locaFaceI];
            const labelList& compactFaces = visibleFaceFaces_[locaFaceI];

            forAll(compactFaces, j)
            {
                label compactI = compactFaces[j];

                scalar qin =
                    (
                        solarCalc_.directSolarRad()*solarCalc_.direction()
                      & compactCoarseNorm[compactI]
                    )*compactCoarsePartialArea[compactI];

                // q emission
                scalar qem =
                    compactCoarseEave[compactI]
                   *physicoChemical::sigma.value()
                   *compactCoarseTave[compactI];

                // compactCoarseEave is the diffussive reflected coeff
                scalar qDiff = (compactCoarseEave[compactI])*qin;

                localqDiffusive[locaFaceI] += (qDiff)*aAve*vf[j];
            }
            locaFaceI++;
        }
    }

    volScalarField::Boundary& qsBf = qsecondRad_.boundaryFieldRef();

    // Fill qsecondRad_
    label compactId = 0;
    forAll(includePatches_, i)
    {
        const label patchID = includePatches_[i];
        const polyPatch& pp = coarseMesh_->boundaryMesh()[patchID];

        if (pp.size() > 0)
        {
            scalarField& qrp = qsBf[patchID];

            const labelList& coarsePatchFace =
                coarseMesh_->patchFaceMap()[patchID];

            forAll(pp, coarseI)
            {
                const label coarseFaceID = coarsePatchFace[coarseI];
                const labelList& fineFaces = coarseToFine_[i][coarseFaceID];
                forAll(fineFaces, k)
                {
                    label facei = fineFaces[k];
                    qrp[facei] = localqDiffusive[compactId];
                }
                compactId ++;
            }
        }
    }

    const scalarField& V = mesh_.V();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();
    volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();

    for (const label patchID : includePatches)
    {
        const scalarField& qSecond = qsecondRad_.boundaryField()[patchID];
        if (includeMappedPatchBasePatches[patchID])
        {
            qrBf[patchID] += qSecond;
        }
        else
        {
            const polyPatch& pp = patches[patchID];
            const labelList& cellids = pp.faceCells();
            const scalarField& sf = mesh_.magSf().boundaryField()[patchID];
            forAll(pp, facei)
            {
                const label celli = cellids[facei];
                Ru_[celli] += qSecond[facei]*sf[facei]/V[celli];
            }
        }
    }
}
*/

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiation::solarLoadTau::solarLoadTau(const volScalarField& T)
:
    radiationModel(typeName, T),
    solarLoadBase(mesh_),
    solarCalc_(coeffs_, mesh_),
    dict_(coeffs_),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    hitFaces_(),
    reflectedFaces_(),
    Ru_
    (
        IOobject
        (
            "Ru",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    ),
    absorptivity_(mesh_.boundaryMesh().size()),
    spectralDistribution_(),
    spectralDistributions_(),
    qprimaryRad_(0),
    nBands_(0),
    updateTimeIndex_(0),
    solidCoupled_(true),
    wallCoupled_(false),
    updateAbsorptivity_(false),
    useReflectedRays_(false),
    useDirectSolar_(true),
    firstIter_(true)
{
    initialise(coeffs_);
}


Foam::radiation::solarLoadTau::solarLoadTau
(
    const dictionary& dict,
    const volScalarField& T
)
:
    radiationModel(typeName, dict, T),
    solarLoadBase(mesh_),
    solarCalc_(dict, mesh_),
    dict_(dict),
    qr_
    (
        IOobject
        (
            "qr",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/pow3(dimTime), Zero)
    ),
    hitFaces_(),
    reflectedFaces_(),
    Ru_
    (
        IOobject
        (
            "Ru",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimMass/dimLength/pow3(dimTime), Zero)
    ),
    absorptivity_(mesh_.boundaryMesh().size()),
    spectralDistribution_(),
    spectralDistributions_(),
    qprimaryRad_(0),
    nBands_(0),
    updateTimeIndex_(0),
    solidCoupled_(true),
    wallCoupled_(false),
    updateAbsorptivity_(false),
    useReflectedRays_(false),
    useDirectSolar_(true),
    firstIter_(true)
{
    initialise(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::radiation::solarLoadTau::read()
{
    if (radiationModel::read())
    {
        return true;
    }

    return false;
}


void Foam::radiation::solarLoadTau::calculate()
{
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();
    labelHashSet includePatches;
    forAll(patches, patchI)
    {
        const polyPatch& pp = patches[patchI];
        if (!pp.coupled() && !isA<cyclicAMIPolyPatch>(pp))
        {
            includePatches.insert(patchI);
        }
    }

    labelHashSet includeMappedPatchBasePatches;
    forAll(patches, patchI)
    {
        const polyPatch& pp = patches[patchI];
        if
        (
            (isA<mappedPatchBase>(pp) && solidCoupled_)
         || (isA<wallPolyPatch>(pp) && wallCoupled_)
        )
        {
            includeMappedPatchBasePatches.insert(patchI);
        }
    }

    if (updateAbsorptivity_ || firstIter_)
    {
        updateAbsorptivity(includePatches);
    }

    const bool facesChanged = updateHitFaces();

    const bool timeDependentLoad =
        solarCalc_.sunLoadModel() == solarCalculator::mSunLoadTimeDependent;

    Info<< "SOLAR TAU CHECK:"
    << " firstIter=" << firstIter_
    << " facesChanged=" << facesChanged
    << " timeDependentLoad=" << timeDependentLoad
    << endl;

    if (firstIter_ || facesChanged || timeDependentLoad)
    {
        // Reset Ru
        Ru_ = dimensionedScalar("Ru", dimMass/dimLength/pow3(dimTime), Zero);

        solarCalc_.correctDirectSolarRad();
        solarCalc_.correctDiffuseSolarRad();

        spectralDistribution_ =
            spectralDistributions_->value(mesh_.time().value());

        spectralDistribution_ =
            spectralDistribution_/sum(spectralDistribution_);


        // NEW: Reset solar heat flux
        volScalarField::Boundary& qrBf = qr_.boundaryFieldRef();
        qrBf = 0.0;

        for (label bandi = 0; bandi < nBands_; ++bandi)
        {
            volScalarField::Boundary& qprimaryBf =
                qprimaryRad_[bandi].boundaryFieldRef();

            qprimaryBf = 0.0;
        }
        if (useDirectSolar_)
        {

                    // Original direct-hit faces from faceShading
            const labelList& rawHitFacesId =
                hitFaces_->rayStartFaces();

            // Additional visibility filtering
            const labelList hitFacesId =
                filterVisibleHitFaces(rawHitFacesId);

            // Calculate cumulative transmissivity through glass
            const scalarField hitFacesTransmissivity =
                calculateRayTransmissivity(hitFacesId);

            updateDirectHitRadiation
            (
                hitFacesId,
                hitFacesTransmissivity,
                includeMappedPatchBasePatches
            );
        

            // ---------------------------------------------------------
            // Add direct solar absorption on glass
            // ---------------------------------------------------------

            updateGlassDirectAbsorption
            (
                includeMappedPatchBasePatches
            );

            const bool useFluentScatteredReflection =
        dict_.lookupOrDefault<bool>
        (
            "useFluentScatteredReflection",
            false
        );


        if (useFluentScatteredReflection)
        {
            updateFluentScatteredReflection
            (
                hitFacesId,
                hitFacesTransmissivity,
                includePatches,
                includeMappedPatchBasePatches
            );
        }
        else if (useReflectedRays_)
        {
            updateReflectedRays
            (
                includeMappedPatchBasePatches
            );
        }
        }

        // Add sky diffusive radiation
        updateSkyDiffusiveRadiation
        (
            includePatches,
            includeMappedPatchBasePatches
        );

        firstIter_ = false;
    }
    

    if (debug)
    {
        if (mesh_.time().writeTime())
        {
            Ru_.write();
        }
    }
}


Foam::tmp<Foam::volScalarField> Foam::radiation::solarLoadTau::Rp() const
{
    return volScalarField::New
    (
        "Rp",
        IOobject::NO_REGISTER,
        mesh_,
        dimensionedScalar
        (
            dimMass/pow3(dimTime)/dimLength/pow4(dimTemperature),
            Zero
        )
    );
}


Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::volMesh>>
Foam::radiation::solarLoadTau::Ru() const
{
    return Ru_;
}


const Foam::solarCalculator&
Foam::radiation::solarLoadTau::solarCalculatorRef() const
{
    return solarCalc_;
}


const Foam::faceShading&
Foam::radiation::solarLoadTau::faceShadingRef() const
{
    return hitFaces_();
}


// ************************************************************************* //

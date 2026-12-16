/*
 * This file is part of McIDAS-V
 *
 * Copyright 2007-2026
 * Space Science and Engineering Center (SSEC)
 * University of Wisconsin - Madison
 * 1225 W. Dayton Street, Madison, WI 53706, USA
 * https://www.ssec.wisc.edu/mcidas/
 *
 * All Rights Reserved
 *
 * McIDAS-V is built on Unidata's IDV and SSEC's VisAD libraries, and
 * some McIDAS-V source code is based on IDV and VisAD source code.
 *
 * McIDAS-V is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * McIDAS-V is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser Public License for more details.
 *
 * You should have received a copy of the GNU Lesser Public License
 * along with this program.  If not, see https://www.gnu.org/licenses/.
 */

package edu.wisc.ssec.mcidasv.data.hydra;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.Gridded2DSet;
import visad.Linear2DSet;
import visad.RealTupleType;
import visad.VisADException;

/**
 * Tests for {@link LongitudeLatitudeCoordinateSystem}, which converts swath
 * (element, line) coordinates to (longitude, latitude) by looking them up in
 * the swath's navigation grid, and back.
 *
 * <p>Written before HYDRA2's version of the class replaced McV's [3158].
 *
 * <p>The navigation grid here has {@link #N_ELEMENTS} by {@link #N_LINES}
 * points, regular in degrees: element i, line j is at longitude
 * {@code LON0 + i}, latitude {@code LAT0 + j}. The swath domain is the
 * same size but starts at element {@link #FIRST_ELEMENT} and line
 * {@link #FIRST_LINE}, as it does for a subset that doesn't start at the
 * swath's first pixel (SwathNavigation builds it from the subset's first
 * and last values). So domain point (FIRST_ELEMENT + i, FIRST_LINE + j)
 * should be at (LON0 + i, LAT0 + j).
 */
class LongitudeLatitudeCoordinateSystemTest {

    private static final int N_ELEMENTS = 5;
    private static final int N_LINES = 4;
    private static final float LON0 = -100f;
    private static final float LAT0 = 30f;
    private static final int FIRST_ELEMENT = 50;
    private static final int FIRST_LINE = 200;

    /** Degrees; the grid points are 1 degree apart. */
    private static final double TOLERANCE = 1.0e-3;

    /** The element and line indices of the points checked, within the grid. */
    private static final int[] CHECK_I = {0, 2, 4, 1};
    private static final int[] CHECK_J = {0, 1, 3, 2};

    @Test
    void floatToReferenceFindsTheGridPoints() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeCoordinateSystem();

        float[][] lonLat = cs.toReference(domainPointsFloat());

        for (int k = 0; k < CHECK_I.length; k++) {
            assertEquals(LON0 + CHECK_I[k], lonLat[0][k], TOLERANCE, "longitude of point " + k);
            assertEquals(LAT0 + CHECK_J[k], lonLat[1][k], TOLERANCE, "latitude of point " + k);
        }
    }

    @Test
    void doubleToReferenceFindsTheGridPoints() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeCoordinateSystem();

        double[][] lonLat = cs.toReference(domainPointsDouble());

        for (int k = 0; k < CHECK_I.length; k++) {
            assertEquals(LON0 + CHECK_I[k], lonLat[0][k], TOLERANCE, "longitude of point " + k);
            assertEquals(LAT0 + CHECK_J[k], lonLat[1][k], TOLERANCE, "latitude of point " + k);
        }
    }

    @Test
    void floatFromReferenceFindsTheDomainPoints() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeCoordinateSystem();

        float[][] domain = cs.fromReference(lonLatPointsFloat());

        for (int k = 0; k < CHECK_I.length; k++) {
            assertEquals(FIRST_ELEMENT + CHECK_I[k], domain[0][k], TOLERANCE, "element of point " + k);
            assertEquals(FIRST_LINE + CHECK_J[k], domain[1][k], TOLERANCE, "line of point " + k);
        }
    }

    @Disabled("Known bug: fromReference(double[][]) looks up lon/lat degrees in the "
        + "Lambert-projected grid (meters) without projecting them first, as the float "
        + "version does; in both McV's and HYDRA2's versions")
    @Test
    void doubleFromReferenceFindsTheDomainPoints() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeCoordinateSystem();

        double[][] domain = cs.fromReference(lonLatPointsDouble());

        for (int k = 0; k < CHECK_I.length; k++) {
            assertEquals(FIRST_ELEMENT + CHECK_I[k], domain[0][k], TOLERANCE, "element of point " + k);
            assertEquals(FIRST_LINE + CHECK_J[k], domain[1][k], TOLERANCE, "line of point " + k);
        }
    }

    /**
     * Points between geolocation samples are interpolated, even when the
     * navigation domain and the geolocation grid have the same lengths (which
     * turns on HYDRA2's direct lookup). This is MODIS 1 km data at stride 10:
     * the data are at pixels 0, 10, 20, ... but the 5 km geolocation, and so
     * the navigation domain, at pixels 2, 12, 22, ... [3158]
     */
    @Test
    void floatToReferenceInterpolatesBetweenSamplesOfAnOffsetGrid() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeOffsetCoordinateSystem();

        float[][] lonLat = cs.toReference(new float[][] {OFFSET_ELEMENTS.clone(), OFFSET_LINES.clone()});

        for (int k = 0; k < OFFSET_ELEMENTS.length; k++) {
            assertEquals(offsetGridLongitude(OFFSET_ELEMENTS[k]), lonLat[0][k], TOLERANCE, "longitude of point " + k);
            assertEquals(offsetGridLatitude(OFFSET_LINES[k]), lonLat[1][k], TOLERANCE, "latitude of point " + k);
        }
    }

    /** As {@link #floatToReferenceInterpolatesBetweenSamplesOfAnOffsetGrid}, for doubles. */
    @Test
    void doubleToReferenceInterpolatesBetweenSamplesOfAnOffsetGrid() throws Exception {
        LongitudeLatitudeCoordinateSystem cs = makeOffsetCoordinateSystem();
        double[][] points = new double[2][OFFSET_ELEMENTS.length];
        for (int k = 0; k < OFFSET_ELEMENTS.length; k++) {
            points[0][k] = OFFSET_ELEMENTS[k];
            points[1][k] = OFFSET_LINES[k];
        }

        double[][] lonLat = cs.toReference(points);

        for (int k = 0; k < OFFSET_ELEMENTS.length; k++) {
            assertEquals(offsetGridLongitude(OFFSET_ELEMENTS[k]), lonLat[0][k], TOLERANCE, "longitude of point " + k);
            assertEquals(offsetGridLatitude(OFFSET_LINES[k]), lonLat[1][k], TOLERANCE, "latitude of point " + k);
        }
    }

    /**
     * A coordinate system serialized before needInterp existed comes back
     * with it false, since deserialization doesn't run field initializers;
     * reading it back must work it out again from the sets. Setting it
     * false before serializing gives the same stream. [3158]
     */
    @Test
    void deserializingRecomputesWhetherToInterpolate() throws Exception {
        // Geolocation of N_ELEMENTS by N_LINES samples, domain twice as dense
        // on both axes, so the lengths differ and interpolation is needed.
        int denseElements = 2 * N_ELEMENTS - 1;
        int denseLines = 2 * N_LINES - 1;
        Linear2DSet domain = new Linear2DSet(
            0, denseElements - 1, denseElements,
            0, denseLines - 1, denseLines);
        LongitudeLatitudeCoordinateSystem cs = new LongitudeLatitudeCoordinateSystem(domain, makeNavigationGrid());
        cs.needInterp = false;

        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (ObjectOutputStream out = new ObjectOutputStream(bytes)) {
            out.writeObject(cs);
        }
        LongitudeLatitudeCoordinateSystem restored;
        try (ObjectInputStream in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
            restored = (LongitudeLatitudeCoordinateSystem) in.readObject();
        }

        // Domain point (2, 2) is at geolocation sample (1, 1); the direct
        // lookup would wrongly return sample (2, 2).
        float[][] lonLat = restored.toReference(new float[][] {{2f}, {2f}});
        assertTrue(restored.needInterp, "needInterp after reading back");
        assertEquals(LON0 + 1, lonLat[0][0], TOLERANCE, "longitude");
        assertEquals(LAT0 + 1, lonLat[1][0], TOLERANCE, "latitude");
    }

    /** Pixel of the first geolocation sample in the offset grid, on both axes. */
    private static final int OFFSET_FIRST_PIXEL = 2;

    /** Pixels between geolocation samples in the offset grid, on both axes. */
    private static final int OFFSET_SPACING = 10;

    /**
     * Data pixels checked against the offset grid, as (element, line) pairs:
     * 10 and 27 are between samples (grid positions 0.8 and 2.5), 12 is on
     * one (position 1), so a call mixes both kinds of point.
     */
    private static final float[] OFFSET_ELEMENTS = {10f, 27f, 12f};
    private static final float[] OFFSET_LINES = {10f, 25f, 12f};

    /** Longitude in the offset grid: 1 degree per geolocation sample. */
    private static double offsetGridLongitude(float element) {
        double gridPosition = (element - OFFSET_FIRST_PIXEL) / (double) OFFSET_SPACING;
        return LON0 + gridPosition;
    }

    /** Latitude in the offset grid: 1 degree per geolocation sample. */
    private static double offsetGridLatitude(float line) {
        double gridPosition = (line - OFFSET_FIRST_PIXEL) / (double) OFFSET_SPACING;
        return LAT0 + gridPosition;
    }

    /**
     * The same N_ELEMENTS by N_LINES geolocation grid as
     * {@link #makeCoordinateSystem}, but with sample (i, j) at pixel
     * (OFFSET_FIRST_PIXEL + OFFSET_SPACING * i, OFFSET_FIRST_PIXEL + OFFSET_SPACING * j),
     * as SwathNavigation builds the navigation domain for MODIS 1 km data.
     */
    private static LongitudeLatitudeCoordinateSystem makeOffsetCoordinateSystem() throws VisADException {
        int lastElement = OFFSET_FIRST_PIXEL + OFFSET_SPACING * (N_ELEMENTS - 1);
        int lastLine = OFFSET_FIRST_PIXEL + OFFSET_SPACING * (N_LINES - 1);
        Linear2DSet domain = new Linear2DSet(
            OFFSET_FIRST_PIXEL, lastElement, N_ELEMENTS,
            OFFSET_FIRST_PIXEL, lastLine, N_LINES);

        LongitudeLatitudeCoordinateSystem cs = new LongitudeLatitudeCoordinateSystem(domain, makeNavigationGrid());
        return cs;
    }

    /**
     * Navigation grid of N_ELEMENTS by N_LINES points, element varying
     * fastest, so point (i, j) is sample i + N_ELEMENTS * j.
     */
    private static LongitudeLatitudeCoordinateSystem makeCoordinateSystem() throws VisADException {
        Linear2DSet domain = new Linear2DSet(
            FIRST_ELEMENT, FIRST_ELEMENT + N_ELEMENTS - 1, N_ELEMENTS,
            FIRST_LINE, FIRST_LINE + N_LINES - 1, N_LINES);

        LongitudeLatitudeCoordinateSystem cs = new LongitudeLatitudeCoordinateSystem(domain, makeNavigationGrid());
        return cs;
    }

    /**
     * Geolocation of N_ELEMENTS by N_LINES samples, element varying fastest,
     * so sample (i, j) is at index i + N_ELEMENTS * j and at longitude
     * LON0 + i, latitude LAT0 + j.
     */
    private static Gridded2DSet makeNavigationGrid() throws VisADException {
        int nPoints = N_ELEMENTS * N_LINES;
        float[][] lonLat = new float[2][nPoints];
        for (int j = 0; j < N_LINES; j++) {
            for (int i = 0; i < N_ELEMENTS; i++) {
                int sample = i + N_ELEMENTS * j;
                lonLat[0][sample] = LON0 + i;
                lonLat[1][sample] = LAT0 + j;
            }
        }
        Gridded2DSet navigation = new Gridded2DSet(
            RealTupleType.SpatialEarth2DTuple, lonLat, N_ELEMENTS, N_LINES);
        return navigation;
    }

    private static float[][] domainPointsFloat() {
        float[][] points = new float[2][CHECK_I.length];
        for (int k = 0; k < CHECK_I.length; k++) {
            points[0][k] = FIRST_ELEMENT + CHECK_I[k];
            points[1][k] = FIRST_LINE + CHECK_J[k];
        }
        return points;
    }

    private static double[][] domainPointsDouble() {
        double[][] points = new double[2][CHECK_I.length];
        for (int k = 0; k < CHECK_I.length; k++) {
            points[0][k] = FIRST_ELEMENT + CHECK_I[k];
            points[1][k] = FIRST_LINE + CHECK_J[k];
        }
        return points;
    }

    private static float[][] lonLatPointsFloat() {
        float[][] points = new float[2][CHECK_I.length];
        for (int k = 0; k < CHECK_I.length; k++) {
            points[0][k] = LON0 + CHECK_I[k];
            points[1][k] = LAT0 + CHECK_J[k];
        }
        return points;
    }

    private static double[][] lonLatPointsDouble() {
        double[][] points = new double[2][CHECK_I.length];
        for (int k = 0; k < CHECK_I.length; k++) {
            points[0][k] = LON0 + CHECK_I[k];
            points[1][k] = LAT0 + CHECK_J[k];
        }
        return points;
    }
}

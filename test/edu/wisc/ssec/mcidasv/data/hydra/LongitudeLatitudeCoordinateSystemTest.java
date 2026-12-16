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
     * Navigation grid of N_ELEMENTS by N_LINES points, element varying
     * fastest, so point (i, j) is sample i + N_ELEMENTS * j.
     */
    private static LongitudeLatitudeCoordinateSystem makeCoordinateSystem() throws VisADException {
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

        Linear2DSet domain = new Linear2DSet(
            FIRST_ELEMENT, FIRST_ELEMENT + N_ELEMENTS - 1, N_ELEMENTS,
            FIRST_LINE, FIRST_LINE + N_LINES - 1, N_LINES);

        LongitudeLatitudeCoordinateSystem cs = new LongitudeLatitudeCoordinateSystem(domain, navigation);
        return cs;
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

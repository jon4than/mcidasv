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
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashSet;
import java.util.Set;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.CoordinateSystem;
import visad.FlatField;
import visad.FunctionType;
import visad.Gridded2DSet;
import visad.Linear2DSet;
import visad.RealTupleType;
import visad.RealType;
import visad.VisADException;

/**
 * Tests for {@link ReprojectSwath}'s mode numbers, which McV's Jython
 * library depends on: JPSSFunctions.py passes 1 for nearest neighbor.
 * HYDRA2 numbers the modes differently (0 nearest, 2 bilinear), so these
 * guard McV's numbers in the merged class [3158].
 *
 * <p>A swath of {@link #N_ELEMENTS} by {@link #N_LINES} pixels, one degree
 * apart (element i, line j at longitude LON0 + i, latitude LAT0 + j), is
 * reprojected onto a grid over the same area with points half a degree
 * apart. Nearest neighbor can only copy swath values into the grid;
 * bilinear interpolation also produces values between them.
 */
class ReprojectSwathTest {

    private static final int N_ELEMENTS = 20;
    private static final int N_LINES = 20;
    private static final float LON0 = -100f;
    private static final float LAT0 = 30f;

    /** Grid points per degree in each direction. */
    private static final int GRID_POINTS_PER_DEGREE = 2;

    /** The value McV's Jython library passes for nearest neighbor. */
    private static final int JYTHON_NEAREST = 1;

    /**
     * Reproject without the filter that swathToGrid(grid, swath, mode)
     * applies, which fills gaps by smoothing and so makes values that
     * aren't in the swath even for nearest neighbor.
     */
    private static final boolean NO_FILTER = false;

    @Test
    void modeNumbersAreMcVs() {
        assertEquals(JYTHON_NEAREST, ReprojectSwath.NEAREST);
        assertEquals(0, ReprojectSwath.BILINEAR_VISAD);
    }

    @Test
    void jythonNearestModeOnlyCopiesSwathValues() throws Exception {
        FlatField swath = makeSwath();
        Set<Float> swathValues = valuesOf(swath);

        FlatField grid = ReprojectSwath.swathToGrid(makeGrid(), swath, JYTHON_NEAREST, NO_FILTER);

        int filled = 0;
        for (float value : grid.getFloats(false)[0]) {
            if (!Float.isNaN(value)) {
                assertTrue(swathValues.contains(value), "nearest neighbor produced " + value);
                filled++;
            }
        }
        assertTrue(filled > 0, "nothing was reprojected");
    }

    @Test
    void bilinearModeProducesValuesBetweenSwathValues() throws Exception {
        FlatField swath = makeSwath();
        Set<Float> swathValues = valuesOf(swath);

        FlatField grid = ReprojectSwath.swathToGrid(makeGrid(), swath, ReprojectSwath.BILINEAR_VISAD, NO_FILTER);

        boolean foundInterpolated = false;
        for (float value : grid.getFloats(false)[0]) {
            if (!Float.isNaN(value) && !swathValues.contains(value)) {
                foundInterpolated = true;
            }
        }
        assertTrue(foundInterpolated, "bilinear produced only swath values");
    }

    @Test
    @Disabled("Known bug: swathToGrid(grid, FlatField[], mode) never increments its counter")
    void eachRgbCompositeGetsItsOwnRangeNames() throws Exception {
        FlatField[] rgb = {makeSwath(), makeSwath(), makeSwath()};

        FlatField first = ReprojectSwath.swathToGrid(makeGrid(), rgb, ReprojectSwath.NEAREST);
        FlatField second = ReprojectSwath.swathToGrid(makeGrid(), rgb, ReprojectSwath.NEAREST);

        RealTupleType firstRange = ((FunctionType) first.getType()).getFlatRange();
        RealTupleType secondRange = ((FunctionType) second.getType()).getFlatRange();
        assertEquals(3, firstRange.getDimension(), "red, green and blue");
        assertNotEquals(firstRange, secondRange, "both composites have range " + firstRange);
    }

    /**
     * Swath with value 100 * line + element at each pixel, so every pixel's
     * value is different. Samples are stored element fastest: pixel (i, j)
     * is sample i + N_ELEMENTS * j.
     */
    private static FlatField makeSwath() throws Exception {
        int nPixels = N_ELEMENTS * N_LINES;
        float[][] lonLat = new float[2][nPixels];
        float[][] values = new float[1][nPixels];
        for (int j = 0; j < N_LINES; j++) {
            for (int i = 0; i < N_ELEMENTS; i++) {
                int sample = i + N_ELEMENTS * j;
                lonLat[0][sample] = LON0 + i;
                lonLat[1][sample] = LAT0 + j;
                values[0][sample] = 100 * j + i;
            }
        }
        Gridded2DSet navigation = new Gridded2DSet(
            RealTupleType.SpatialEarth2DTuple, lonLat, N_ELEMENTS, N_LINES);
        Linear2DSet indices = new Linear2DSet(
            0, N_ELEMENTS - 1, N_ELEMENTS, 0, N_LINES - 1, N_LINES);
        CoordinateSystem navCs = new LongitudeLatitudeCoordinateSystem(indices, navigation);

        RealType[] domainComponents = {
            RealType.getRealType("ReprojectSwathTest_XTrack"),
            RealType.getRealType("ReprojectSwathTest_Track")};
        RealTupleType domainType = new RealTupleType(domainComponents, navCs, null);
        Linear2DSet domain = new Linear2DSet(domainType,
            0, N_ELEMENTS - 1, N_ELEMENTS, 0, N_LINES - 1, N_LINES);

        RealType rangeType = RealType.getRealType("ReprojectSwathTest_value");
        FlatField swath = new FlatField(new FunctionType(domainType, rangeType), domain);
        swath.setSamples(values, false);
        return swath;
    }

    /** Grid over the swath's area, GRID_POINTS_PER_DEGREE points per degree. */
    private static Linear2DSet makeGrid() throws VisADException {
        int nX = (N_ELEMENTS - 1) * GRID_POINTS_PER_DEGREE + 1;
        int nY = (N_LINES - 1) * GRID_POINTS_PER_DEGREE + 1;
        RealType[] gridComponents = {
            RealType.getRealType("ReprojectSwathTest_gridX"),
            RealType.getRealType("ReprojectSwathTest_gridY")};
        RealTupleType gridType = new RealTupleType(gridComponents, new LonLatIdentity(), null);
        Linear2DSet grid = new Linear2DSet(gridType,
            LON0, LON0 + N_ELEMENTS - 1, nX, LAT0, LAT0 + N_LINES - 1, nY);
        return grid;
    }

    private static Set<Float> valuesOf(FlatField field) throws VisADException {
        Set<Float> values = new HashSet<>();
        for (float value : field.getFloats(false)[0]) {
            values.add(value);
        }
        return values;
    }

    /** Grid coordinates that are longitude and latitude themselves. */
    private static class LonLatIdentity extends CoordinateSystem {

        LonLatIdentity() throws VisADException {
            super(RealTupleType.SpatialEarth2DTuple, null);
        }

        @Override
        public double[][] toReference(double[][] values) {
            return new double[][] {values[0].clone(), values[1].clone()};
        }

        @Override
        public double[][] fromReference(double[][] values) {
            return new double[][] {values[0].clone(), values[1].clone()};
        }

        @Override
        public float[][] toReference(float[][] values) {
            return new float[][] {values[0].clone(), values[1].clone()};
        }

        @Override
        public float[][] fromReference(float[][] values) {
            return new float[][] {values[0].clone(), values[1].clone()};
        }

        @Override
        public boolean equals(Object obj) {
            return obj instanceof LonLatIdentity;
        }
    }
}

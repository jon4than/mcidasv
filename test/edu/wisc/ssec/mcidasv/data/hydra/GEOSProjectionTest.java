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

import java.awt.geom.Rectangle2D;

import org.junit.jupiter.api.Test;

/**
 * Tests for {@link GEOSProjection}, HYDRA2's map projection for
 * geostationary fixed grids, moved into data.hydra in Phase 1 step 3 [3158].
 *
 * <p>The projection's coordinates are grid (column, row) indices; scan angle
 * = index * scale + offset, in radians. The tests use the GOES-R ABI full
 * disk at 2 km (5424 x 5424 pixels): x scale 5.6e-5, offset -0.151844; y
 * scale -5.6e-5, offset 0.151844 (rows run north to south), seen from 75 W.
 */
class GEOSProjectionTest {

    private static final int FULL_DISK_SIZE = 5424;
    private static final double SCALE_X = 5.6e-5;
    private static final double OFFSET_X = -0.151844;
    private static final double SCALE_Y = -5.6e-5;
    private static final double OFFSET_Y = 0.151844;

    private static GEOSProjection fullDisk() throws Exception {
        GEOSTransform transform = new GEOSTransform(-75.0, GEOSTransform.GOES);
        GEOSProjection projection = new GEOSProjection(transform, 0.0, 0.0, FULL_DISK_SIZE, FULL_DISK_SIZE,
            SCALE_X, OFFSET_X, SCALE_Y, OFFSET_Y);
        return projection;
    }

    /** The grid center, (5424 - 1) / 2 in both directions, is at angle 0: the sub-satellite point. */
    @Test
    void gridCenterIsTheSubSatellitePoint() throws Exception {
        double center = (FULL_DISK_SIZE - 1) / 2.0;

        double[][] lonLat = fullDisk().toReference(new double[][] {{center}, {center}});

        assertEquals(-75.0, lonLat[0][0], 1.0e-9);
        assertEquals(0.0, lonLat[1][0], 1.0e-9);
    }

    /**
     * The PUG example's angles (x = -0.024052, y = 0.095340 rad) fall on grid
     * column (x - offset) / scale = 2282 and row 1009, and give the PUG's
     * point (84.690932 W, 33.846162 N), to the PUG's 6-place rounding.
     */
    @Test
    void pugExampleGridPointGivesThePugPoint() throws Exception {
        double[][] lonLat = fullDisk().toReference(new double[][] {{2282.0}, {1009.0}});

        assertEquals(-84.690932, lonLat[0][0], 1.0e-3);
        assertEquals(33.846162, lonLat[1][0], 1.0e-3);
    }

    /** The full disk's corner (0, 0) looks past the Earth. */
    @Test
    void cornerOfTheFullDiskIsNaN() throws Exception {
        float[][] lonLat = fullDisk().toReference(new float[][] {{0f}, {0f}});

        assertTrue(Float.isNaN(lonLat[0][0]));
        assertTrue(Float.isNaN(lonLat[1][0]));
    }

    /**
     * Good to a few millionths of a pixel, not to double rounding: the
     * transform's forward and inverse formulas use slightly different polar
     * radii (see GEOSTransformTest).
     */
    @Test
    void doubleGridCoordinatesRoundTrip() throws Exception {
        GEOSProjection projection = fullDisk();
        double[][] grid = {{1000.0, 2711.5, 4000.25}, {800.0, 2711.5, 4500.75}};

        double[][] back = projection.fromReference(projection.toReference(copy(grid)));

        for (int k = 0; k < grid[0].length; k++) {
            assertEquals(grid[0][k], back[0][k], 1.0e-4);
            assertEquals(grid[1][k], back[1][k], 1.0e-4);
        }
    }

    /** float lon/lat (about 1e-5 degrees here) limits the round trip to a few hundredths of a pixel. */
    @Test
    void floatGridCoordinatesRoundTrip() throws Exception {
        GEOSProjection projection = fullDisk();
        float[][] grid = {{1000f, 2711.5f, 4000.25f}, {800f, 2711.5f, 4500.75f}};

        float[][] back = projection.fromReference(projection.toReference(new float[][] {grid[0].clone(), grid[1].clone()}));

        for (int k = 0; k < grid[0].length; k++) {
            assertEquals(grid[0][k], back[0][k], 0.05);
            assertEquals(grid[1][k], back[1][k], 0.05);
        }
    }

    /**
     * The sub-area constructor (GOESGridAdapter.makeDomain uses it for each
     * subset) changes only the map area: grid coordinates still count from
     * the full grid's origin and give the same points.
     */
    @Test
    void subAreaKeepsTheFullGridsCoordinates() throws Exception {
        GEOSProjection projection = fullDisk();
        GEOSProjection subArea = new GEOSProjection(projection, 2000.0, 1000.0, 500.0, 400.0);
        double[][] grid = {{2100.0, 2400.0}, {1100.0, 1300.0}};

        double[][] expected = projection.toReference(copy(grid));
        double[][] actual = subArea.toReference(copy(grid));

        assertEquals(new Rectangle2D.Double(2000.0, 1000.0, 500.0, 400.0), subArea.getDefaultMapArea());
        assertEquals(-75.0, subArea.getSatelliteNadirLongitude());
        for (int k = 0; k < grid[0].length; k++) {
            assertEquals(expected[0][k], actual[0][k]);
            assertEquals(expected[1][k], actual[1][k]);
        }
    }

    private static double[][] copy(double[][] values) {
        return new double[][] {values[0].clone(), values[1].clone()};
    }
}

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

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

/**
 * Tests for {@link GEOSTransform}, HYDRA2's geostationary view-angle
 * transform, moved into data.hydra in Phase 1 step 3 [3158].
 *
 * <p>Angles are scan angles in radians (x east-west, y north-south);
 * longitudes and latitudes are geodetic, in degrees. "GOES" is the GOES-R
 * ABI scan geometry (sweep angle axis x), "GEOS" the CGMS one used by
 * SEVIRI (sweep angle axis y).
 *
 * <p>The reference values are the worked example in the GOES-R Product
 * User's Guide (PUG), Volume 3, section 5.1.2.8: a point at 33.846162 N,
 * 84.690932 W seen from GOES-East at 75 W has x = -0.024052 rad and
 * y = 0.095340 rad (GRS80, perspective point height 35786.023 km).
 */
class GEOSTransformTest {

    private static final double GOES_EAST_LON = -75.0;

    private static final double PUG_LON = -84.690932;
    private static final double PUG_LAT = 33.846162;
    private static final double PUG_X = -0.024052;
    private static final double PUG_Y = 0.095340;

    /** The PUG gives the angles to 6 decimal places. */
    private static final double PUG_ANGLE_TOLERANCE = 1.0e-6;

    /** 1e-6 rad at the PUG point is about 40 m on the ground, 0.0004 degrees. */
    private static final double PUG_DEGREE_TOLERANCE = 5.0e-4;

    /** See {@link #assertRoundTrips}: about 1 m. */
    private static final double ROUND_TRIP_DEGREES = 1.0e-5;

    @Test
    void pugExampleGivesThePugScanAngles() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] angles = transform.earthToSat(PUG_LON, PUG_LAT);

        assertEquals(PUG_X, angles[0], PUG_ANGLE_TOLERANCE);
        assertEquals(PUG_Y, angles[1], PUG_ANGLE_TOLERANCE);
    }

    @Test
    void pugScanAnglesGiveThePugPoint() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] lonLat = transform.satToEarth(PUG_X, PUG_Y);

        assertEquals(PUG_LON, lonLat[0], PUG_DEGREE_TOLERANCE);
        assertEquals(PUG_LAT, lonLat[1], PUG_DEGREE_TOLERANCE);
    }

    /**
     * The constructor HYDRA2 uses for files with a projection variable takes
     * the file's attributes as they are (ABI files give them in meters); the
     * formulas only use ratios of the lengths, so the units don't matter.
     */
    @Test
    void fileAttributesInMetersGiveThePugScanAngles() {
        double perspectivePointHeight = 35786023.0;
        double semiMajorAxis = 6378137.0;
        double semiMinorAxis = 6356752.31414;
        double inverseFlattening = 298.2572221;
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES,
            perspectivePointHeight, semiMajorAxis, semiMinorAxis, inverseFlattening);

        double[] angles = transform.earthToSat(PUG_LON, PUG_LAT);

        assertEquals(PUG_X, angles[0], PUG_ANGLE_TOLERANCE);
        assertEquals(PUG_Y, angles[1], PUG_ANGLE_TOLERANCE);
    }

    @Test
    void subSatellitePointIsAtZeroAngles() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] angles = transform.earthToSat(GOES_EAST_LON, 0.0);

        assertEquals(0.0, angles[0], 1.0e-12);
        assertEquals(0.0, angles[1], 1.0e-12);
    }

    @Test
    void goesAnglesRoundTripToTheSamePoint() {
        assertRoundTrips(new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES));
    }

    @Test
    void geosAnglesRoundTripToTheSamePoint() {
        assertRoundTrips(new GEOSTransform(0.0, GEOSTransform.GEOS));
    }

    /**
     * Points spread over the visible disk (up to 60 degrees from the
     * sub-satellite point in each direction) go to angles and back. The
     * round trip is good to about 2e-6 degrees (0.2 m), not to double
     * rounding: earthToSat uses the polar radius (6356.7523 km for GRS80)
     * and satToEarth the flattening, which imply polar radii 14 mm apart.
     */
    private static void assertRoundTrips(GEOSTransform transform) {
        double subLon = transform.sub_lon_degrees;
        double[] lonOffsets = {-60, -30, -5, 0, 5, 30, 60};
        double[] lats = {-60, -30, -5, 0, 5, 30, 60};
        for (double lonOffset : lonOffsets) {
            for (double lat : lats) {
                double lon = subLon + lonOffset;
                double[] angles = transform.earthToSat(lon, lat);
                double[] lonLat = transform.satToEarth(angles[0], angles[1]);
                String where = "lon " + lon + ", lat " + lat;
                assertEquals(lon, lonLat[0], ROUND_TRIP_DEGREES, where);
                assertEquals(lat, lonLat[1], ROUND_TRIP_DEGREES, where);
            }
        }
    }

    @Test
    void farSideOfTheEarthIsNaN() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] angles = transform.earthToSat(GOES_EAST_LON + 120.0, 0.0);

        assertTrue(Double.isNaN(angles[0]));
        assertTrue(Double.isNaN(angles[1]));
    }

    /** The Earth's edge is about 0.1518 rad from nadir; 0.2 rad sees only space. */
    @Test
    void anglesThatMissTheEarthAreNaN() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] lonLat = transform.satToEarth(0.2, 0.0);

        assertTrue(Double.isNaN(lonLat[0]));
        assertTrue(Double.isNaN(lonLat[1]));
    }

    /**
     * The six-argument constructor stores {@code sweep_angle_axis} as the scan
     * geometry name, and only "GOES" and "GEOS" are understood: the CF values
     * "x" and "y" give NaN everywhere. HYDRA2's GEOSDataSource translates them
     * first; anything new that builds a transform from a file must too.
     */
    @Test
    void cfSweepAxisValuesAreNotUnderstood() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, "x",
            35786023.0, 6378137.0, 6356752.31414, 298.2572221);

        double[] angles = transform.earthToSat(PUG_LON, PUG_LAT);

        assertTrue(Double.isNaN(angles[0]));
        assertTrue(Double.isNaN(angles[1]));
    }

    /**
     * On the equator the limb is about 81.3 degrees from the sub-satellite
     * point, so a point 85 degrees away can't be seen. earthToSat only
     * rejects the far hemisphere (more than 90 degrees away), so this point
     * gets angles on the disk edge, and satToEarth of them gives a visible
     * point about 2.6 degrees east of the sub-satellite point. The PUG's
     * visibility test is H (H - s_x) < s_y^2 + (r_eq^2 / r_pol^2) s_z^2.
     */
    @Disabled("Known bug (HYDRA2's, kept in Phase 1): points just behind the limb get angles on the disk edge")
    @Test
    void pointJustBehindTheLimbIsNaN() {
        GEOSTransform transform = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        double[] angles = transform.earthToSat(GOES_EAST_LON + 85.0, 0.0);

        assertTrue(Double.isNaN(angles[0]), "x = " + angles[0]);
        assertTrue(Double.isNaN(angles[1]), "y = " + angles[1]);
    }

    /**
     * equals compares the geoids by identity, and each transform makes its own
     * geoid objects, so only a transform shared between two projections makes
     * them equal (GEOSProjection.equals compares the transforms). Neither
     * class overrides hashCode.
     */
    @Disabled("Known bug (HYDRA2's, kept in Phase 1): transforms with the same parameters aren't equal")
    @Test
    void transformsWithTheSameParametersAreEqual() {
        GEOSTransform first = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);
        GEOSTransform second = new GEOSTransform(GOES_EAST_LON, GEOSTransform.GOES);

        assertEquals(first, second);
    }
}

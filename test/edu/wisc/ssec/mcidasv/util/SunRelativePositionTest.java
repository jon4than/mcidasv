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
package edu.wisc.ssec.mcidasv.util;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.Date;

import org.junit.jupiter.api.Test;

/**
 * Tests for {@link SunRelativePosition}. One calculator is reused for many
 * coordinates of the same date (the static helpers angles.py calls, and
 * HYDRA2's terminator code), so a later coordinate must give the same angles
 * as a fresh calculator would.
 */
class SunRelativePositionTest {

    /** 2026-06-30 12:00 UTC, as milliseconds since 1970 (no time zone involved). */
    private static final Date JUNE_NOON_UTC = new Date(1782820800000L);

    /** Agreement expected between two calculations of the same angle, in degrees. */
    private static final double SAME_ANGLE = 1e-9;

    @Test
    void zenithAtNoonIsLatitudeMinusDeclination() {
        // At 12:00 UTC on the prime meridian the sun is within a few minutes
        // of local noon, so the zenith angle is about latitude minus the
        // declination (about 23.2 degrees on 2026-06-30): 40 - 23.2 = 16.8.
        SunRelativePosition calculator = new SunRelativePosition();
        calculator.setDate(JUNE_NOON_UTC);
        calculator.setCoordinate(0.0, 40.0);
        assertEquals(16.86, calculator.getSolarZenith(), 0.1);
    }

    @Test
    void laterCoordinatesGiveTheSameAnglesAsAFreshCalculator() {
        double[][] lonLats = {{0.0, 40.0}, {10.0, 45.0}, {-75.0, -30.0}, {120.0, 10.0}};
        SunRelativePosition reused = new SunRelativePosition();
        reused.setDate(JUNE_NOON_UTC);
        for (double[] lonLat : lonLats) {
            reused.setCoordinate(lonLat[0], lonLat[1]);
            SunRelativePosition fresh = new SunRelativePosition();
            fresh.setDate(JUNE_NOON_UTC);
            fresh.setCoordinate(lonLat[0], lonLat[1]);

            String where = "lon " + lonLat[0] + ", lat " + lonLat[1];
            assertEquals(fresh.getSolarZenith(), reused.getSolarZenith(), SAME_ANGLE, "zenith at " + where);
            assertEquals(fresh.getAzimuth(), reused.getAzimuth(), SAME_ANGLE, "azimuth at " + where);
        }
    }

    @Test
    void staticHelperGivesEachPointItsOwnZenith() throws Exception {
        float[] lons = {0f, 0.001f, 10f};
        float[] lats = {40f, 40f, 45f};
        float[] zeniths = SunRelativePosition.getSolarZenith(lons, lats, JUNE_NOON_UTC, (float[]) null);
        for (int k = 0; k < lons.length; k++) {
            SunRelativePosition fresh = new SunRelativePosition();
            fresh.setDate(JUNE_NOON_UTC);
            fresh.setCoordinate(lons[k], lats[k]);
            // the helper returns floats
            assertEquals((float) fresh.getSolarZenith(), zeniths[k], "point " + k);
        }
    }
}

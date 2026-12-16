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

import org.junit.jupiter.api.Test;

/**
 * Tests for {@link IASI_L1C_Utility#getDecodedIASIImage}, which turns the
 * scaled integer radiances in IASI L1C files into radiances.
 *
 * <p>IASI stores each channel as a short integer with a power-of-ten scale
 * factor that depends on which of the 5 scale bands the channel is in
 * (IDefScaleSondNsfirst/IDefScaleSondNslast give the bands by channel number,
 * starting at channel 2581). The radiance is
 * {@code 1.0E5 * coded * 10^-scaleFactor}. Written before HYDRA2's version of
 * the class replaced McV's [3158]; HYDRA2 orders the float arithmetic
 * differently, so the comparison allows for rounding.
 */
class IASI_L1C_UtilityTest {

    /** Coded values to decode, including both ends of the short range. */
    private static final short[] CODED = {0, 1, -1, 12345, Short.MAX_VALUE, Short.MIN_VALUE};

    /**
     * First and last channel index of each scale band, counted from 0 at
     * channel 2581: bands are channels 2581-5920, 5921-9008, 9009-9540,
     * 9541-10720 and 10721-11041.
     */
    private static final int[][] BAND_EDGES = {
        {0, 3339}, {3340, 6427}, {6428, 6959}, {6960, 8139}, {8140, 8460}
    };

    /** 1.0E5 * 10^-scaleFactor for each band; scale factors are 7, 8, 9, 8, 9. */
    private static final double[] RADIANCE_PER_COUNT = {1.0e-2, 1.0e-3, 1.0e-4, 1.0e-3, 1.0e-4};

    /** Float rounding allowance, relative to the expected value. */
    private static final double RELATIVE_TOLERANCE = 1.0e-6;

    @Test
    void decodesEachScaleBandWithItsOwnFactor() {
        for (int band = 0; band < BAND_EDGES.length; band++) {
            for (int channelIndex : BAND_EDGES[band]) {
                float[] decoded = IASI_L1C_Utility.getDecodedIASIImage(CODED, null, channelIndex);

                for (int k = 0; k < CODED.length; k++) {
                    double expected = CODED[k] * RADIANCE_PER_COUNT[band];
                    double tolerance = Math.abs(expected) * RELATIVE_TOLERANCE;
                    assertEquals(expected, decoded[k], tolerance,
                        "band " + band + ", channel index " + channelIndex + ", coded value " + CODED[k]);
                }
            }
        }
    }

    @Test
    void decodesIntoTheArrayGiven() {
        float[] target = new float[CODED.length];

        float[] decoded = IASI_L1C_Utility.getDecodedIASIImage(CODED, target, 0);

        assertEquals(target, decoded);
    }
}

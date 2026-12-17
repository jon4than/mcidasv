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

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.Arrays;

import org.junit.jupiter.api.Test;

/**
 * Tests for {@link ATMS_SDR_Utility}'s limb correction, which subtracts a
 * per-FOV coefficient (one of 96 per scan, read from
 * {@code resources/atms/limbcoef<channel>.txt}) for channels 7 to 10.
 */
class ATMS_SDR_UtilityTest {

    private static final int FOVS_PER_SCAN = 96;

    /** First coefficient in limbcoef7.txt, for FOV 0. */
    private static final float CHANNEL_7_FOV_0 = -18.77157273f;

    /**
     * Regression test for [3158]: the coefficient files were looked up
     * through {@code java.lang.Object}, which on Java 9+ searches only
     * {@code java.base}, so the correction failed with a
     * {@code NullPointerException}.
     */
    @Test
    void channelSevenSubtractsEachFovsCoefficient() {
        int scans = 2;
        float[] values = new float[scans * FOVS_PER_SCAN];
        Arrays.fill(values, 250f);

        float[] corrected = ATMS_SDR_Utility.applyLimbCorrection(values, 7f, 0, FOVS_PER_SCAN - 1);

        // values hold FOVS_PER_SCAN FOVs per scan; FOV 0 of each scan gets the same coefficient
        assertEquals(250f - CHANNEL_7_FOV_0, corrected[0], 1e-4f);
        assertEquals(250f - CHANNEL_7_FOV_0, corrected[FOVS_PER_SCAN], 1e-4f);
    }

    /** A subset of FOVs uses the coefficients from its first FOV on. */
    @Test
    void fovSubsetStartsAtItsFirstFovsCoefficient() {
        float[] whole = new float[FOVS_PER_SCAN];
        Arrays.fill(whole, 250f);
        float[] wholeCorrected = ATMS_SDR_Utility.applyLimbCorrection(whole, 8f, 0, FOVS_PER_SCAN - 1);

        float[] part = new float[10];
        Arrays.fill(part, 250f);
        float[] partCorrected = ATMS_SDR_Utility.applyLimbCorrection(part, 8f, 20, 29);

        assertArrayEquals(Arrays.copyOfRange(wholeCorrected, 20, 30), partCorrected);
    }

    @Test
    void otherChannelsAreUnchanged() {
        float[] values = {250f, 251f, 252f};

        float[] corrected = ATMS_SDR_Utility.applyLimbCorrection(values, 1f, 0, 2);

        assertArrayEquals(values, corrected);
    }
}

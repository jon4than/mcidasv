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

package edu.wisc.ssec.hydra.data;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.File;
import java.nio.file.Path;
import java.util.Arrays;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import visad.FlatField;

/**
 * {@link GEOSDataSource} gives physical values, not the counts stored in the
 * file [3158].
 */
class GEOSDataSourceTest {

    private static final String CMIP_NAME =
        "OR_ABI-L2-CMIPC-M6C07_G16_s20241001801172_e20241001803545_c20241001804025.ncml";
    private static final String CLOUD_TOP_HEIGHT_NAME =
        "OR_ABI-L2-ACHAC-M6_G16_s20241001801172_e20241001803545_c20241001804025.ncml";

    /** Cloud top height's scaling, in meters. */
    private static final float HEIGHT_SCALE = 0.3052037f;
    private static final float HEIGHT_OFFSET = 10f;

    private static final int FILL_PIXEL = 5;

    @TempDir
    Path dir;

    /** A single band, as {@code ABIDirectory} and {@code AHIDirectory} open it. */
    @Test
    void singleBandIsScaled() throws Exception {
        float scale = 0.0130622f;
        float offset = 197.31f;
        int[] counts = AbiFixture.consecutiveCounts(3000);
        counts[FILL_PIXEL] = -1;
        Path path = dir.resolve(CMIP_NAME);
        new AbiFixture().addBand("CMI", scale, offset, counts).write(path);

        GEOSDataSource source = new GEOSDataSource(path.toFile(), 1, true, "C07", 3.9f, "ABI_2KM",
            new DataGroup("2KMemis"), true);
        float[] kelvin = DataChoiceReader.readFullResolution(source, "CMI");

        assertScaled(scale, offset, counts, kelvin);
    }

    /**
     * A level 2 product, opened from the file alone. Every pixel has the same
     * count and the read is at the default stride, so this doesn't depend on
     * which pixels are read (see the known bug below).
     */
    @Test
    void levelTwoProductIsScaled() throws Exception {
        // Above 32767, so this also checks that the counts and valid_range
        // (0 to 65530) are read as unsigned. HYDRA2 took them as signed, and
        // every pixel was missing.
        int count = 40000;
        int[] counts = new int[AbiFixture.SIZE];
        Arrays.fill(counts, count);
        GEOSDataSource source = openCloudTopHeight(counts);

        DataChoice choice = (DataChoice) source.getDataChoices().get(0);
        assertEquals("Cld_Top_Hght", choice.getName());
        FlatField field = (FlatField) source.getData(choice, null);
        float[] meters = field.getFloats(false)[0];

        float expected = count * HEIGHT_SCALE + HEIGHT_OFFSET;
        assertTrue(meters.length > 0);
        for (float value : meters) {
            assertEquals(expected, value, 0.01f);
        }
    }

    @Disabled("Known bug: files opened alone use 1-based pixel indexes, so a full-resolution read "
        + "runs past the end of the array and gives no data")
    @Test
    void levelTwoProductIsReadAtFullResolution() throws Exception {
        int[] counts = AbiFixture.consecutiveCounts(3000);
        GEOSDataSource source = openCloudTopHeight(counts);

        float[] meters = DataChoiceReader.readFullResolution(source, "Cld_Top_Hght");

        assertScaled(HEIGHT_SCALE, HEIGHT_OFFSET, counts, meters);
    }

    private GEOSDataSource openCloudTopHeight(int[] counts) throws Exception {
        Path path = dir.resolve(CLOUD_TOP_HEIGHT_NAME);
        new AbiFixture().addCloudProduct("HT", HEIGHT_SCALE, HEIGHT_OFFSET, counts).write(path);
        return new GEOSDataSource(new File[] {path.toFile()});
    }

    /** Checks {@code count * scale + offset} for every pixel, NaN for fill (-1). */
    private static void assertScaled(float scale, float offset, int[] counts, float[] values) {
        assertEquals(counts.length, values.length);
        for (int i = 0; i < counts.length; i++) {
            if (counts[i] == -1) {
                assertTrue(Float.isNaN(values[i]), "fill at pixel " + i);
            } else {
                float expected = counts[i] * scale + offset;
                assertEquals(expected, values[i], 0.01f, "pixel " + i);
            }
        }
    }
}

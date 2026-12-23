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

import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * {@link CMIP_MultiBand_DataSource} gives physical values, not the counts
 * stored in the file [3158].
 */
class CMIP_MultiBand_DataSourceTest {

    private static final String MCMIP_NAME =
        "OR_ABI-L2-MCMIPC-M6_G16_s20241001801172_e20241001803545_c20241001804025.ncml";

    @TempDir
    Path dir;

    @Test
    void eachBandIsScaledWithItsOwnScale() throws Exception {
        float reflScale = 0.00031746f;
        float emisScale = 0.0130622f;
        float emisOffset = 197.31f;
        int[] reflCounts = AbiFixture.consecutiveCounts(264);
        int[] emisCounts = AbiFixture.consecutiveCounts(3435);
        Path path = dir.resolve(MCMIP_NAME);
        new AbiFixture()
            .addBand("CMI_C01", reflScale, 0f, reflCounts)
            .addBand("CMI_C07", emisScale, emisOffset, emisCounts)
            .write(path);

        CMIP_MultiBand_DataSource source = new CMIP_MultiBand_DataSource(path.toFile());
        float[] reflectance = DataChoiceReader.readFullResolution(source, "C01");
        float[] kelvin = DataChoiceReader.readFullResolution(source, "C07");

        for (int i = 0; i < reflCounts.length; i++) {
            assertEquals(reflCounts[i] * reflScale, reflectance[i], 1e-5f, "C01 pixel " + i);
            assertEquals(emisCounts[i] * emisScale + emisOffset, kelvin[i], 0.001f, "C07 pixel " + i);
        }
    }
}

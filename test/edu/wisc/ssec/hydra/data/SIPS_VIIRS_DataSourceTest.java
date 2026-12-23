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
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.function.IntUnaryOperator;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * NASA VIIRS level 1B bands come out of {@link SIPS_VIIRS_DataSource} as
 * reflectance and brightness temperature, not as the counts stored in the file
 * [3158].
 *
 * <p>The real files are netCDF-4 with groups, which netCDF-Java can't write
 * without the netCDF C library. The fixture is a pair of NcML files with the
 * same variables, types and attributes, and the values inline. The data source
 * goes by the start of the file name, so they can be named like the real ones.
 *
 * <p>Images are (line, pixel), row-major, so pixel i is on line
 * {@code i / PIXELS}.
 */
class SIPS_VIIRS_DataSourceTest {

    private static final int LINES = 20;
    private static final int PIXELS = 10;
    private static final int SIZE = LINES * PIXELS;

    private static final int FILL_COUNT = 65535;
    private static final int FILL_PIXEL = 7;

    private static final float REFL_SCALE = 1.999176e-05f;

    /** Counts of the reflective band: past 32767, to check they are unsigned. */
    private static final int FIRST_REFL_COUNT = 40000;

    /** Brightness temperature (K) of each count; the real table has 65536 entries. */
    private static final float[] BT_TABLE = {-999.9f, 210f, 220f, 235f, 255f, 280f};

    @TempDir
    Path dir;

    private SIPS_VIIRS_SVM source;

    @BeforeEach
    void openFixture() throws Exception {
        Path bandsPath = dir.resolve("VNP02MOD.A2022039.0106.002.2022039073000.ncml");
        Path geoPath = dir.resolve("VNP03MOD.A2022039.0106.002.2022039071000.ncml");
        Files.writeString(bandsPath, bandsNcml());
        Files.writeString(geoPath, geolocationNcml());
        source = new SIPS_VIIRS_SVM(new File[] {bandsPath.toFile()});
    }

    @Test
    void reflectiveBandIsScaledAndDividedByTheCosineOfSolarZenith() throws Exception {
        float[] reflectance = DataChoiceReader.readFullResolution(source, "M05");

        assertEquals(SIZE, reflectance.length);
        for (int i = 0; i < SIZE; i++) {
            if (i == FILL_PIXEL) {
                assertTrue(Float.isNaN(reflectance[i]), "fill");
                continue;
            }
            // The sun is 60 degrees from the zenith on the first half of the
            // lines, where the cosine is 0.5, and 85 degrees on the rest.
            // Past 80 degrees no correction is made.
            float uncorrected = reflCount(i) * REFL_SCALE;
            float expected = isLowSun(i) ? uncorrected : uncorrected / 0.5f;
            assertEquals(expected, reflectance[i], 1e-4f, "pixel " + i);
        }
    }

    @Test
    void thermalBandIsLookedUpInTheBrightnessTemperatureTable() throws Exception {
        assertBrightnessTemperature(DataChoiceReader.readFullResolution(source, "M15"));
    }

    @Disabled("Known bug: BTbyLUT has no lookup for 32-bit counts, so M13 is radiance labeled BrightnessTemp")
    @Test
    void thirtyTwoBitThermalBandIsLookedUpToo() throws Exception {
        assertBrightnessTemperature(DataChoiceReader.readFullResolution(source, "M13"));
    }

    private static void assertBrightnessTemperature(float[] kelvin) {
        assertEquals(SIZE, kelvin.length);
        for (int i = 0; i < SIZE; i++) {
            int count = emisCount(i);
            // Count 0 is the table's own missing value, and 65535 is fill.
            if (count == 0 || count == FILL_COUNT) {
                assertTrue(Float.isNaN(kelvin[i]), "missing at pixel " + i);
            } else {
                assertEquals(BT_TABLE[count], kelvin[i], "pixel " + i);
            }
        }
    }

    private static int reflCount(int i) {
        return (i == FILL_PIXEL) ? FILL_COUNT : FIRST_REFL_COUNT + i;
    }

    private static int emisCount(int i) {
        return (i == FILL_PIXEL) ? FILL_COUNT : i % BT_TABLE.length;
    }

    private static boolean isLowSun(int i) {
        int line = i / PIXELS;
        return line >= LINES / 2;
    }

    // ---- fixture files ----

    private static String bandsNcml() {
        StringBuilder variables = new StringBuilder();
        variables.append(image("M05", "ushort", REFL_SCALE, FILL_COUNT, SIPS_VIIRS_DataSourceTest::reflCount));

        // The data source expects all five thermal bands. M13 is 32-bit in the
        // real files, the others 16-bit.
        for (String band : new String[] {"M12", "M13", "M14", "M15", "M16"}) {
            String type = band.equals("M13") ? "int" : "ushort";
            variables.append(image(band, type, 0.0003662612f, FILL_COUNT, SIPS_VIIRS_DataSourceTest::emisCount));
            variables.append("<variable name='" + band + "_brightness_temperature_lut' shape='number_of_LUT_values'"
                + " type='float'><values>");
            for (float kelvin : BT_TABLE) {
                variables.append(kelvin).append(' ');
            }
            variables.append("</values></variable>\n");
        }
        return ncml("observation_data", variables.toString());
    }

    private static String geolocationNcml() {
        StringBuilder variables = new StringBuilder();
        // A tenth of a degree between lines and between pixels.
        variables.append("<variable name='latitude' shape='number_of_lines number_of_pixels' type='float'><values>");
        for (int i = 0; i < SIZE; i++) {
            variables.append(40f + 0.1f * (i / PIXELS)).append(' ');
        }
        variables.append("</values></variable>\n");
        variables.append("<variable name='longitude' shape='number_of_lines number_of_pixels' type='float'><values>");
        for (int i = 0; i < SIZE; i++) {
            variables.append(-90f + 0.1f * (i % PIXELS)).append(' ');
        }
        variables.append("</values></variable>\n");
        // Hundredths of a degree.
        variables.append(image("solar_zenith", "short", 0.01f, -32768, i -> isLowSun(i) ? 8500 : 6000));
        return ncml("geolocation_data", variables.toString());
    }

    /** A (line, pixel) variable whose value at flattened index i is {@code counts(i)}. */
    private static String image(String name, String type, float scale, int fill, IntUnaryOperator counts) {
        StringBuilder text = new StringBuilder();
        text.append("<variable name='" + name + "' shape='number_of_lines number_of_pixels' type='" + type + "'>");
        text.append("<attribute name='_FillValue' type='" + type + "' value='" + fill + "'/>");
        text.append("<attribute name='scale_factor' type='float' value='" + scale + "'/>");
        text.append("<attribute name='add_offset' type='float' value='0.0'/>");
        text.append("<values>");
        for (int i = 0; i < SIZE; i++) {
            text.append(counts.applyAsInt(i)).append(' ');
        }
        text.append("</values></variable>\n");
        return text.toString();
    }

    private static String ncml(String group, String variables) {
        return "<netcdf xmlns='http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2'>\n"
            + "<dimension name='number_of_lines' length='" + LINES + "'/>\n"
            + "<dimension name='number_of_pixels' length='" + PIXELS + "'/>\n"
            + "<dimension name='number_of_LUT_values' length='" + BT_TABLE.length + "'/>\n"
            + "<group name='" + group + "'>\n" + variables + "</group>\n</netcdf>\n";
    }
}

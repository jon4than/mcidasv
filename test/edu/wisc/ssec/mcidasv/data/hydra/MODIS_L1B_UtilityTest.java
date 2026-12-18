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
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.time.Instant;
import java.util.Date;

import org.junit.jupiter.api.Test;

/**
 * Characterization tests for {@link MODIS_L1B_Utility}: MODIS emissive band numbering and the radiance to
 * brightness temperature conversion {@code MultiSpectralData} uses for MODIS L1B.
 */
class MODIS_L1B_UtilityTest {

    // CODATA 2018 exact values, independent of the class's 1993 constants
    private static final double PLANCK = 6.62607015e-34;    // joule seconds
    private static final double LIGHT = 2.99792458e8;       // meters per second
    private static final double BOLTZMANN = 1.380649e-23;   // joules per kelvin

    /** The emissive bands in index order: 20 to 25, then 27 to 36 (band 26 is a reflective band). */
    private static final int[] EMISSIVE_BANDS = {20, 21, 22, 23, 24, 25, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36};

    /**
     * Planck radiance in MODIS units (watts per square meter per steradian per micrometer) at the given wavelength
     * in meters.
     */
    private static double planckRadiance(double wavelength, double kelvin) {
        double perMeter = 2 * PLANCK * LIGHT * LIGHT
            / (Math.pow(wavelength, 5) * (Math.exp(PLANCK * LIGHT / (wavelength * BOLTZMANN * kelvin)) - 1));
        double perMicrometer = perMeter * 1.0e-6;
        return perMicrometer;
    }

    @Test
    void indexAndBandNumberAreInverses() throws Exception {
        for (int index = 0; index < EMISSIVE_BANDS.length; index++) {
            assertEquals(EMISSIVE_BANDS[index], MODIS_L1B_Utility.emissive_indexToBandNumber(index));
            assertEquals(index, MODIS_L1B_Utility.getIndexFromBandNumber(EMISSIVE_BANDS[index]));
        }
    }

    @Test
    void reflectiveAndUnknownBandsAreRefused() {
        for (int band : new int[] {19, 26, 37}) {
            assertThrows(Exception.class, () -> MODIS_L1B_Utility.getIndexFromBandNumber(band), "band " + band);
            assertThrows(Exception.class,
                () -> MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Aqua", band, new double[] {1}),
                "band " + band);
        }
    }

    @Test
    void unknownPlatformIsRefused() {
        assertThrows(Exception.class,
            () -> MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Suomi", 31, new double[] {1}));
    }

    /**
     * MCST's conversion: invert Planck at the band's effective central wavenumber, then apply the band's temperature
     * correction, T = (T_effective - intercept) / slope. Aqua band 31: 907.6808 per cm, slope 0.9995483, intercept
     * 0.1290129 K (MCST tables, the same values as in the class).
     */
    @Test
    void aquaBand31RadianceFor300KelvinConvertsBack() throws Exception {
        double wavelength = 1.0e-2 / 907.6808;                     // per cm to meters
        double effectiveKelvin = 0.9995483 * 300 + 0.1290129;
        double radiance = planckRadiance(wavelength, effectiveKelvin);

        double[] kelvin = MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Aqua", 31, new double[] {radiance});
        float[] kelvinFloat =
            MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Aqua", 31, new float[] {(float) radiance});

        assertEquals(300, kelvin[0], 0.01);
        assertEquals(300, kelvinFloat[0], 0.01);
    }

    @Test
    void terraAndAquaUseTheirOwnTables() throws Exception {
        double radiance = 9.5;

        double aqua = MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Aqua", 31, new double[] {radiance})[0];
        double terra = MODIS_L1B_Utility.modis_radiance_to_brightnessTemp("Terra", 31, new double[] {radiance})[0];

        // both near 300 K, but not equal: the effective wavenumbers differ by 0.5 per cm
        assertEquals(300, aqua, 5);
        assertEquals(300, terra, 5);
        assertEquals(true, Math.abs(aqua - terra) > 0.01, "aqua " + aqua + ", terra " + terra);
    }

    /**
     * 2024-03-20 12:00 UTC is within a few hours of the March equinox, so the sun is almost overhead at the equator on
     * the prime meridian (solar zenith within about 2 degrees: the equation of time puts the subsolar point near 2 E,
     * and the declination is under 0.1 degrees) and about 60 degrees from the zenith at 60 N.
     */
    private static final Date EQUINOX_NOON = Date.from(Instant.parse("2024-03-20T12:00:00Z"));

    /** 1 / cos(60 degrees) = 2: reflectances are divided by the cosine of the solar zenith angle. */
    @Test
    void solarZenithCorrectionFactors() {
        float[] lons = {0f, 0f};
        float[] lats = {0f, 60f};

        float[] factors = MODIS_L1B_Utility.reflectanceCorrForSolzen(lons, lats, EQUINOX_NOON);

        assertEquals(1.0, factors[0], 0.001);
        assertEquals(2.0, factors[1], 0.05);
    }

    @Test
    void solarZenithCorrectionDividesReflectances() {
        float[] values = {0.3f, 0.3f, 0.3f};
        float[] lons = {0f, 0f, Float.NaN};
        float[] lats = {0f, 60f, 60f};

        float[] corrected = MODIS_L1B_Utility.reflectanceCorrForSolzen(values, lons, lats, EQUINOX_NOON);

        assertEquals(0.3, corrected[0], 0.001);
        assertEquals(0.6, corrected[1], 0.015);
        // no geolocation: left as it was
        assertEquals(0.3f, corrected[2]);
    }

    /** The spectrum form: every channel of one pixel gets the same factor. */
    @Test
    void solarZenithCorrectionOfOnePixel() {
        float[] spectrum = {0.1f, 0.2f};

        float[] corrected = MODIS_L1B_Utility.reflectanceCorrForSolzen(spectrum, 0f, 60f, EQUINOX_NOON);
        float[] unlocated = MODIS_L1B_Utility.reflectanceCorrForSolzen(new float[] {0.1f}, Float.NaN, 60f, EQUINOX_NOON);

        assertEquals(0.2, corrected[0], 0.005);
        assertEquals(0.4, corrected[1], 0.01);
        assertEquals(0.1f, unlocated[0]);
    }

    /** The other direction is plain Planck at the band's central wavelength (11.0 micrometers for band 31). */
    @Test
    void brightnessTemperatureToRadianceIsPlanckAtTheCentralWavelength() throws Exception {
        float[][] radiance = MODIS_L1B_Utility.brightnessTemp_to_radiance(new float[][] {{300f}}, 31);

        // the class uses 1993 constants, which differ from CODATA 2018 by about 3 parts in 100,000 here
        double expected = planckRadiance(11.0e-6, 300);
        assertEquals(expected, radiance[0][0], expected * 1.0e-4);
    }
}

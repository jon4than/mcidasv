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
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.FieldImpl;
import visad.FlatField;
import visad.FunctionType;
import visad.Gridded3DDoubleSet;
import visad.Gridded3DSet;
import visad.Integer1DSet;
import visad.Integer2DSet;
import visad.RealTupleType;
import visad.RealType;
import visad.Set;
import visad.SetType;

/**
 * Characterization tests for {@link ProfileAlongTrack}'s median filter (used by
 * {@code MultiDimensionDataSource} on CALIPSO, CloudSat and HSRL profiles) and for the 3-D profile domain that
 * {@link ProfileAlongTrack3D} builds from a profile adapter.
 */
class ProfileAlongTrackTest {

    // Median filter grid: LENX values along the fastest-varying dimension, LENY rows of them.
    private static final int LENX = 37;
    private static final int LENY = 23;

    /** The window {@code MultiDimensionDataSource} asks for (getMedianFilterWindowWidth and Height are 10). */
    private static final int WINDOW = 10;

    // Profile fixture: TRACK profiles of VERT bins each, stored [track][vert] like HSRL and CALIPSO.
    private static final int TRACK = 12;
    private static final int VERT = 8;

    private static final String DATA = "pat_test_Backscatter";
    private static final String LON = "pat_test_gps_lon";
    private static final String LAT = "pat_test_gps_lat";

    // ---------------------------------------------------------------- median filter

    /**
     * A field of pseudo-random values (fixed seed) with about 10% of them missing, plus a 6 x 5 patch of missing
     * values like a data gap (Tom Rink's 86c1b073f fixed the filter on large patches of NaN).
     */
    private static float[] noisyFieldWithMissingValues() {
        Random random = new Random(3158);
        float[] values = new float[LENX * LENY];
        for (int k = 0; k < values.length; k++) {
            if (random.nextFloat() < 0.1f) {
                values[k] = Float.NaN;
            } else {
                values[k] = random.nextFloat() * 100f;
            }
        }
        // Row j, column i is at j * LENX + i.
        for (int j = 8; j < 13; j++) {
            for (int i = 15; i < 21; i++) {
                values[j * LENX + i] = Float.NaN;
            }
        }
        return values;
    }

    /**
     * The median filter written plainly, as the reference. For the pixel in column i of row j the window covers
     * columns i - windowX / 2 to i + windowX / 2 - 1 and rows j - windowY / 2 to j + windowY / 2 - 1, clipped to
     * the grid (the window McV's full sort uses). Missing values are left out of the window, the median is the
     * value at index n / 2 of the n values left once sorted (NaN if none are left), and a missing pixel stays
     * missing.
     */
    private static float[] referenceMedianFilter(float[] values, int lenx, int leny, int windowX, int windowY) {
        int halfX = windowX / 2;
        int halfY = windowY / 2;
        float[] result = new float[values.length];
        for (int j = 0; j < leny; j++) {
            for (int i = 0; i < lenx; i++) {
                float[] window = new float[windowX * windowY];
                int n = 0;
                for (int jj = Math.max(0, j - halfY); jj <= Math.min(leny - 1, j + halfY - 1); jj++) {
                    for (int ii = Math.max(0, i - halfX); ii <= Math.min(lenx - 1, i + halfX - 1); ii++) {
                        float value = values[jj * lenx + ii];
                        if (!Float.isNaN(value)) {
                            window[n] = value;
                            n++;
                        }
                    }
                }
                float median = Float.NaN;
                if (n > 0) {
                    Arrays.sort(window, 0, n);
                    median = window[n / 2];
                }
                if (Float.isNaN(values[j * lenx + i])) {
                    result[j * lenx + i] = Float.NaN;
                } else {
                    result[j * lenx + i] = median;
                }
            }
        }
        return result;
    }

    /**
     * The pixels (as "column,row") where two filtered fields differ, restricted to those whose whole window lies
     * inside the grid when {@code interiorOnly} is set. NaN equals NaN.
     */
    private static List<String> differingPixels(float[] expected, float[] actual, boolean interiorOnly) {
        int halfX = WINDOW / 2;
        int halfY = WINDOW / 2;
        List<String> differing = new ArrayList<>();
        for (int j = 0; j < LENY; j++) {
            for (int i = 0; i < LENX; i++) {
                boolean interior = i - halfX >= 0 && i + halfX <= LENX - 1
                    && j - halfY >= 0 && j + halfY <= LENY - 1;
                if (interiorOnly && !interior) {
                    continue;
                }
                int k = j * LENX + i;
                if (Float.compare(expected[k], actual[k]) != 0) {
                    differing.add(i + "," + j);
                }
            }
        }
        return differing;
    }

    @Test
    void medianFilterMatchesAFullSortAwayFromTheEdges() throws Exception {
        float[] values = noisyFieldWithMissingValues();
        float[] expected = referenceMedianFilter(values, LENX, LENY, WINDOW, WINDOW);

        float[] filtered = ProfileAlongTrack.medianFilter(values, LENX, LENY, WINDOW, WINDOW);

        assertEquals(List.of(), differingPixels(expected, filtered, true));
    }

    @Test
    @Disabled("Known bug: near the edges McV's sliding window adds pixels from the neighboring row "
        + "(columns below 0 or past the end wrap around) and drops the last row and column")
    void medianFilterMatchesAFullSortAtTheEdges() throws Exception {
        float[] values = noisyFieldWithMissingValues();
        float[] expected = referenceMedianFilter(values, LENX, LENY, WINDOW, WINDOW);

        float[] filtered = ProfileAlongTrack.medianFilter(values, LENX, LENY, WINDOW, WINDOW);

        assertEquals(List.of(), differingPixels(expected, filtered, false));
    }

    @Test
    void medianFilterKeepsMissingPixelsMissing() throws Exception {
        float[] values = noisyFieldWithMissingValues();

        float[] filtered = ProfileAlongTrack.medianFilter(values, LENX, LENY, WINDOW, WINDOW);

        for (int k = 0; k < values.length; k++) {
            assertEquals(Float.isNaN(values[k]), Float.isNaN(filtered[k]), "pixel " + k);
        }
    }

    /** A FlatField on a LENX by LENY grid (LENX fastest) holding the given values. */
    private static FlatField gridField(String rangeName, float[] values) throws Exception {
        RealType x = RealType.getRealType("pat_test_x");
        RealType y = RealType.getRealType("pat_test_y");
        RealTupleType grid = new RealTupleType(x, y);
        Integer2DSet domain = new Integer2DSet(grid, LENX, LENY);
        FunctionType type = new FunctionType(grid, RealType.getRealType(rangeName));
        FlatField field = new FlatField(type, domain);
        field.setSamples(new float[][] {values.clone()}, false);
        return field;
    }

    @Test
    void medianFilterOfAFlatFieldFiltersItsRange() throws Exception {
        float[] values = noisyFieldWithMissingValues();
        FlatField field = gridField("pat_test_flat", values);

        FlatField filtered = ProfileAlongTrack.medianFilter(field, WINDOW, WINDOW);

        float[] expected = ProfileAlongTrack.medianFilter(values, LENX, LENY, WINDOW, WINDOW);
        assertArrayEquals(expected, filtered.getFloats(false)[0]);
        assertArrayEquals(values, field.getFloats(false)[0], "the input field is left as it was");
    }

    @Test
    @Disabled("Known bug: medianFilter(FieldImpl) filters each step into a new FlatField and drops it, "
        + "so it returns an unfiltered copy (nothing in McV calls it)")
    void medianFilterOfASequenceFiltersEachStep() throws Exception {
        float[] values = noisyFieldWithMissingValues();
        FlatField step = gridField("pat_test_step", values);
        RealType time = RealType.getRealType("pat_test_step_index");
        Integer1DSet steps = new Integer1DSet(time, 2);
        FieldImpl sequence = new FieldImpl(new FunctionType(time, step.getType()), steps);
        sequence.setSample(0, step);
        sequence.setSample(1, step);

        FieldImpl filtered = ProfileAlongTrack.medianFilter(sequence, WINDOW, WINDOW);

        float[] expected = ProfileAlongTrack.medianFilter(values, LENX, LENY, WINDOW, WINDOW);
        for (int t = 0; t < 2; t++) {
            assertArrayEquals(expected, ((FlatField) filtered.getSample(t)).getFloats(false)[0], "step " + t);
        }
    }

    // ---------------------------------------------------------------- 3-D profile domain

    /**
     * An in-memory profile file: DATA is [TRACK][VERT] floats, LON and LAT are [TRACK][1] (as HSRL's gps_lon and
     * gps_lat), in doubles or floats. Profile t is at longitude -90 + 0.123456789 t and latitude 10 + 0.987654321 t:
     * more digits than a float holds, so a double domain can be told from a float one.
     */
    private static InMemoryReader profileFile(boolean doubleGeolocation) {
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"dim0", "dim1"}, new int[] {TRACK, VERT}, new float[TRACK * VERT]);
        double[] lons = new double[TRACK];
        double[] lats = new double[TRACK];
        for (int t = 0; t < TRACK; t++) {
            lons[t] = -90.0 + 0.123456789 * t;
            lats[t] = 10.0 + 0.987654321 * t;
        }
        if (doubleGeolocation) {
            reader.addArray(LON, new String[] {"dim0", "one"}, new int[] {TRACK, 1}, lons);
            reader.addArray(LAT, new String[] {"dim0", "one"}, new int[] {TRACK, 1}, lats);
        } else {
            reader.addArray(LON, new String[] {"dim0", "one"}, new int[] {TRACK, 1}, toFloats(lons));
            reader.addArray(LAT, new String[] {"dim0", "one"}, new int[] {TRACK, 1}, toFloats(lats));
        }
        return reader;
    }

    private static float[] toFloats(double[] values) {
        float[] floats = new float[values.length];
        for (int k = 0; k < values.length; k++) {
            floats[k] = (float) values[k];
        }
        return floats;
    }

    /** The metadata table MultiDimensionDataSource gives HSRL2D, for the in-memory file. */
    private static HashMap<String, Object> profileMetadata() {
        HashMap<String, Object> table = ProfileAlongTrack.getEmptyMetadataTable();
        table.put(ProfileAlongTrack.array_name, DATA);
        table.put(ProfileAlongTrack.trackDim_name, "dim0");
        table.put(ProfileAlongTrack.vertDim_name, "dim1");
        table.put(ProfileAlongTrack.longitude_name, LON);
        table.put(ProfileAlongTrack.latitude_name, LAT);
        table.put("array_dimension_names", new String[] {"dim0", "dim1"});
        return table;
    }

    /** HSRL2D with float geolocation, for the float path of ProfileAlongTrack3D. */
    private static class FloatGeolocationProfile extends HSRL2D {
        FloatGeolocationProfile(MultiDimensionReader reader, HashMap<String, Object> metadata) {
            super(reader, metadata);
        }

        @Override
        public float[] getTrackLongitude() throws Exception {
            return reader.getFloatArray(LON, new int[] {0, 0}, new int[] {TRACK, 1}, new int[] {1, 1});
        }

        @Override
        public float[] getTrackLatitude() throws Exception {
            return reader.getFloatArray(LAT, new int[] {0, 0}, new int[] {TRACK, 1}, new int[] {1, 1});
        }
    }

    /**
     * Checks a 3-D profile domain for HSRL2D's default subset: profiles 0, 5 and 10 (track stride 5) and bins 0,
     * 2, 4 and 6 (vertical stride 2), bins varying fastest. HSRL2D puts bin v at altitude -300 + 15 v meters.
     */
    private static void assertProfileDomain(Set domain, double tolerance) throws Exception {
        int[] profiles = {0, 5, 10};
        int[] bins = {0, 2, 4, 6};
        double[][] samples = domain.getDoubles(false);
        assertEquals(profiles.length * bins.length, samples[0].length);
        // Sample k is profile k / bins.length, bin k % bins.length.
        for (int p = 0; p < profiles.length; p++) {
            for (int b = 0; b < bins.length; b++) {
                int k = p * bins.length + b;
                int t = profiles[p];
                assertEquals(-90.0 + 0.123456789 * t, samples[0][k], tolerance, "longitude of sample " + k);
                assertEquals(10.0 + 0.987654321 * t, samples[1][k], tolerance, "latitude of sample " + k);
                assertEquals(-300.0 + 15.0 * bins[b], samples[2][k], tolerance, "altitude of sample " + k);
            }
        }
    }

    @Test
    void profileDomainWithDoubleGeolocationKeepsDoubles() throws Exception {
        ProfileAlongTrack adapter = new HSRL2D(profileFile(true), profileMetadata());
        ProfileAlongTrack3D adapter3D = new ProfileAlongTrack3D(adapter);
        Map<String, double[]> subset = adapter.getDefaultSubset();

        Set domain = adapter3D.makeDomain(subset);

        assertInstanceOf(Gridded3DDoubleSet.class, domain);
        assertEquals(RealTupleType.SpatialEarth3DTuple, ((SetType) domain.getType()).getDomain());
        assertProfileDomain(domain, 1.0e-12);
    }

    @Test
    void profileDomainWithFloatGeolocation() throws Exception {
        ProfileAlongTrack adapter = new FloatGeolocationProfile(profileFile(false), profileMetadata());
        ProfileAlongTrack3D adapter3D = new ProfileAlongTrack3D(adapter);
        Map<String, double[]> subset = adapter.getDefaultSubset();

        Set domain = adapter3D.makeDomain(subset);

        assertInstanceOf(Gridded3DSet.class, domain);
        assertTrue(!(domain instanceof Gridded3DDoubleSet), "float geolocation gives a float domain");
        assertProfileDomain(domain, 1.0e-4);
    }
}

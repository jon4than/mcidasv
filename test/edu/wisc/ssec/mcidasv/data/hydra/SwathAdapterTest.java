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
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import visad.CoordinateSystem;
import visad.Linear1DSet;
import visad.Linear2DSet;

/**
 * Characterization tests for {@link SwathAdapter}, written before HYDRA2's
 * version of the class replaced McV's [3158].
 *
 * <p>The swaths are small arrays in an {@link InMemoryReader} with dimensions
 * {@code (line, elem)}: line is the along-track ("Track") index and elem the
 * cross-track ("XTrack") index. Geolocation is at full resolution, with
 * longitude {@code -100 + 0.01 * elem} and latitude {@code 30 + 0.01 * line}.
 * Because line comes before elem in the array, the adapter's domain is
 * {@code (XTrack, Track)}: component 0 is elem, component 1 is line.
 *
 * <p>Metadata maps are built as {@code HashMap}s and subsets as
 * {@code Map<String, double[]>}, so the tests compile against both McV's
 * {@code Map} signatures and HYDRA2's {@code Object}/{@code HashMap} ones.
 */
class SwathAdapterTest {

    private static final String DATA = "radiance";
    private static final String LON = "lon";
    private static final String LAT = "lat";

    /** Domain component of the cross-track (elem) coordinate. */
    private static final int XTRACK_COMPONENT = 0;
    /** Domain component of the along-track (line) coordinate. */
    private static final int TRACK_COMPONENT = 1;

    /**
     * A reader with a float data array of {@code lines x elems} pixels and
     * full-resolution float geolocation.
     */
    private static InMemoryReader swathReader(int lines, int elems) {
        int pixels = lines * elems;
        float[] lons = new float[pixels];
        float[] lats = new float[pixels];
        for (int line = 0; line < lines; line++) {
            for (int elem = 0; elem < elems; elem++) {
                // row-major: pixel (line, elem) is at line * elems + elem
                int k = line * elems + elem;
                lons[k] = (float) (-100.0 + 0.01 * elem);
                lats[k] = (float) (30.0 + 0.01 * line);
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"line", "elem"}, new int[] {lines, elems}, new float[pixels]);
        reader.addArray(LON, new String[] {"line", "elem"}, new int[] {lines, elems}, lons);
        reader.addArray(LAT, new String[] {"line", "elem"}, new int[] {lines, elems}, lats);
        return reader;
    }

    /** Swath metadata naming the arrays and dimensions of {@link #swathReader}. */
    private static HashMap<String, Object> swathMetadata() {
        HashMap<String, Object> metadata = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        metadata.put("array_name", DATA);
        metadata.put("lon_array_name", LON);
        metadata.put("lat_array_name", LAT);
        metadata.put("Track", "line");
        metadata.put("XTrack", "elem");
        metadata.put("geo_Track", "line");
        metadata.put("geo_XTrack", "elem");
        return metadata;
    }

    /** A subset of data pixels: {first, last, stride} along and across track. */
    private static Map<String, double[]> subset(double[] track, double[] xtrack) {
        Map<String, double[]> subset = new HashMap<>();
        subset.put("Track", track.clone());
        subset.put("XTrack", xtrack.clone());
        return subset;
    }

    /** {first, last, length} of one component of a domain. */
    private static double[] firstLastLength(Linear2DSet domain, int component) throws Exception {
        Linear1DSet set = domain.getLinear1DComponent(component);
        double[] result = {set.getFirst(), set.getLast(), set.getLength()};
        return result;
    }

    /** Longitude and latitude of data pixel {@code (line, elem)} in a domain's navigation. */
    private static float[] locate(Linear2DSet domain, float line, float elem) throws Exception {
        CoordinateSystem cs = domain.getCoordinateSystem();
        // the domain is (XTrack, Track): elem first
        float[][] lonLat = cs.toReference(new float[][] {{elem}, {line}});
        float[] result = {lonLat[0][0], lonLat[1][0]};
        return result;
    }

    /**
     * The default subset covers the whole swath, at a stride of about
     * width / 256 (rounded, McV [2139]) made even, so a preview is roughly
     * 256 pixels wide. HYDRA2 truncates instead of rounding, which differs
     * for 400 (1 instead of 2) and 1000 (2 instead of 4).
     */
    @ParameterizedTest(name = "width {0} gives stride {1}")
    @CsvSource({
        "200, 1",
        "256, 1",
        "400, 2",
        "1000, 4",
        "1354, 4",
        "2048, 8",
        "3200, 12",
        "6400, 24",
    })
    void defaultStrideIsWidthOver256RoundedThenMadeEven(int width, int expectedStride) {
        int lines = 2;
        SwathAdapter adapter = new SwathAdapter(swathReader(lines, width), swathMetadata());

        Map<String, double[]> subset = adapter.getDefaultSubset();

        assertArrayEquals(new double[] {0, lines - 1, expectedStride}, subset.get("Track"));
        assertArrayEquals(new double[] {0, width - 1, expectedStride}, subset.get("XTrack"));
    }

    /**
     * {@code makeDomain} moves the first pixel up and the last pixel down to
     * whole pixels, then drops pixels past the last whole stride, and writes
     * the rounded first and last back into the subset.
     */
    @Test
    void makeDomainRoundsTheSubsetToWholePixelsOnTheStride() throws Exception {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());
        // lines 1 to 4; elems 2, 4, 6, 8 (9 is not on the stride)
        Map<String, double[]> subset = subset(new double[] {0.5, 4.7, 1}, new double[] {1.2, 9.9, 2});

        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset);

        assertArrayEquals(new double[] {1, 4, 4}, firstLastLength(domain, TRACK_COMPONENT));
        assertArrayEquals(new double[] {2, 8, 4}, firstLastLength(domain, XTRACK_COMPONENT));
        assertArrayEquals(new double[] {1, 4, 1}, subset.get("Track"));
        assertArrayEquals(new double[] {2, 9, 2}, subset.get("XTrack"));
    }

    @Test
    void equalSubsetsGetTheSameDomain() throws Exception {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());

        Linear2DSet first = (Linear2DSet) adapter.makeDomain(subset(new double[] {0, 5, 1}, new double[] {0, 11, 1}));
        Linear2DSet second = (Linear2DSet) adapter.makeDomain(subset(new double[] {0, 5, 1}, new double[] {0, 11, 1}));

        assertSame(first, second);
    }

    /** Going back to an earlier subset must not keep the domain of the one in between. */
    @Test
    void alternatingSubsetsEachGetTheirOwnDomain() throws Exception {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());
        double[] wholeTrack = {0, 5, 1};
        double[] wholeXTrack = {0, 11, 1};
        double[] partTrack = {2, 4, 2};
        double[] partXTrack = {3, 9, 3};

        adapter.makeDomain(subset(wholeTrack, wholeXTrack));
        Linear2DSet part = (Linear2DSet) adapter.makeDomain(subset(partTrack, partXTrack));
        Linear2DSet wholeAgain = (Linear2DSet) adapter.makeDomain(subset(wholeTrack, wholeXTrack));

        assertArrayEquals(new double[] {2, 4, 2}, firstLastLength(part, TRACK_COMPONENT));
        assertArrayEquals(new double[] {3, 9, 3}, firstLastLength(part, XTRACK_COMPONENT));
        assertArrayEquals(new double[] {0, 5, 6}, firstLastLength(wholeAgain, TRACK_COMPONENT));
        assertArrayEquals(new double[] {0, 11, 12}, firstLastLength(wholeAgain, XTRACK_COMPONENT));

        // pixel (line 4, elem 9) of the partial subset is navigated as such
        float[] lonLat = locate(part, 4, 9);
        assertEquals(-100.0 + 0.01 * 9, lonLat[0], 1.0e-5);
        assertEquals(30.0 + 0.01 * 4, lonLat[1], 1.0e-5);
    }

    /**
     * A caller that keeps one subset map and changes its coordinates between
     * calls must get the domain of the new coordinates.
     */
    @Test
    void changingTheSameSubsetMapGivesTheNewDomain() throws Exception {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());
        Map<String, double[]> subset = subset(new double[] {0, 5, 1}, new double[] {0, 11, 1});
        adapter.makeDomain(subset);

        subset.put("Track", new double[] {1, 3, 1});
        subset.put("XTrack", new double[] {2, 6, 2});
        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset);

        assertArrayEquals(new double[] {1, 3, 3}, firstLastLength(domain, TRACK_COMPONENT));
        assertArrayEquals(new double[] {2, 6, 3}, firstLastLength(domain, XTRACK_COMPONENT));
    }

    /**
     * HYDRA2's SwathAdapter can take geolocation from a second reader, for
     * products whose geolocation is in a separate file.
     */
    @Test
    void separateGeolocationReaderIsTheOneNavigationReads() throws Exception {
        InMemoryReader geoReader = swathReader(6, 12);
        InMemoryReader dataReader = new InMemoryReader();
        dataReader.addArray(DATA, new String[] {"line", "elem"}, new int[] {6, 12}, new float[6 * 12]);
        SwathAdapter adapter = new SwathAdapter(dataReader, swathMetadata(), geoReader);

        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset(new double[] {0, 5, 1}, new double[] {0, 11, 1}));

        assertSame(geoReader, adapter.getGeoReader());
        assertEquals(1, geoReader.readsOf(LON).size());
        float[] lonLat = locate(domain, 2, 7);
        assertEquals(-100.0 + 0.01 * 7, lonLat[0], 1.0e-5);
        assertEquals(30.0 + 0.01 * 2, lonLat[1], 1.0e-5);
    }

    @Test
    void datasetDomainIsTheWholeSwath() throws Exception {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());

        Linear2DSet domain = adapter.getDatasetDomain();

        assertArrayEquals(new double[] {0, 5, 6}, firstLastLength(domain, TRACK_COMPONENT));
        assertArrayEquals(new double[] {0, 11, 12}, firstLastLength(domain, XTRACK_COMPONENT));
    }

    /**
     * The base class's lon/lat-rectangle methods are not implemented for
     * swaths. McV's data sources call them whenever a region box is chosen
     * and fall back to the chooser's subset when they return null, so they
     * must not throw.
     */
    @Test
    void lonLatRectangleSubsetsFallBackInsteadOfThrowing() {
        SwathAdapter adapter = new SwathAdapter(swathReader(6, 12), swathMetadata());
        // a HashMap, the parameter type of HYDRA2's version
        HashMap<String, double[]> subset = new HashMap<>(subset(new double[] {0, 5, 1}, new double[] {0, 11, 1}));

        assertNull(adapter.getSubsetFromLonLatRect(30.0, 30.05, -100.0, -99.9));
        assertNull(adapter.getSubsetFromLonLatRect(30.0, 30.05, -100.0, -99.9, 1, 1, 1));
        assertSame(subset, adapter.getSubsetFromLonLatRect(subset, 30.0, 30.05, -100.0, -99.9));
    }
}

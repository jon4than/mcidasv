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
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;

import visad.CoordinateSystem;
import visad.Gridded2DSet;
import visad.Linear2DSet;

/**
 * Characterization tests for {@link SwathNavigation}, which reads the part of
 * a swath's longitude and latitude arrays that a subset needs and wraps it in
 * a {@link LongitudeLatitudeCoordinateSystem}. Written before HYDRA2's version
 * of the class replaced McV's [3158].
 *
 * <p>The swaths here are small arrays in an {@link InMemoryReader}, with
 * dimensions {@code (line, elem)}: line is the along-track ("Track") index and
 * elem the cross-track ("XTrack") index, in data pixels. Unless a test says
 * otherwise, each geolocation sample at data pixel {@code (line, elem)} holds
 * longitude {@code -100 + 0.01 * elem} and latitude {@code 30 + 0.01 * line},
 * so a test can tell from a value which pixel it came from, and an
 * interpolated location can be checked against the same formula.
 */
class SwathNavigationTest {

    private static final String DATA = "radiance";
    private static final String LON = "lon";
    private static final String LAT = "lat";

    /** Degrees of longitude or latitude per data pixel in the test swaths. */
    private static final double DEGREES_PER_PIXEL = 0.01;

    /**
     * Allowance for interpolated locations. The coordinate system
     * interpolates in a map projection, not in longitude and latitude, so a
     * location between samples is a little off the linear formula.
     */
    private static final double INTERPOLATION_TOLERANCE = 1.0e-4;

    private static double expectedLon(double elem) {
        return -100.0 + DEGREES_PER_PIXEL * elem;
    }

    private static double expectedLat(double line) {
        return 30.0 + DEGREES_PER_PIXEL * line;
    }

    /**
     * Longitudes and latitudes for a geolocation grid of
     * {@code geoLines x geoElems} samples, where geolocation sample
     * {@code g} lies on data pixel {@code g * skip + offset} in each
     * direction. Returns {@code {lons, lats}}, flattened row-major (elem
     * fastest).
     */
    private static float[][] linearGeolocation(int geoLines, int geoElems,
                                               int lineSkip, int lineOffset,
                                               int elemSkip, int elemOffset) {
        float[] lons = new float[geoLines * geoElems];
        float[] lats = new float[geoLines * geoElems];
        for (int geoLine = 0; geoLine < geoLines; geoLine++) {
            for (int geoElem = 0; geoElem < geoElems; geoElem++) {
                int pixelLine = geoLine * lineSkip + lineOffset;
                int pixelElem = geoElem * elemSkip + elemOffset;
                int k = geoLine * geoElems + geoElem;
                lons[k] = (float) expectedLon(pixelElem);
                lats[k] = (float) expectedLat(pixelLine);
            }
        }
        float[][] lonsAndLats = {lons, lats};
        return lonsAndLats;
    }

    /**
     * A reader with a float data array of {@code lines x elems} pixels and
     * float geolocation of {@code geoLines x geoElems} samples.
     */
    private static InMemoryReader swathReader(int lines, int elems, int geoLines, int geoElems,
                                              float[][] lonsAndLats) {
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"line", "elem"}, new int[] {lines, elems},
            new float[lines * elems]);
        reader.addArray(LON, new String[] {"geo_line", "geo_elem"}, new int[] {geoLines, geoElems},
            lonsAndLats[0]);
        reader.addArray(LAT, new String[] {"geo_line", "geo_elem"}, new int[] {geoLines, geoElems},
            lonsAndLats[1]);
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
        metadata.put("geo_Track", "geo_line");
        metadata.put("geo_XTrack", "geo_elem");
        return metadata;
    }

    /** A subset of data pixels: {first, last, stride} along and across track. */
    private static Map<String, double[]> subset(double[] track, double[] xtrack) {
        Map<String, double[]> subset = new HashMap<>();
        subset.put("Track", track.clone());
        subset.put("XTrack", xtrack.clone());
        return subset;
    }

    /** The navigation that {@code makeDomain} attaches to the subset's domain. */
    private static LongitudeLatitudeCoordinateSystem navigationOf(SwathAdapter adapter,
                                                                  Map<String, double[]> subset)
        throws Exception {
        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset);
        CoordinateSystem cs = domain.getCoordinateSystem();
        return (LongitudeLatitudeCoordinateSystem) cs;
    }

    /** Longitude and latitude of data pixel {@code (line, elem)}. */
    private static float[] locate(CoordinateSystem cs, float line, float elem) throws Exception {
        // the domain is (XTrack, Track): elem first
        float[][] lonLat = cs.toReference(new float[][] {{elem}, {line}});
        float[] result = {lonLat[0][0], lonLat[1][0]};
        return result;
    }

    @Test
    void fullResolutionGeolocationIsReadAtTheSubsetStride() throws Exception {
        float[][] geo = linearGeolocation(6, 8, 1, 0, 1, 0);
        InMemoryReader reader = swathReader(6, 8, 6, 8, geo);
        SwathAdapter adapter = new SwathAdapter(reader, swathMetadata());

        // lines 1, 3, 5 and elems 2, 4, 6
        Map<String, double[]> subset = subset(new double[] {1, 5, 2}, new double[] {2, 7, 2});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        List<InMemoryReader.Read> lonReads = reader.readsOf(LON);
        assertEquals(1, lonReads.size());
        InMemoryReader.Read read = lonReads.get(0);
        assertArrayEquals(new int[] {1, 2}, read.start);
        assertArrayEquals(new int[] {3, 3}, read.count);
        assertArrayEquals(new int[] {2, 2}, read.stride);

        Gridded2DSet gset = cs.getTheGridded2DSet();
        assertArrayEquals(new int[] {3, 3}, gset.getLengths());

        float[] lonLat = locate(cs, 3, 4);
        assertEquals(expectedLon(4), lonLat[0], 1.0e-5);
        assertEquals(expectedLat(3), lonLat[1], 1.0e-5);
    }

    /**
     * MODIS 1 km style: geolocation every 5 pixels in both directions,
     * starting at pixel 2. At stride 10 every other geolocation sample is
     * read, at pixels 2, 12, 22, ...; data pixels in between are
     * interpolated, and the corners extrapolated.
     */
    @Test
    void geolocationEveryFifthPixelIsInterpolatedToTheData() throws Exception {
        // geolocation lines at pixels 2, 7, 12, 17 and elems at 2, 7, ..., 27
        float[][] geo = linearGeolocation(4, 6, 5, 2, 5, 2);
        InMemoryReader reader = swathReader(20, 30, 4, 6, geo);
        HashMap<String, Object> metadata = swathMetadata();
        metadata.put(SwathAdapter.geo_track_skip_name, "5.0");
        metadata.put(SwathAdapter.geo_xtrack_skip_name, "5.0");
        metadata.put(SwathAdapter.geo_track_offset_name, "2.0");
        metadata.put(SwathAdapter.geo_xtrack_offset_name, "2.0");
        SwathAdapter adapter = new SwathAdapter(reader, metadata);

        Map<String, double[]> subset = subset(new double[] {0, 19, 10}, new double[] {0, 29, 10});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        // geolocation lines 0 and 2 (pixels 2 and 12), elems 0, 2 and 4 (pixels 2, 12, 22)
        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {0, 0}, read.start);
        assertArrayEquals(new int[] {2, 3}, read.count);
        assertArrayEquals(new int[] {2, 2}, read.stride);

        float[][] pixels = {{0, 0}, {10, 10}, {10, 20}, {12, 22}};
        for (float[] pixel : pixels) {
            float[] lonLat = locate(cs, pixel[0], pixel[1]);
            String where = "line " + pixel[0] + ", elem " + pixel[1];
            assertEquals(expectedLon(pixel[1]), lonLat[0], INTERPOLATION_TOLERANCE, where);
            assertEquals(expectedLat(pixel[0]), lonLat[1], INTERPOLATION_TOLERANCE, where);
        }
    }

    /**
     * Geolocation at every line but only every 5th elem. McV's old version
     * decided whether to skip geolocation samples from the along-track ratio
     * alone, then divided by a cross-track geolocation stride of
     * {@code round(stride / 5) = round(0.4) = 0}. HYDRA2's checks each
     * direction separately and reads every cross-track sample [3158].
     */
    @Test
    void unequalGeolocationRatiosAreCheckedSeparately() throws Exception {
        // geolocation elems at pixels 0, 5, 10, 15
        float[][] geo = linearGeolocation(10, 4, 1, 0, 5, 0);
        InMemoryReader reader = swathReader(10, 20, 10, 4, geo);
        HashMap<String, Object> metadata = swathMetadata();
        metadata.put(SwathAdapter.geo_xtrack_skip_name, "5.0");
        SwathAdapter adapter = new SwathAdapter(reader, metadata);

        Map<String, double[]> subset = subset(new double[] {0, 9, 2}, new double[] {0, 19, 2});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {0, 0}, read.start);
        assertArrayEquals(new int[] {5, 4}, read.count);
        assertArrayEquals(new int[] {2, 1}, read.stride);

        float[] lonLat = locate(cs, 4, 10);
        assertEquals(expectedLon(10), lonLat[0], INTERPOLATION_TOLERANCE);
        assertEquals(expectedLat(4), lonLat[1], INTERPOLATION_TOLERANCE);
    }

    /**
     * Float geolocation goes through a {@link RangeProcessor}, as in HYDRA2:
     * a fill value becomes NaN (McV used to keep it as a number).
     */
    @Test
    void floatGeolocationFillValueBecomesNaN() throws Exception {
        float[][] geo = linearGeolocation(6, 8, 1, 0, 1, 0);
        geo[0][0] = -999f;
        InMemoryReader reader = swathReader(6, 8, 6, 8, geo);
        reader.addAttribute(LON, "_FillValue", HDFArray.make(new float[] {-999f}));
        reader.addAttribute(LAT, "_FillValue", HDFArray.make(new float[] {-999f}));
        HashMap<String, Object> metadata = swathMetadata();
        metadata.put(SwathAdapter.geo_fillValue_name, "_FillValue");
        SwathAdapter adapter = new SwathAdapter(reader, metadata);

        Map<String, double[]> subset = subset(new double[] {0, 5, 1}, new double[] {0, 7, 1});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        float[][] samples = cs.getTheGridded2DSet().getSamples(false);
        assertTrue(Float.isNaN(samples[0][0]));
        assertEquals((float) expectedLat(0), samples[1][0]);
    }

    /**
     * A float geolocation value outside the array's {@code valid_range}
     * becomes NaN, as in HYDRA2 (McV used to keep it).
     */
    @Test
    void floatGeolocationOutsideValidRangeBecomesNaN() throws Exception {
        float[][] geo = linearGeolocation(6, 8, 1, 0, 1, 0);
        // last sample, away from the center the coordinate system projects about
        geo[1][47] = 95f;
        InMemoryReader reader = swathReader(6, 8, 6, 8, geo);
        reader.addAttribute(LAT, "valid_range", HDFArray.make(new float[] {-90f, 90f}));
        SwathAdapter adapter = new SwathAdapter(reader, swathMetadata());

        Map<String, double[]> subset = subset(new double[] {0, 5, 1}, new double[] {0, 7, 1});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        float[][] samples = cs.getTheGridded2DSet().getSamples(false);
        assertTrue(Float.isNaN(samples[1][47]));
    }

    /**
     * Short geolocation is unpacked with the scale and offset attributes the
     * metadata names: {@code value = scale * (count - offset)}. McV's
     * {@code SwathAdapter.geo_offset_name} is the string
     * {@code "geo_scale_name"}, so the offset attribute is looked up under
     * the scale attribute's name. HYDRA2's {@code SwathAdapter} fixes it.
     */
    @Test
    void shortGeolocationUsesItsOwnOffset() throws Exception {
        float[][] geo = linearGeolocation(6, 8, 1, 0, 1, 0);
        float scale = 0.01f;
        float offset = -12000f;
        short[] lonCounts = new short[geo[0].length];
        short[] latCounts = new short[geo[1].length];
        for (int k = 0; k < lonCounts.length; k++) {
            // invert value = scale * (count - offset)
            lonCounts[k] = (short) Math.round(geo[0][k] / scale + offset);
            latCounts[k] = (short) Math.round(geo[1][k] / scale + offset);
        }

        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"line", "elem"}, new int[] {6, 8}, new float[48]);
        reader.addArray(LON, new String[] {"geo_line", "geo_elem"}, new int[] {6, 8}, lonCounts);
        reader.addArray(LAT, new String[] {"geo_line", "geo_elem"}, new int[] {6, 8}, latCounts);
        for (String name : new String[] {LON, LAT}) {
            reader.addAttribute(name, "SCALE_FACTOR", HDFArray.make(new float[] {scale}));
            reader.addAttribute(name, "ADD_OFFSET", HDFArray.make(new float[] {offset}));
        }
        HashMap<String, Object> metadata = swathMetadata();
        metadata.put("geo_scale_name", "SCALE_FACTOR");
        metadata.put("geo_offset_name", "ADD_OFFSET");
        SwathAdapter adapter = new SwathAdapter(reader, metadata);

        Map<String, double[]> subset = subset(new double[] {0, 5, 1}, new double[] {0, 7, 1});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        float[][] samples = cs.getTheGridded2DSet().getSamples(false);
        assertEquals(geo[0][9], samples[0][9], 1.0e-3);
        assertEquals(geo[1][9], samples[1][9], 1.0e-3);
    }

    /**
     * Int geolocation is unpacked like short geolocation (McV used to throw
     * {@code UnsupportedOperationException}; HYDRA2's code is restored).
     */
    @Test
    void intGeolocationIsScaled() throws Exception {
        float[][] geo = linearGeolocation(6, 8, 1, 0, 1, 0);
        float scale = 0.001f;
        int[] lonCounts = new int[geo[0].length];
        int[] latCounts = new int[geo[1].length];
        for (int k = 0; k < lonCounts.length; k++) {
            // invert value = scale * count (no offset attribute)
            lonCounts[k] = Math.round(geo[0][k] / scale);
            latCounts[k] = Math.round(geo[1][k] / scale);
        }

        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"line", "elem"}, new int[] {6, 8}, new float[48]);
        reader.addArray(LON, new String[] {"geo_line", "geo_elem"}, new int[] {6, 8}, lonCounts);
        reader.addArray(LAT, new String[] {"geo_line", "geo_elem"}, new int[] {6, 8}, latCounts);
        for (String name : new String[] {LON, LAT}) {
            reader.addAttribute(name, "SCALE_FACTOR", HDFArray.make(new float[] {scale}));
        }
        HashMap<String, Object> metadata = swathMetadata();
        metadata.put("geo_scale_name", "SCALE_FACTOR");
        SwathAdapter adapter = new SwathAdapter(reader, metadata);

        Map<String, double[]> subset = subset(new double[] {0, 5, 1}, new double[] {0, 7, 1});
        LongitudeLatitudeCoordinateSystem cs = navigationOf(adapter, subset);

        float[][] samples = cs.getTheGridded2DSet().getSamples(false);
        assertEquals(geo[0][9], samples[0][9], 1.0e-3);
        assertEquals(geo[1][9], samples[1][9], 1.0e-3);
    }
}

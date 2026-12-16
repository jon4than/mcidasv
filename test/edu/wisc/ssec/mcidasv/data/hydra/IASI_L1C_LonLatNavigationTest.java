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

import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.Gridded2DSet;
import visad.Linear2DSet;

/**
 * Characterization tests for {@link IASI_L1C_LonLatNavigation}, the
 * navigation of IASI L1C from EUMETSAT's HDF5 files. Written before HYDRA2's
 * version of the class replaced McV's [3158].
 *
 * <p>IASI scans 30 fields of regard (EFOVs) per scan line, each a 2 x 2
 * square of instantaneous fields of view (IFOVs). The file stores one row
 * per scan line: 120 values, the 4 IFOVs of EFOV 0, then of EFOV 1, and so
 * on. {@link IASI_L1C_SwathAdapter} presents that as a swath of 60 pixels
 * across and 2 lines per scan line, and the navigation reorders the
 * geolocation to match: IFOV {@code k} of EFOV {@code i} on scan line
 * {@code j} goes to swath line {@code 2j + dy} and pixel {@code 2i + dx},
 * with {@code (dy, dx)} = (0, 1), (1, 1), (1, 0), (0, 0) for {@code k} = 0 to 3
 * ({@link IASI_L1C_Utility#ifov_order2}).
 *
 * <p>The geolocation here is identifiable rather than realistic: the value
 * stored at flattened file index {@code n} is longitude {@code n / 1000}
 * degrees and latitude {@code 10 + n / 1000} degrees, as integers in
 * microdegrees like the real files.
 */
class IASI_L1C_LonLatNavigationTest {

    private static final String DATA = "SPECT_DATA";
    private static final String LON = "SPECT_LON_ARRAY";
    private static final String LAT = "SPECT_LAT_ARRAY";

    private static final int SCAN_LINES = 2;
    private static final int VALUES_PER_SCAN_LINE = 120;
    private static final int CHANNELS = 3;

    /** Swath size that {@link IASI_L1C_SwathAdapter} presents. */
    private static final int SWATH_LINES = 2 * SCAN_LINES;
    private static final int SWATH_PIXELS = VALUES_PER_SCAN_LINE / 2;

    /** Navigation values are microdegrees scaled to float degrees. */
    private static final double TOLERANCE = 1.0e-5;

    private static double lonOfFileIndex(int n) {
        return n / 1000.0;
    }

    private static double latOfFileIndex(int n) {
        return 10.0 + n / 1000.0;
    }

    /** The flattened file index of the IFOV at swath line {@code line}, pixel {@code pixel}. */
    private static int fileIndexOf(int line, int pixel) {
        int scanLine = line / 2;
        int efov = pixel / 2;
        int dy = line % 2;
        int dx = pixel % 2;
        // invert ifov_order2: (dy, dx) -> IFOV number k
        int ifov;
        if (dy == 0 && dx == 1) {
            ifov = 0;
        } else if (dy == 1 && dx == 1) {
            ifov = 1;
        } else if (dy == 1 && dx == 0) {
            ifov = 2;
        } else {
            ifov = 3;
        }
        int index = scanLine * VALUES_PER_SCAN_LINE + efov * 4 + ifov;
        return index;
    }

    private static InMemoryReader iasiReader() {
        int count = SCAN_LINES * VALUES_PER_SCAN_LINE;
        int[] lons = new int[count];
        int[] lats = new int[count];
        for (int n = 0; n < count; n++) {
            lons[n] = (int) Math.round(lonOfFileIndex(n) * 1.0e6);
            lats[n] = (int) Math.round(latOfFileIndex(n) * 1.0e6);
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"dim0", "dim1", "dim2"},
            new int[] {SCAN_LINES, VALUES_PER_SCAN_LINE, CHANNELS}, new float[count * CHANNELS]);
        reader.addArray(LON, new String[] {"dim0", "dim1"}, new int[] {SCAN_LINES, VALUES_PER_SCAN_LINE}, lons);
        reader.addArray(LAT, new String[] {"dim0", "dim1"}, new int[] {SCAN_LINES, VALUES_PER_SCAN_LINE}, lats);
        return reader;
    }

    /** The metadata {@code MultiSpectralDataSource} gives IASI L1C HDF5 files. */
    private static IASI_L1C_SwathAdapter iasiAdapter(InMemoryReader reader) {
        Map<String, Object> table = SwathAdapter.getEmptyMetadataTable();
        table.put("array_name", DATA);
        table.put("lon_array_name", LON);
        table.put("lat_array_name", LAT);
        table.put("XTrack", "dim1");
        table.put("Track", "dim0");
        table.put("geo_XTrack", "dim1");
        table.put("geo_Track", "dim0");
        table.put("product_name", "IASI_L1C_xxx");
        table.put(SpectrumAdapter.channelIndex_name, "dim2");
        return new IASI_L1C_SwathAdapter(reader, table);
    }

    private static Map<String, double[]> subset(double[] track, double[] xtrack) {
        Map<String, double[]> subset = new HashMap<>();
        subset.put("Track", track.clone());
        subset.put("XTrack", xtrack.clone());
        return subset;
    }

    private static Gridded2DSet geolocationOf(IASI_L1C_SwathAdapter adapter, Map<String, double[]> subset)
        throws Exception {
        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset);
        LongitudeLatitudeCoordinateSystem cs = (LongitudeLatitudeCoordinateSystem) domain.getCoordinateSystem();
        return cs.getTheGridded2DSet();
    }

    @Test
    void swathAdapterPresentsTwoLinesPerScanLine() {
        IASI_L1C_SwathAdapter adapter = iasiAdapter(iasiReader());
        assertEquals(SWATH_LINES, adapter.getTrackLength());
        assertEquals(SWATH_PIXELS, adapter.getXTrackLength());
    }

    @Test
    void wholeSwathIsReorderedIntoSwathPixels() throws Exception {
        InMemoryReader reader = iasiReader();
        IASI_L1C_SwathAdapter adapter = iasiAdapter(reader);

        Map<String, double[]> subset = subset(new double[] {0, SWATH_LINES - 1, 1},
            new double[] {0, SWATH_PIXELS - 1, 1});
        Gridded2DSet gset = geolocationOf(adapter, subset);

        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {0, 0}, read.start);
        assertArrayEquals(new int[] {SCAN_LINES, VALUES_PER_SCAN_LINE}, read.count);
        assertArrayEquals(new int[] {1, 1}, read.stride);

        assertArrayEquals(new int[] {SWATH_PIXELS, SWATH_LINES}, gset.getLengths());
        float[][] samples = gset.getSamples(false);
        for (int line = 0; line < SWATH_LINES; line++) {
            for (int pixel = 0; pixel < SWATH_PIXELS; pixel++) {
                int k = line * SWATH_PIXELS + pixel;
                int n = fileIndexOf(line, pixel);
                String where = "line " + line + ", pixel " + pixel;
                assertEquals(lonOfFileIndex(n), samples[0][k], TOLERANCE, where);
                assertEquals(latOfFileIndex(n), samples[1][k], TOLERANCE, where);
            }
        }
        // spot checks of the layout: pixel (0, 0) is IFOV 3 of EFOV 0, (0, 1)
        // IFOV 0, (1, 1) IFOV 1, (1, 0) IFOV 2, and line 2 starts scan line 1
        assertEquals(3, fileIndexOf(0, 0));
        assertEquals(0, fileIndexOf(0, 1));
        assertEquals(1, fileIndexOf(1, 1));
        assertEquals(2, fileIndexOf(1, 0));
        assertEquals(123, fileIndexOf(2, 0));
    }

    /**
     * McV's version always reads whole scan lines from the first, so a
     * subset that doesn't start at line 0 and pixel 0 gets more geolocation
     * than its domain has points, and building the set fails. HYDRA2's reads
     * from the subset's start. (McV's {@link IASI_L1C_SwathAdapter#getData}
     * also ignores the start; that is a separate class.)
     */
    @Disabled("Known bug: McV's IASI_L1C_LonLatNavigation ignores the subset's start; HYDRA2's"
        + " version honors it [3158]")
    @Test
    void subsetStartingMidSwathIsReadFromItsStart() throws Exception {
        InMemoryReader reader = iasiReader();
        IASI_L1C_SwathAdapter adapter = iasiAdapter(reader);

        // swath lines 2-3 (scan line 1) and pixels 10-59 (EFOVs 5-29)
        int firstLine = 2;
        int firstPixel = 10;
        Map<String, double[]> subset = subset(new double[] {firstLine, SWATH_LINES - 1, 1},
            new double[] {firstPixel, SWATH_PIXELS - 1, 1});
        Gridded2DSet gset = geolocationOf(adapter, subset);

        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {1, 20}, read.start);
        assertArrayEquals(new int[] {1, 100}, read.count);

        int lines = SWATH_LINES - firstLine;
        int pixels = SWATH_PIXELS - firstPixel;
        assertArrayEquals(new int[] {pixels, lines}, gset.getLengths());
        float[][] samples = gset.getSamples(false);
        for (int line = 0; line < lines; line++) {
            for (int pixel = 0; pixel < pixels; pixel++) {
                int k = line * pixels + pixel;
                int n = fileIndexOf(line + firstLine, pixel + firstPixel);
                String where = "subset line " + line + ", pixel " + pixel;
                assertEquals(lonOfFileIndex(n), samples[0][k], TOLERANCE, where);
                assertEquals(latOfFileIndex(n), samples[1][k], TOLERANCE, where);
            }
        }
    }
}

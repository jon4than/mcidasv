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

import org.junit.jupiter.api.Test;

import visad.Gridded2DSet;
import visad.Linear2DSet;

/**
 * Tests for {@link CrIS_SDR_LonLatNavigation} with {@link CrIS_SDR_SwathAdapter}
 * and {@code CrIS_RangeProcessor}, HYDRA2's versions as merged for [3158].
 *
 * <p>CrIS SDR files store radiances as {@code (scan, FOR, FOV, channel)} and
 * geolocation as {@code (scan, FOR, FOV)}: 30 fields of regard per scan, each
 * a 3 x 3 square of 9 fields of view. The adapter presents the swath as 3
 * lines per scan and 3 x 30 = 90 pixels per line, each FOR's 9 FOVs laid out
 * as a 3 x 3 block in the order {@code CrIS_SDR_Utility.ifov_order} gives
 * (FOV {@code k} at line {@code ifov_order[k][0]} and pixel
 * {@code ifov_order[k][1]} of its block). The navigation and the range
 * processor apply the same layout to geolocation and to radiances.
 *
 * <p>The value stored at flattened file index {@code n} is longitude
 * {@code n / 1000} and latitude {@code 10 + n / 1000} degrees, and radiance
 * {@code n}.
 */
class CrIS_SDR_LonLatNavigationTest {

    private static final String DATA = "ES_RealLW";
    private static final String LON = "Longitude";
    private static final String LAT = "Latitude";

    private static final int SCANS = 4;
    private static final int FORS = 30;
    private static final int FOVS = 9;
    private static final int CHANNELS = 1;

    /** Swath lines per scan and pixels per FOR: each FOR is 3 x 3 FOVs. */
    private static final int FOV_ROWS = 3;

    private static final int SWATH_LINES = SCANS * FOV_ROWS;
    private static final int SWATH_PIXELS = FORS * FOV_ROWS;

    private static double lonOfFileIndex(int n) {
        return n / 1000.0;
    }

    private static double latOfFileIndex(int n) {
        return 10.0 + n / 1000.0;
    }

    /**
     * The file index (storage order {@code (scan, FOR, FOV)}) of the FOV
     * shown at swath line {@code line} and pixel {@code pixel}.
     */
    private static int fileIndexAt(int line, int pixel) {
        int scan = line / FOV_ROWS;
        int forIndex = pixel / FOV_ROWS;
        int rowInFor = line % FOV_ROWS;
        int columnInFor = pixel % FOV_ROWS;
        int fov = -1;
        for (int k = 0; k < FOVS; k++) {
            int[] place = CrIS_SDR_Utility.ifov_order[k];
            if (place[0] == rowInFor && place[1] == columnInFor) {
                fov = k;
            }
        }
        int fileIndex = (scan * FORS + forIndex) * FOVS + fov;
        return fileIndex;
    }

    private static InMemoryReader crisReader() {
        int count = SCANS * FORS * FOVS;
        float[] lons = new float[count];
        float[] lats = new float[count];
        float[] radiances = new float[count * CHANNELS];
        for (int n = 0; n < count; n++) {
            lons[n] = (float) lonOfFileIndex(n);
            lats[n] = (float) latOfFileIndex(n);
            radiances[n] = n;
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"dim0", "dim1", "dim2", "dim3"},
            new int[] {SCANS, FORS, FOVS, CHANNELS}, radiances);
        reader.addArray(LON, new String[] {"dim0", "dim1", "dim2"}, new int[] {SCANS, FORS, FOVS}, lons);
        reader.addArray(LAT, new String[] {"dim0", "dim1", "dim2"}, new int[] {SCANS, FORS, FOVS}, lats);
        return reader;
    }

    /** The swath metadata {@code SuomiNPPDataSource} gives CrIS SDR files. */
    private static CrIS_SDR_SwathAdapter crisAdapter(InMemoryReader reader) {
        HashMap<String, Object> table = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        table.put("array_name", DATA);
        table.put("lon_array_name", LON);
        table.put("lat_array_name", LAT);
        table.put("XTrack", "dim1");
        table.put("Track", "dim0");
        table.put("geo_XTrack", "dim1");
        table.put("geo_Track", "dim0");
        table.put("product_name", "CrIS_SDR");
        table.put(SpectrumAdapter.channelIndex_name, "dim3");
        table.put(SpectrumAdapter.FOVindex_name, "dim2");
        return new CrIS_SDR_SwathAdapter(reader, table, reader);
    }

    /** A swath subset (lines and pixels, stride 1). */
    private static HashMap<String, double[]> swathSubset(int firstLine, int lastLine, int firstPixel, int lastPixel) {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put("Track", new double[] {firstLine, lastLine, 1});
        subset.put("XTrack", new double[] {firstPixel, lastPixel, 1});
        return subset;
    }

    private static Gridded2DSet geolocationOf(Linear2DSet domain) {
        LongitudeLatitudeCoordinateSystem cs = (LongitudeLatitudeCoordinateSystem) domain.getCoordinateSystem();
        return cs.getTheGridded2DSet();
    }

    @Test
    void swathAdapterPresentsThreeLinesPerScan() {
        CrIS_SDR_SwathAdapter adapter = crisAdapter(crisReader());
        assertEquals(SWATH_LINES, adapter.getTrackLength());
        assertEquals(SWATH_PIXELS, adapter.getXTrackLength());
    }

    @Test
    void wholeSwathGeolocationIsLaidOutByFor() throws Exception {
        InMemoryReader reader = crisReader();
        CrIS_SDR_SwathAdapter adapter = crisAdapter(reader);

        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(swathSubset(0, SWATH_LINES - 1, 0, SWATH_PIXELS - 1));
        Gridded2DSet gset = geolocationOf(domain);

        // geolocation is read in storage units: every scan, FOR and FOV
        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {0, 0, 0}, read.start);
        assertArrayEquals(new int[] {SCANS, FORS, FOVS}, read.count);
        assertArrayEquals(new int[] {1, 1, 1}, read.stride);

        assertArrayEquals(new int[] {SWATH_PIXELS, SWATH_LINES}, gset.getLengths());
        float[][] samples = gset.getSamples(false);
        for (int line = 0; line < SWATH_LINES; line++) {
            for (int pixel = 0; pixel < SWATH_PIXELS; pixel++) {
                // pixel varies fastest in the domain
                int sample = line * SWATH_PIXELS + pixel;
                int n = fileIndexAt(line, pixel);
                String where = "line " + line + " pixel " + pixel;
                assertEquals((float) lonOfFileIndex(n), samples[0][sample], where);
                assertEquals((float) latOfFileIndex(n), samples[1][sample], where);
            }
        }
    }

    @Test
    void subsetGeolocationIsReadForWholeFors() throws Exception {
        InMemoryReader reader = crisReader();
        CrIS_SDR_SwathAdapter adapter = crisAdapter(reader);

        // lines 3 to 8 are scans 1 and 2; pixels 6 to 14 are FORs 2 to 4
        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(swathSubset(3, 8, 6, 14));
        Gridded2DSet gset = geolocationOf(domain);

        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {1, 2, 0}, read.start);
        assertArrayEquals(new int[] {2, 3, FOVS}, read.count);

        assertArrayEquals(new int[] {9, 6}, gset.getLengths());
        float[][] samples = gset.getSamples(false);
        int firstSample = 0;
        assertEquals((float) lonOfFileIndex(fileIndexAt(3, 6)), samples[0][firstSample]);
        int lastSample = 6 * 9 - 1;
        assertEquals((float) lonOfFileIndex(fileIndexAt(8, 14)), samples[0][lastSample]);
    }

    @Test
    void radiancesShareTheGeolocationLayout() throws Exception {
        InMemoryReader reader = crisReader();
        CrIS_SDR_SwathAdapter adapter = crisAdapter(reader);

        // a subset in storage units (scans 1 and 2, FORs 2 to 4, every FOV),
        // as the adapter passes it to the range processor
        HashMap<String, double[]> storageSubset = new HashMap<>();
        storageSubset.put("Track", new double[] {1, 2, 1});
        storageSubset.put("XTrack", new double[] {2, 4, 1});
        storageSubset.put(SpectrumAdapter.FOVindex_name, new double[] {0, FOVS - 1, 1});
        storageSubset.put(SpectrumAdapter.channelIndex_name, new double[] {0, 0, 1});
        float[] read = (float[]) adapter.readArray(storageSubset);
        float[] laidOut = adapter.processRange(read, storageSubset);

        int lines = 6;
        int pixels = 9;
        for (int line = 0; line < lines; line++) {
            for (int pixel = 0; pixel < pixels; pixel++) {
                // offset by the subset's first swath line (3) and pixel (6)
                float expected = fileIndexAt(3 + line, 6 + pixel);
                assertEquals(expected, laidOut[line * pixels + pixel], "line " + line + " pixel " + pixel);
            }
        }
    }
}

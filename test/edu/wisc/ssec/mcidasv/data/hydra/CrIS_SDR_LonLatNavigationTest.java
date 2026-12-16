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

import org.junit.jupiter.api.Test;

import visad.Gridded2DSet;
import visad.Linear2DSet;

/**
 * Characterization tests for {@link CrIS_SDR_LonLatNavigation} with McV's
 * {@link CrIS_SDR_SwathAdapter}. Written for the HYDRA2 merge [3158].
 *
 * <p>CrIS SDR files store geolocation as {@code (scan, FOR, FOV)}: 30 fields
 * of regard per scan, each a 3 x 3 square of 9 fields of view. McV's swath
 * adapter presents each scan as one line of 30 x 9 = 270 pixels, in storage
 * order (all 9 FOVs of FOR 0, then FOR 1, ...), and the navigation reads the
 * geolocation in the same order. HYDRA2's adapter instead presents 3 lines
 * and 90 pixels per scan, and HYDRA2's navigation divides the swath counts by
 * 3 to get back to storage indexes; with McV's adapter that asks for 90 FORs
 * of 30. So the two classes have to change together.
 *
 * <p>The value stored at flattened file index {@code n} is longitude
 * {@code n / 1000} and latitude {@code 10 + n / 1000} degrees.
 */
class CrIS_SDR_LonLatNavigationTest {

    private static final String DATA = "ES_RealLW";
    private static final String LON = "Longitude";
    private static final String LAT = "Latitude";

    private static final int SCANS = 2;
    private static final int FORS = 30;
    private static final int FOVS = 9;
    private static final int CHANNELS = 2;

    /** McV's swath: one line per scan, every FOV of every FOR across. */
    private static final int SWATH_PIXELS = FORS * FOVS;

    private static double lonOfFileIndex(int n) {
        return n / 1000.0;
    }

    private static double latOfFileIndex(int n) {
        return 10.0 + n / 1000.0;
    }

    private static InMemoryReader crisReader() {
        int count = SCANS * FORS * FOVS;
        float[] lons = new float[count];
        float[] lats = new float[count];
        for (int n = 0; n < count; n++) {
            lons[n] = (float) lonOfFileIndex(n);
            lats[n] = (float) latOfFileIndex(n);
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"dim0", "dim1", "dim2", "dim3"},
            new int[] {SCANS, FORS, FOVS, CHANNELS}, new float[count * CHANNELS]);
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
        return new CrIS_SDR_SwathAdapter(reader, table);
    }

    @Test
    void swathAdapterPresentsOneLinePerScan() {
        CrIS_SDR_SwathAdapter adapter = crisAdapter(crisReader());
        assertEquals(SCANS, adapter.getTrackLength());
        assertEquals(SWATH_PIXELS, adapter.getXTrackLength());
    }

    @Test
    void wholeSwathIsReadInStorageOrder() throws Exception {
        InMemoryReader reader = crisReader();
        CrIS_SDR_SwathAdapter adapter = crisAdapter(reader);

        Map<String, double[]> subset = new HashMap<>();
        subset.put("Track", new double[] {0, SCANS - 1, 1});
        subset.put("XTrack", new double[] {0, SWATH_PIXELS - 1, 1});
        Linear2DSet domain = (Linear2DSet) adapter.makeDomain(subset);
        LongitudeLatitudeCoordinateSystem cs = (LongitudeLatitudeCoordinateSystem) domain.getCoordinateSystem();
        Gridded2DSet gset = cs.getTheGridded2DSet();

        InMemoryReader.Read read = reader.readsOf(LON).get(0);
        assertArrayEquals(new int[] {0, 0, 0}, read.start);
        assertArrayEquals(new int[] {SCANS, FORS, FOVS}, read.count);
        assertArrayEquals(new int[] {1, 1, 1}, read.stride);

        assertArrayEquals(new int[] {SWATH_PIXELS, SCANS}, gset.getLengths());
        float[][] samples = gset.getSamples(false);
        for (int n = 0; n < SCANS * SWATH_PIXELS; n++) {
            assertEquals((float) lonOfFileIndex(n), samples[0][n], "sample " + n);
            assertEquals((float) latOfFileIndex(n), samples[1][n], "sample " + n);
        }
    }
}

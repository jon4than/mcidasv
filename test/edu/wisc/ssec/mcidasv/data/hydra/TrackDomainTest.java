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

import visad.FlatField;
import visad.Gridded2DSet;
import visad.Gridded3DSet;
import visad.RealTupleType;
import visad.Set;
import visad.SetType;

/**
 * Characterization tests for {@link TrackDomain} and {@link TrackAdapter}: the ground track of a profiling
 * instrument (CALIPSO, CloudSat), with an altitude when an altitude adapter is given.
 */
class TrackDomainTest {

    private static final int TRACK = 20;

    private static final String LON = "trk_test_Longitude";
    private static final String LAT = "trk_test_Latitude";
    private static final String ALT = "trk_test_Surface_Elevation";

    /** Footprint t is at longitude -100 + 0.5 t, latitude 30 + 0.25 t, and its altitude is 1000 + 10 t meters. */
    private static InMemoryReader trackFile() {
        float[] lons = new float[TRACK];
        float[] lats = new float[TRACK];
        float[] alts = new float[TRACK];
        for (int t = 0; t < TRACK; t++) {
            lons[t] = -100f + 0.5f * t;
            lats[t] = 30f + 0.25f * t;
            alts[t] = 1000f + 10f * t;
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(LON, new String[] {"trk"}, new int[] {TRACK}, lons);
        reader.addArray(LAT, new String[] {"trk"}, new int[] {TRACK}, lats);
        reader.addArray(ALT, new String[] {"trk"}, new int[] {TRACK}, alts);
        return reader;
    }

    /** An ArrayAdapter for one of the track arrays, with its dimension named TrackDim (as the data source does). */
    private static ArrayAdapter trackArray(InMemoryReader reader, String name) {
        HashMap<String, Object> table = ProfileAlongTrack.getEmptyMetadataTable();
        table.put(ProfileAlongTrack.array_name, name);
        table.put(ProfileAlongTrack.trackDim_name, "trk");
        table.put("array_dimension_names", new String[] {"trk"});
        return new ArrayAdapter(reader, table);
    }

    /** Footprints 2, 5, ..., 17: track stride 3. */
    private static Map<String, double[]> everyThirdFootprint() {
        Map<String, double[]> subset = new HashMap<>();
        subset.put("TrackDim", new double[] {2, 17, 3});
        return subset;
    }

    @Test
    void trackWithAltitudeUsesTheAltitudesAsTheAdapterReturnsThem() throws Exception {
        InMemoryReader reader = trackFile();
        TrackDomain domain = new TrackDomain(trackArray(reader, LON), trackArray(reader, LAT),
            trackArray(reader, ALT));

        Set set = domain.makeDomain(everyThirdFootprint());

        // MultiDimensionDataSource converts CALIPSO's kilometers to meters in the altitude adapter's own
        // RangeProcessor, so TrackDomain must not scale them again (Tom Rink's b8dff9121).
        Gridded3DSet track = (Gridded3DSet) set;
        assertEquals(RealTupleType.SpatialEarth3DTuple, ((SetType) track.getType()).getDomain());
        float[][] samples = track.getSamples(false);
        assertEquals(6, samples[0].length);
        for (int k = 0; k < 6; k++) {
            int t = 2 + 3 * k;
            assertEquals(-100f + 0.5f * t, samples[0][k], 1.0e-5f, "longitude of footprint " + t);
            assertEquals(30f + 0.25f * t, samples[1][k], 1.0e-5f, "latitude of footprint " + t);
            assertEquals(1000f + 10f * t, samples[2][k], 1.0e-3f, "altitude of footprint " + t);
        }
    }

    @Test
    void trackWithoutAltitudeIsLongitudeAndLatitude() throws Exception {
        InMemoryReader reader = trackFile();
        TrackDomain domain = new TrackDomain(trackArray(reader, LON), trackArray(reader, LAT));

        Set set = domain.makeDomain(everyThirdFootprint());

        Gridded2DSet track = (Gridded2DSet) set;
        assertEquals(RealTupleType.SpatialEarth2DTuple, ((SetType) track.getType()).getDomain());
        assertEquals(6, track.getLength());
    }

    @Test
    void trackAdapterPutsTheRangeOnTheTrack() throws Exception {
        InMemoryReader reader = trackFile();
        ArrayAdapter altitude = trackArray(reader, ALT);
        TrackAdapter adapter = new TrackAdapter(
            new TrackDomain(trackArray(reader, LON), trackArray(reader, LAT), altitude), altitude);

        FlatField field = adapter.getData(everyThirdFootprint());

        float[] expected = new float[6];
        for (int k = 0; k < 6; k++) {
            expected[k] = 1000f + 10f * (2 + 3 * k);
        }
        assertArrayEquals(expected, field.getFloats(false)[0], 1.0e-3f);
        assertEquals(6, field.getDomainSet().getLength());
    }
}

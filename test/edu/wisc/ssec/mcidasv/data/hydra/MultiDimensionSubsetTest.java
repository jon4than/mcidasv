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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Hashtable;
import java.util.LinkedHashMap;
import java.util.Map;

import org.junit.jupiter.api.Test;

import ucar.unidata.data.DataSelection;
import ucar.unidata.xml.XmlEncoder;

/**
 * Tests for {@link MultiDimensionSubset}, the subset (first, last, stride
 * for each dimension name) that McV's HYDRA data sources keep in their data
 * choices' properties.
 *
 * <p>Written before HYDRA2's version of the class replaced McV's [3158], to
 * record what McV relies on: hashtable lookups with
 * {@link MultiDimensionSubset#key}, the {@code Coords} and {@code Keys}
 * properties that bundles save, and the live arrays that
 * {@code background.py} writes strides into.
 */
class MultiDimensionSubsetTest {

    /** Index of the stride in each dimension's {first, last, stride} array. */
    private static final int STRIDE = 2;

    /** Subset values in the bundle fixtures. */
    private static final double[] XTRACK = {0, 3199, 2};
    private static final double[] TRACK = {0, 767, 4};

    /**
     * McV's data sources store the subset under a new, empty
     * MultiDimensionSubset and read it back with the shared
     * MultiDimensionSubset.key. That works because IDV's DataSelection
     * compares fields, not identity, so the two empty instances are equal.
     */
    @Test
    void emptySubsetFindsValueStoredUnderAnotherEmptySubset() {
        Hashtable<Object, Object> props = new Hashtable<>();
        DataSelection stored = new MultiDimensionSubset(subsetMap());
        props.put(new MultiDimensionSubset(), stored);

        assertSame(stored, props.get(MultiDimensionSubset.key));
    }

    /**
     * Keys and coordinates come out in the order of the map the subset was
     * made from. A HashMap would put XTrack first; the LinkedHashMap here
     * puts Track first, so the test can tell the two apart.
     */
    @Test
    void keysAndCoordsFollowTheOrderOfTheGivenMap() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        assertArrayEquals(new String[] {"Track", "XTrack"}, subset.getKeys());
        double[][] coords = subset.getCoords();
        assertEquals(2, coords.length);
        assertArrayEquals(TRACK, coords[0]);
        assertArrayEquals(XTRACK, coords[1]);
    }

    /**
     * background.py sets the stride with
     * {@code multi_dimension_subset.coords[0][2] = xStride}, which writes into
     * the array that getCoords() returns. That only works if the arrays are
     * the subset's own, not copies.
     */
    @Test
    void writingIntoGetCoordsChangesTheSubset() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        subset.getCoords()[0][STRIDE] = 7;
        subset.getCoords()[1][STRIDE] = 9;

        Map<?, ?> result = subset.getSubset();
        assertEquals(7, ((double[]) result.get("Track"))[STRIDE]);
        assertEquals(9, ((double[]) result.get("XTrack"))[STRIDE]);
    }

    /** getSubset() hands out copies, so changing them leaves the subset alone. */
    @Test
    void changingGetSubsetResultLeavesTheSubsetAlone() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        Map<?, ?> first = subset.getSubset();
        ((double[]) first.get("Track"))[STRIDE] = 99;

        Map<?, ?> second = subset.getSubset();
        assertArrayEquals(TRACK, (double[]) second.get("Track"));
    }

    /**
     * A bundle saved by McV before the HYDRA2 merge restores the same subset.
     * XmlEncoder writes the properties in the order the JVM lists the
     * methods, which can differ between runs, so both orders are checked.
     */
    @Test
    void restoresBundleWithKeysFirst() throws Exception {
        checkRestored(readFixture("MultiDimensionSubset-keys-first.xml"));
    }

    @Test
    void restoresBundleWithCoordsFirst() throws Exception {
        checkRestored(readFixture("MultiDimensionSubset-coords-first.xml"));
    }

    /** Saving and restoring through XmlEncoder, as bundles do, keeps the subset. */
    @Test
    void bundleRoundTripKeepsTheSubset() throws Exception {
        MultiDimensionSubset original = new MultiDimensionSubset(subsetMap());
        XmlEncoder encoder = new XmlEncoder();

        String xml = encoder.toXml(original);
        Object restored = encoder.toObject(xml);

        assertTrue(restored instanceof MultiDimensionSubset, xml);
        MultiDimensionSubset subset = (MultiDimensionSubset) restored;
        Map<?, ?> result = subset.getSubset();
        assertEquals(2, result.size(), xml);
        assertArrayEquals(TRACK, (double[]) result.get("Track"), xml);
        assertArrayEquals(XTRACK, (double[]) result.get("XTrack"), xml);
    }

    @Test
    void cloneHasTheSameSubset() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        MultiDimensionSubset copy = subset.clone();

        Map<?, ?> result = copy.getSubset();
        assertEquals(2, result.size());
        assertArrayEquals(TRACK, (double[]) result.get("Track"));
        assertArrayEquals(XTRACK, (double[]) result.get("XTrack"));
    }

    /**
     * The clone keeps the key order, which background.py relies on when it
     * sets strides through getCoords()[0] and [1]. Track goes first here
     * because a HashMap puts XTrack first, so a clone made through a HashMap
     * would swap them. [3158]
     */
    @Test
    void cloneKeepsTheKeyOrder() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        MultiDimensionSubset copy = subset.clone();

        assertArrayEquals(new String[] {"Track", "XTrack"}, copy.getKeys());
        assertArrayEquals(TRACK, copy.getCoords()[0]);
        assertArrayEquals(XTRACK, copy.getCoords()[1]);
    }

    /** As McV's clone did, the clone can be found in its own properties. [3158] */
    @Test
    void cloneIsInItsOwnPropertiesUnderKey() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        MultiDimensionSubset copy = subset.clone();

        assertSame(copy, copy.getProperty(MultiDimensionSubset.key));
    }

    /** Changing the clone's coordinates leaves the original alone. */
    @Test
    void cloneHasItsOwnArrays() {
        MultiDimensionSubset subset = new MultiDimensionSubset(subsetMap());

        MultiDimensionSubset copy = subset.clone();
        copy.getCoords()[0][2] = 99;

        assertArrayEquals(TRACK, subset.getCoords()[0]);
    }

    /** Track first, then XTrack; the arrays are fresh for each call. */
    private static HashMap<String, double[]> subsetMap() {
        LinkedHashMap<String, double[]> map = new LinkedHashMap<>();
        map.put("Track", TRACK.clone());
        map.put("XTrack", XTRACK.clone());
        return map;
    }

    private static void checkRestored(String xml) throws Exception {
        Object restored = new XmlEncoder().toObject(xml);

        assertTrue(restored instanceof MultiDimensionSubset, xml);
        Map<?, ?> result = ((MultiDimensionSubset) restored).getSubset();
        assertEquals(2, result.size());
        assertArrayEquals(XTRACK, (double[]) result.get("XTrack"));
        assertArrayEquals(TRACK, (double[]) result.get("Track"));
    }

    private static String readFixture(String name) throws IOException {
        try (InputStream in = MultiDimensionSubsetTest.class.getResourceAsStream(name)) {
            assertNotNull(in, "missing test fixture " + name);
            String xml = new String(in.readAllBytes(), StandardCharsets.UTF_8);
            return xml;
        }
    }
}

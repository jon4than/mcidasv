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

import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;

import visad.FlatField;
import visad.FunctionType;
import visad.RealType;

/**
 * Characterization tests for {@link MultiDimensionAdapter}, written before
 * HYDRA2's version of the class replaced McV's [3158]. The base class is
 * abstract, so the reading tests go through {@link SwathAdapter}, the
 * simplest concrete subclass.
 *
 * <p>The data array has dimensions {@code (line, elem)} and pixel
 * {@code (line, elem)} holds {@code 1000 * line + elem}, so a test can tell
 * from a value which pixel was read.
 */
class MultiDimensionAdapterTest {

    private static final String DATA = "mda_test_radiance";
    private static final String LON = "lon";
    private static final String LAT = "lat";

    private static final int LINES = 6;
    private static final int ELEMS = 8;

    /** Value of pixel (line, elem) in the test data. */
    private static float pixelValue(int line, int elem) {
        return 1000 * line + elem;
    }

    /**
     * A reader holding the data array (as float or short) and full-resolution
     * geolocation, all {@code LINES x ELEMS}, flattened row-major.
     */
    private static InMemoryReader reader(boolean shortData) {
        return reader(shortData ? short.class : float.class);
    }

    /**
     * A reader as {@link #reader(boolean)}, with the data array as float,
     * short or int.
     */
    private static InMemoryReader reader(Class<?> dataType) {
        int pixels = LINES * ELEMS;
        float[] floats = new float[pixels];
        short[] shorts = new short[pixels];
        float[] lons = new float[pixels];
        float[] lats = new float[pixels];
        int[] ints = new int[pixels];
        for (int line = 0; line < LINES; line++) {
            for (int elem = 0; elem < ELEMS; elem++) {
                int k = line * ELEMS + elem;
                floats[k] = pixelValue(line, elem);
                shorts[k] = (short) pixelValue(line, elem);
                ints[k] = (int) pixelValue(line, elem);
                lons[k] = (float) (-100.0 + 0.01 * elem);
                lats[k] = (float) (30.0 + 0.01 * line);
            }
        }
        Object values;
        if (dataType == short.class) {
            values = shorts;
        } else if (dataType == int.class) {
            values = ints;
        } else {
            values = floats;
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"line", "elem"}, new int[] {LINES, ELEMS}, values);
        reader.addArray(LON, new String[] {"line", "elem"}, new int[] {LINES, ELEMS}, lons);
        reader.addArray(LAT, new String[] {"line", "elem"}, new int[] {LINES, ELEMS}, lats);
        return reader;
    }

    private static HashMap<String, Object> metadata() {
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

    /** The values of the pixels at lines {1, 3} and elems {0, 3, 6}, elem fastest. */
    private static float[] expectedStridedValues() {
        float[] expected = {
            pixelValue(1, 0), pixelValue(1, 3), pixelValue(1, 6),
            pixelValue(3, 0), pixelValue(3, 3), pixelValue(3, 6),
        };
        return expected;
    }

    @Test
    void getDataReadsTheSubsetAtItsStride() throws Exception {
        InMemoryReader reader = reader(false);
        SwathAdapter adapter = new SwathAdapter(reader, metadata());

        // lines 1 and 3; elems 0, 3 and 6
        FlatField field = adapter.getData(subset(new double[] {1, 3, 2}, new double[] {0, 6, 3}));

        List<InMemoryReader.Read> reads = reader.readsOf(DATA);
        assertEquals(1, reads.size());
        assertArrayEquals(new int[] {1, 0}, reads.get(0).start);
        assertArrayEquals(new int[] {2, 3}, reads.get(0).count);
        assertArrayEquals(new int[] {2, 3}, reads.get(0).stride);

        assertArrayEquals(expectedStridedValues(), field.getFloats(false)[0]);
    }

    /** Without scale attributes the range processor has nothing to apply: shorts become floats unchanged. */
    @Test
    void unscaledShortDataIsReturnedAsFloats() throws Exception {
        SwathAdapter adapter = new SwathAdapter(reader(true), metadata());

        FlatField field = adapter.getData(subset(new double[] {1, 3, 2}, new double[] {0, 6, 3}));

        assertArrayEquals(expectedStridedValues(), field.getFloats(false)[0]);
    }

    /** Int data comes back as floats (McV's {@code makeFlatField} returned null for it). */
    @Test
    void intDataIsReturnedAsFloats() throws Exception {
        SwathAdapter adapter = new SwathAdapter(reader(int.class), metadata());

        FlatField field = adapter.getData(subset(new double[] {1, 3, 2}, new double[] {0, 6, 3}));

        assertArrayEquals(expectedStridedValues(), field.getFloats(false)[0]);
    }

    @Test
    void rangeIsNamedAfterTheArrayByDefault() throws Exception {
        SwathAdapter adapter = new SwathAdapter(reader(false), metadata());

        FlatField field = adapter.getData(subset(new double[] {0, 1, 1}, new double[] {0, 1, 1}));

        RealType range = (RealType) ((FunctionType) field.getType()).getRange();
        assertEquals(DATA, range.getName());
    }

    @Test
    void rangeNameMetadataRenamesTheRange() throws Exception {
        HashMap<String, Object> metadata = metadata();
        metadata.put("range_name", "mda_test_Renamed");
        SwathAdapter adapter = new SwathAdapter(reader(false), metadata);

        FlatField field = adapter.getData(subset(new double[] {0, 1, 1}, new double[] {0, 1, 1}));

        RealType range = (RealType) ((FunctionType) field.getType()).getRange();
        assertEquals("mda_test_Renamed", range.getName());
    }

    /** McV's subclasses of {@link MultiDimensionAdapter}, directly or through another adapter. */
    private static final Class<?>[] ADAPTER_SUBCLASSES = {
        AIRS_L1B_Spectrum.class,
        ArrayAdapter.class,
        AtmSoundingAdapter.class,
        Calipso2D.class,
        CloudSat2D.class,
        CrIS_NASA_Spectrum.class,
        CrIS_SDR_MultiSpectralData.class,
        CrIS_SDR_Spectrum.class,
        CrIS_SDR_SwathAdapter.class,
        CrIS_SwathSoundingData.class,
        GeoSfcAdapter.class,
        GOESGridAdapter.class,
        HSRL2D.class,
        IASI_AAPP_MultiSpectralData.class,
        IASI_L1C_AAPP_Spectrum.class,
        IASI_L1C_AAPP_SwathAdapter.class,
        IASI_L1C_NCDF_Spectrum.class,
        IASI_L1C_Spectrum.class,
        IASI_L1C_SwathAdapter.class,
        MultiSpectralAggr.class,
        MultiSpectralData.class,
        PACE_Spectrum.class,
        ProfileAlongTrack.class,
        ProfileAlongTrack3D.class,
        SpectrumAdapter.class,
        SwathAdapter.class,
        SwathSoundingData.class,
        TrackAdapter.class,
        TrackDomain.class,
    };

    /**
     * A subclass method with the name and number of parameters of an
     * inherited method, but other parameter types, is an overload that calls
     * through the base type never reach: {@code getData(Map)} next to a base
     * {@code getData(Object)} compiles, and the subclass's reading code is
     * silently skipped. Changing the subset signatures to HYDRA2's
     * {@code Object}/{@code HashMap} ones must convert every such override.
     */
    @Test
    void subclassMethodsMatchTheInheritedMethodsTheyShadow() {
        List<String> problems = new ArrayList<>();
        for (Class<?> subclass : ADAPTER_SUBCLASSES) {
            problems.addAll(shadowingProblems(MultiDimensionAdapter.class, subclass));
        }
        problems.removeAll(INTENDED_OVERLOADS);
        assertEquals(List.of(), problems);
    }

    /**
     * Overloads that are meant to sit next to the inherited method, as
     * {@link #shadowingProblems} describes them. HYDRA2's
     * {@code MultiSpectralAggr.getImage(int channelIndex, HashMap)} selects
     * by aggregated channel index, next to the inherited
     * {@code getImage(float wavenumber, HashMap)}.
     */
    private static final List<String> INTENDED_OVERLOADS = List.of(
        "MultiSpectralAggr.getImage[int, class java.util.HashMap]"
    );

    /**
     * The methods of {@code subclass} that shadow an inherited method without
     * overriding it (see {@link #subclassMethodsMatchTheInheritedMethodsTheyShadow}),
     * looking at superclasses up to {@code root}. Also used for
     * {@link RangeProcessor}'s subclasses.
     */
    static List<String> shadowingProblems(Class<?> root, Class<?> subclass) {
        assertTrue(root.isAssignableFrom(subclass), subclass.getName());
        List<String> problems = new ArrayList<>();
        for (Method method : subclass.getDeclaredMethods()) {
            if (method.isSynthetic() || Modifier.isPrivate(method.getModifiers())
                || Modifier.isStatic(method.getModifiers())) {
                continue;
            }
            String problem = shadowingProblem(root, subclass, method);
            if (problem != null) {
                problems.add(problem);
            }
        }
        return problems;
    }

    /**
     * Describes {@code method} if a superclass (up to {@code root}) has a
     * method of the same name and parameter count but none with exactly its
     * parameter types; otherwise returns {@code null}.
     */
    private static String shadowingProblem(Class<?> root, Class<?> subclass, Method method) {
        boolean sameNameAndCount = false;
        boolean exactMatch = false;
        Class<?> ancestor = subclass.getSuperclass();
        while (ancestor != null && root.isAssignableFrom(ancestor)) {
            for (Method inherited : ancestor.getDeclaredMethods()) {
                if (Modifier.isPrivate(inherited.getModifiers()) || Modifier.isStatic(inherited.getModifiers())) {
                    continue;
                }
                if (!inherited.getName().equals(method.getName())
                    || inherited.getParameterCount() != method.getParameterCount()) {
                    continue;
                }
                sameNameAndCount = true;
                if (Arrays.equals(inherited.getParameterTypes(), method.getParameterTypes())) {
                    exactMatch = true;
                }
            }
            ancestor = ancestor.getSuperclass();
        }
        String problem = null;
        if (sameNameAndCount && !exactMatch) {
            problem = subclass.getSimpleName() + "." + method.getName()
                + Arrays.toString(method.getParameterTypes());
        }
        return problem;
    }
}

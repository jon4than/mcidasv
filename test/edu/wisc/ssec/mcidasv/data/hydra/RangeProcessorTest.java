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
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.lang.reflect.Array;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

import org.junit.jupiter.api.Test;

/**
 * Characterization tests for {@link RangeProcessor}, written before HYDRA2's
 * version of the class was merged [3158].
 *
 * <p>Each test puts one array, {@code v}, with dimensions {@code (line, elem)}
 * and one line, into an {@link InMemoryReader}, gives it attributes, and runs
 * values through the processor that {@link RangeProcessor#createRangeProcessor}
 * makes for metadata naming those attributes, as the adapters do.
 *
 * <p>Metadata maps are declared as {@code HashMap}, so the tests compile with
 * McV's {@code Map} signatures and HYDRA2's {@code HashMap} ones.
 */
class RangeProcessorTest {

    private static final String ARRAY = "v";

    /** Tolerance for values computed in float. */
    private static final float TOLERANCE = 1e-4f;

    /** A reader holding {@code values} (a short[], byte[], int[], float[] or double[]) as {@code v}. */
    private static InMemoryReader reader(Object values) {
        InMemoryReader reader = new InMemoryReader();
        int length = Array.getLength(values);
        reader.addArray(ARRAY, new String[] {"line", "elem"}, new int[] {1, length}, values);
        return reader;
    }

    /** Metadata naming the attributes as the McV data sources do. */
    private static HashMap<String, Object> metadata() {
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put("array_name", ARRAY);
        metadata.put("scale_name", "scale_factor");
        metadata.put("offset_name", "add_offset");
        metadata.put("fill_value_name", "_FillValue");
        return metadata;
    }

    private static void scaleAndOffset(InMemoryReader reader, float scale, float offset) {
        reader.addAttribute(ARRAY, "scale_factor", HDFArray.make(new float[] {scale}));
        reader.addAttribute(ARRAY, "add_offset", HDFArray.make(new float[] {offset}));
    }

    private static RangeProcessor processor(InMemoryReader reader, HashMap<String, Object> metadata) throws Exception {
        RangeProcessor processor = RangeProcessor.createRangeProcessor(reader, metadata);
        assertNotNull(processor, "no range processor for " + metadata);
        return processor;
    }

    // ---------------------------------------------------------------------
    // Scale and offset
    // ---------------------------------------------------------------------

    /** Without {@code unpack}: {@code value = scale * (count - offset)}. */
    @Test
    void shortDataIsScaledAfterSubtractingTheOffset() throws Exception {
        InMemoryReader reader = reader(new short[] {1, 2});
        scaleAndOffset(reader, 2f, 10f);

        float[] values = processor(reader, metadata()).processRange(new short[] {1, 2}, null);

        assertArrayEquals(new float[] {-18f, -16f}, values);
    }

    /** With {@code unpack}: {@code value = scale * count + offset}, the CF rule. */
    @Test
    void unpackScalesThenAddsTheOffset() throws Exception {
        InMemoryReader reader = reader(new short[] {1, 2});
        scaleAndOffset(reader, 2f, 10f);
        HashMap<String, Object> metadata = metadata();
        metadata.put("unpack", "true");

        float[] values = processor(reader, metadata).processRange(new short[] {1, 2}, null);

        assertArrayEquals(new float[] {12f, 14f}, values);
    }

    @Test
    void byteDataIsScaledAsShortDataIs() throws Exception {
        InMemoryReader reader = reader(new byte[] {1, 2});
        scaleAndOffset(reader, 2f, 10f);
        HashMap<String, Object> metadata = metadata();
        metadata.put("unpack", "true");

        float[] values = processor(reader, metadata).processRange(new byte[] {1, 2}, null);

        assertArrayEquals(new float[] {12f, 14f}, values);
    }

    /** Float data only gets fill and valid range checks, whatever its scale attributes say. */
    @Test
    void floatDataIsNotScaled() throws Exception {
        InMemoryReader reader = reader(new float[] {1f, 2f});
        scaleAndOffset(reader, 2f, 10f);

        float[] values = processor(reader, metadata()).processRange(new float[] {1f, 2f}, null);

        assertArrayEquals(new float[] {1f, 2f}, values);
    }

    // ---------------------------------------------------------------------
    // Fill values and valid range
    // ---------------------------------------------------------------------

    @Test
    void shortFillValueBecomesNaN() throws Exception {
        InMemoryReader reader = reader(new short[] {-1, 5});
        scaleAndOffset(reader, 2f, 0f);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new short[] {-1}));

        float[] values = processor(reader, metadata()).processRange(new short[] {-1, 5}, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(10f, values[1]);
    }

    @Test
    void floatAndDoubleFillValueAndValidRangeBecomeNaN() throws Exception {
        InMemoryReader reader = reader(new float[] {-999f, 50f, 150f});
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new float[] {-999f}));
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new float[] {0f, 100f}));
        RangeProcessor processor = processor(reader, metadata());

        float[] floats = processor.processRange(new float[] {-999f, 50f, 150f}, null);
        double[] doubles = processor.processRange(new double[] {-999.0, 50.0, 150.0}, null);

        assertTrue(Float.isNaN(floats[0]));
        assertEquals(50f, floats[1]);
        assertTrue(Float.isNaN(floats[2]));
        assertTrue(Double.isNaN(doubles[0]));
        assertEquals(50.0, doubles[1]);
        assertTrue(Double.isNaN(doubles[2]));
    }

    /** By default the valid range is in counts, checked before scaling. */
    @Test
    void validRangeIsCheckedBeforeScaling() throws Exception {
        InMemoryReader reader = reader(new short[] {100, 150});
        scaleAndOffset(reader, 0.5f, 0f);
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new short[] {0, 100}));

        float[] values = processor(reader, metadata()).processRange(new short[] {100, 150}, null);

        assertEquals(50f, values[0]);
        assertTrue(Float.isNaN(values[1]));
    }

    /** {@code SuomiNPPDataSource} sets {@code range_check_after_scaling}: the range is in scaled units. */
    @Test
    void rangeCheckAfterScalingUsesScaledUnits() throws Exception {
        InMemoryReader reader = reader(new short[] {100, 150});
        scaleAndOffset(reader, 0.5f, 0f);
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new float[] {0f, 60f}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("range_check_after_scaling", "true");

        float[] values = processor(reader, metadata).processRange(new short[] {100, 150}, null);

        assertEquals(50f, values[0]);
        assertTrue(Float.isNaN(values[1]));
    }

    @Test
    void validMinAndMaxAreUsedWithoutValidRange() throws Exception {
        InMemoryReader reader = reader(new short[] {-5, 5, 50});
        reader.addAttribute(ARRAY, "valid_min", HDFArray.make(new short[] {0}));
        reader.addAttribute(ARRAY, "valid_max", HDFArray.make(new short[] {10}));

        float[] values = processor(reader, metadata()).processRange(new short[] {-5, 5, 50}, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(5f, values[1]);
        assertTrue(Float.isNaN(values[2]));
    }

    /** Unsigned shorts: counts and short attributes are both taken as 0 to 65535. */
    @Test
    void unsignedShortDataAndAttributesAreUnsigned() throws Exception {
        short[] counts = {(short) 65000, (short) 40000};
        InMemoryReader reader = reader(counts);
        scaleAndOffset(reader, 1f, 0f);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new short[] {(short) 65000}));
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new short[] {0, (short) 60000}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unsigned", "true");
        metadata.put("unpack", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(40000f, values[1]);
    }

    /**
     * {@code SuomiNPPDataSource} gives VIIRS variables a float
     * {@code _FillValue} list that can hold NaN. NaN matches nothing, so
     * count 0 of unsigned data stays a value ({@code (short) NaN} is 0, so
     * converting NaN as an unsigned short made count 0 fill).
     */
    @Test
    void nanFillValueOfUnsignedDataMatchesNothing() throws Exception {
        short[] counts = {0, (short) 65535};
        InMemoryReader reader = reader(counts);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new float[] {65535f, Float.NaN}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unsigned", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertEquals(0f, values[0]);
        assertTrue(Float.isNaN(values[1]));
    }

    /**
     * Unsigned bytes with byte attributes, as a netCDF-4 {@code ubyte}
     * variable has: fill 250 is stored as the byte -6. McV took it as
     * signed, then put it through the unsigned short conversion, so it
     * became 65530 and never matched.
     */
    @Test
    void unsignedByteFillValueBecomesNaN() throws Exception {
        byte[] counts = {(byte) 250, (byte) 200};
        InMemoryReader reader = reader(counts);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new byte[] {(byte) 250}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unsigned", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(200f, values[1]);
    }

    /**
     * With the check after scaling (every {@code SuomiNPPDataSource} product),
     * a byte {@code valid_range} of 0, 254 is stored as 0, -2. McV took it as
     * signed and swapped it to -2, 0, which turned every count above 0 into NaN.
     */
    @Test
    void unsignedByteValidRangeIsCheckedAfterScaling() throws Exception {
        byte[] counts = {(byte) 200, (byte) 255};
        InMemoryReader reader = reader(counts);
        scaleAndOffset(reader, 1f, 0f);
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new byte[] {0, (byte) 254}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unsigned", "true");
        metadata.put("unpack", "true");
        metadata.put("range_check_after_scaling", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertEquals(200f, values[0]);
        assertTrue(Float.isNaN(values[1]));
    }

    // ---------------------------------------------------------------------
    // Text attributes
    // ---------------------------------------------------------------------

    /** Some files store {@code valid_range} as text, for example {@code "0, 254"}. */
    @Test
    void textValidRangeWithTwoNumbersIsParsed() throws Exception {
        InMemoryReader reader = reader(new float[] {50f, 300f});
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new String[] {"0, 254"}));

        float[] values = processor(reader, metadata()).processRange(new float[] {50f, 300f}, null);

        assertEquals(50f, values[0]);
        assertTrue(Float.isNaN(values[1]));
    }

    /**
     * CALIPSO files have text {@code valid_range} attributes that aren't
     * numbers, such as {@code "-90.0 ... 90.0"} and {@code "multiple points"}.
     * There is then no valid range, rather than no processor.
     */
    @Test
    void textValidRangeThatIsNotNumbersIsIgnored() throws Exception {
        InMemoryReader reader = reader(new float[] {-999f, 300f});
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new float[] {-999f}));
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new String[] {"-90.0 ... 90.0"}));

        float[] values = processor(reader, metadata()).processRange(new float[] {-999f, 300f}, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(300f, values[1]);
    }

    // ---------------------------------------------------------------------
    // Several channels
    // ---------------------------------------------------------------------

    /**
     * A variable with one scale value for all its channels, with
     * {@code multiScaleDimensionIndex} set as for MODIS L1B, read from
     * channel 2 (McV indexed the scale by the channel and ran off its end).
     */
    @Test
    void oneScaleValueAppliesToEveryChannel() throws Exception {
        InMemoryReader reader = reader(new short[] {3});
        scaleAndOffset(reader, 2f, 0f);
        HashMap<String, Object> metadata = metadata();
        metadata.put("multiScaleDimensionIndex", "0");
        metadata.put("unpack", "true");
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {2, 2, 1});

        float[] values = processor(reader, metadata).processRange(new short[] {3}, subset);

        assertEquals(6f, values[0]);
    }

    /**
     * The same for unsigned shorts (McV's path for aggregated VIIRS and ATMS
     * data; {@code SuomiNPPDataSource} gives one scale per variable, and an
     * ATMS channel past the first is read with its channel index) and bytes.
     */
    @Test
    void oneScaleValueAppliesToEveryChannelOfUnsignedShortsAndBytes() throws Exception {
        InMemoryReader reader = reader(new short[] {3});
        scaleAndOffset(reader, 2f, 0f);
        HashMap<String, Object> metadata = metadata();
        metadata.put("multiScaleDimensionIndex", "0");
        metadata.put("unpack", "true");
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {5, 5, 1});
        RangeProcessor processor = processor(reader, metadata);

        float[] ushorts = processor.processRangeUshorts(new int[] {40000}, subset);
        float[] bytes = processor.processRange(new byte[] {3}, subset);

        assertEquals(80000f, ushorts[0]);
        assertEquals(6f, bytes[0]);
    }

    // ---------------------------------------------------------------------
    // The factory
    // ---------------------------------------------------------------------

    @Test
    void factoryMakesAPlainRangeProcessorWhenTheMetadataNamesAScale() throws Exception {
        RangeProcessor processor = processor(reader(new short[] {1}), metadata());

        assertSame(RangeProcessor.class, processor.getClass());
    }

    /**
     * Without {@code scale_name} in the metadata the array's
     * {@code _FillValue} and {@code valid_range} still apply (McV made no
     * processor, so they were ignored), but a {@code scale_factor} doesn't:
     * whether it means {@code scale * (count - offset)} or
     * {@code count * scale + offset} depends on the product, so tables that
     * want scaling name it. HYDRA2 scales by convention.
     */
    @Test
    void factoryWithoutScaleNameAppliesTheFillValueButNotTheScale() throws Exception {
        InMemoryReader reader = reader(new short[] {-1, 5, 200});
        scaleAndOffset(reader, 2f, 0f);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new short[] {-1}));
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new short[] {0, 100}));
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put("array_name", ARRAY);

        float[] values = processor(reader, metadata).processRange(new short[] {-1, 5, 200}, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(5f, values[1]);
        assertTrue(Float.isNaN(values[2]));
    }

    @Test
    void factoryMakesTheIASIProcessorForIASINativeData() throws Exception {
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put("array_name", ARRAY);
        metadata.put("product_name", "IASI_L1C_xxx");

        RangeProcessor processor = processor(reader(new short[] {1}), metadata);

        assertSame(IASI_RangeProcessor.class, processor.getClass());
    }

    /** {@code MultiDimensionDataSource} names CloudSat radar reflectivity's product {@code 2B-GEOPROF}. */
    @Test
    void factoryMakesTheCloudSatProcessorFor2BGEOPROF() throws Exception {
        RangeProcessor processor = processor(cloudSatReader(), cloudSatMetadata());

        assertSame(CloudSat_2B_GEOPROF_RangeProcessor.class, processor.getClass());
    }

    /**
     * CloudSat reflectivity: {@code value = count / factor + offset}; fill is
     * NaN, and counts outside the valid range become -40 dBZ, not NaN.
     */
    @Test
    void cloudSatProcessorDividesByTheFactorAndSetsOutOfRangeToMinus40() throws Exception {
        RangeProcessor processor = processor(cloudSatReader(), cloudSatMetadata());

        float[] values = processor.processRange(new short[] {-8888, 6000, 1500}, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(-40f, values[1]);
        assertEquals(15f, values[2], TOLERANCE);
    }

    /**
     * CloudSat files from release E05 on have no {@code factor} attribute:
     * the processor then uses 100.
     */
    @Test
    void cloudSatProcessorDefaultsTheFactorTo100() throws Exception {
        InMemoryReader reader = reader(new short[] {1500});
        reader.addAttribute(ARRAY, "missing", HDFArray.make(new short[] {-8888}));

        RangeProcessor processor = processor(reader, cloudSatMetadata());

        assertEquals(15f, processor.processRange(new short[] {1500}, null)[0], TOLERANCE);
    }

    private static InMemoryReader cloudSatReader() {
        InMemoryReader reader = reader(new short[] {-8888, 6000, 1500});
        reader.addAttribute(ARRAY, "factor", HDFArray.make(new float[] {100f}));
        reader.addAttribute(ARRAY, "missing", HDFArray.make(new short[] {-8888}));
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new short[] {-4000, 5000}));
        return reader;
    }

    /** As {@code MultiDimensionDataSource} sets it up for 2B-GEOPROF. */
    private static HashMap<String, Object> cloudSatMetadata() {
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put("array_name", ARRAY);
        metadata.put("scale_name", "factor");
        metadata.put("fill_value_name", "missing");
        metadata.put("product_name", "2B-GEOPROF");
        return metadata;
    }

    /** HYDRA2's data sources name CloudSat reflectivity's product {@code GEOPROF}. */
    @Test
    void factoryMakesTheCloudSatProcessorForGEOPROF() throws Exception {
        HashMap<String, Object> metadata = cloudSatMetadata();
        metadata.put("product_name", "GEOPROF");

        RangeProcessor processor = processor(cloudSatReader(), metadata);

        assertSame(CloudSat_2B_GEOPROF_RangeProcessor.class, processor.getClass());
    }

    // ---------------------------------------------------------------------
    // From HYDRA2
    // ---------------------------------------------------------------------

    @Test
    void intDataIsScaledAndItsFillValueBecomesNaN() throws Exception {
        int[] counts = {-1, 7};
        InMemoryReader reader = reader(counts);
        scaleAndOffset(reader, 2f, 1f);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new int[] {-1}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unpack", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(15f, values[1]);
    }

    /** With the range check after scaling, a fill value given in scaled units is also NaN. */
    @Test
    void fillValueIsAlsoComparedAfterScalingWhenTheRangeCheckIs() throws Exception {
        short[] counts = {-1998, 10};
        InMemoryReader reader = reader(counts);
        scaleAndOffset(reader, 0.5f, 0f);
        reader.addAttribute(ARRAY, "_FillValue", HDFArray.make(new float[] {-999f}));
        HashMap<String, Object> metadata = metadata();
        metadata.put("unpack", "true");
        metadata.put("range_check_after_scaling", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertTrue(Float.isNaN(values[0]));
        assertEquals(5f, values[1]);
    }

    /** A {@code valid_range} whose ends are equal says nothing, so it is ignored. */
    @Test
    void validRangeWithEqualEndsIsIgnored() throws Exception {
        short[] counts = {0, 50};
        InMemoryReader reader = reader(counts);
        reader.addAttribute(ARRAY, "valid_range", HDFArray.make(new short[] {0, 0}));

        float[] values = processor(reader, metadata()).processRange(counts, null);

        assertArrayEquals(new float[] {0f, 50f}, values);
    }

    /** {@code divideByScale}: the attribute is the reciprocal of the scale. */
    @Test
    void divideByScaleUsesTheReciprocalOfTheScaleAttribute() throws Exception {
        short[] counts = {10};
        InMemoryReader reader = reader(counts);
        scaleAndOffset(reader, 4f, 0f);
        HashMap<String, Object> metadata = metadata();
        metadata.put("unpack", "true");
        metadata.put("divideByScale", "true");

        float[] values = processor(reader, metadata).processRange(counts, null);

        assertEquals(2.5f, values[0], TOLERANCE);
    }

    // ---------------------------------------------------------------------
    // Subclasses
    // ---------------------------------------------------------------------

    /** The named subclasses of {@link RangeProcessor} in McV's package. */
    private static final Class<?>[] RANGE_PROCESSOR_SUBCLASSES = {
        AggregationRangeProcessor.class,
        AMSA_L1_NCDF_RangeProcessor.class,
        AMSA_xxx_L1_RangeProcessor.class,
        AMSUA_L1C_AAPP_RangeProcessor.class,
        AVHR_ncdf_L1_RangeProcessor.class,
        AVHR_xxx_L1_RangeProcessor.class,
        CloudSat_2B_GEOPROF_RangeProcessor.class,
        CrIS_RangeProcessor.class,
        HIRS_L1_NCDF_RangeProcessor.class,
        HIRS_L1C_RangeProcessor.class,
        HIRS_xxx_L1_RangeProcessor.class,
        IASI_L1C_AAPP_PreProcessor.class,
        IASI_L1C_AAPP_RangeProcessor.class,
        IASI_NCDF_RangeProcessor.class,
        IASI_RangeProcessor.class,
        MERSI_L1B_Emis_RangeProcessor.class,
        MERSI_L1B_Refl_RangeProcessor.class,
        MHS_L1_NCDF_RangeProcessor.class,
        MHS_L1C_AAPP_RangeProcessor.class,
        MHS_xxx_L1_RangeProcessor.class,
        MODIS_CloudMask.class,
        RadianceToBTbyLUT.class,
        ReflSolzenCorr.class,
    };

    /**
     * As {@code MultiDimensionAdapterTest.subclassMethodsMatchTheInheritedMethodsTheyShadow}:
     * a {@code processRange(short[], Map)} next to a base
     * {@code processRange(short[], HashMap)} is an overload the adapters
     * never call. Includes the anonymous subclasses in
     * {@code MultiDimensionDataSource} (one keeps CloudSat's -9999 from
     * becoming NaN).
     */
    @Test
    void subclassMethodsMatchTheInheritedMethodsTheyShadow() {
        List<Class<?>> subclasses = new ArrayList<>(List.of(RANGE_PROCESSOR_SUBCLASSES));
        List<Class<?>> anonymous = anonymousRangeProcessors(MultiDimensionDataSource.class);
        assertFalse(anonymous.isEmpty(), "no anonymous RangeProcessor found in MultiDimensionDataSource");
        subclasses.addAll(anonymous);

        List<String> problems = new ArrayList<>();
        for (Class<?> subclass : subclasses) {
            problems.addAll(MultiDimensionAdapterTest.shadowingProblems(RangeProcessor.class, subclass));
        }
        assertEquals(List.of(), problems);
    }

    /**
     * The anonymous classes of {@code outer} ({@code Outer$1}, {@code Outer$2},
     * ...; javac numbers them from 1 without gaps) that extend {@link RangeProcessor}.
     */
    private static List<Class<?>> anonymousRangeProcessors(Class<?> outer) {
        List<Class<?>> result = new ArrayList<>();
        ClassLoader loader = outer.getClassLoader();
        for (int n = 1; ; n++) {
            Class<?> candidate;
            try {
                candidate = Class.forName(outer.getName() + "$" + n, false, loader);
            } catch (ClassNotFoundException e) {
                break;
            }
            if (RangeProcessor.class.isAssignableFrom(candidate)) {
                result.add(candidate);
            }
        }
        return result;
    }
}

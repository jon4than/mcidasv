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
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import edu.wisc.ssec.mcidasv.data.QualityFlag;

import ucar.ma2.ArrayDouble;
import ucar.ma2.ArrayFloat;
import ucar.ma2.ArrayInt;
import ucar.ma2.ArrayShort;
import ucar.ma2.DataType;
import ucar.nc2.Attribute;
import ucar.nc2.write.NetcdfFormatWriter;

/**
 * Characterization tests for {@link GranuleAggregation}, written before
 * HYDRA2's version of the class was merged [3158].
 *
 * <p>Each test writes a few netCDF-3 granules into a temporary directory and
 * reads them through one aggregation, as {@code SuomiNPPDataSource} does with
 * VIIRS granules. Every granule has the in-track dimension {@code Track}
 * (its length varies by test) and the cross-track dimension {@code XTrack}
 * ({@value #X} elements), and these variables:
 * <ul>
 *   <li>{@code data(Track, XTrack)}, float, value {@code 100 * row + col},
 *       where row counts lines from the start of the first granule, before any
 *       fill scans are cut; so every value says which line and element it came
 *       from;</li>
 *   <li>{@code Latitude(Track, XTrack)}, float, 45 except on the lines a test
 *       marks as fill scans, where it is -999 (the aggregation cuts lines whose
 *       first latitude is below -90 from VIIRS granules);</li>
 *   <li>{@code marked(Track, XTrack)}, float, -1001 everywhere, with a
 *       {@code _FillValue} of -1000 minus the granule number, so the value is
 *       fill in granule 1 only;</li>
 *   <li>{@code profile(Level, XTrack)}, in the product list but not on the
 *       swath dimensions;</li>
 *   <li>{@code lonInt(Track, XTrack)}, int, {@value #INT_BASE} plus the
 *       {@code data} value: too large for a float to hold exactly, like
 *       scaled-integer geolocation (EUMETSAT IASI netCDF);</li>
 *   <li>{@code height(Track, XTrack)}, double, the {@code data} value plus
 *       {@value #DOUBLE_FRACTION}, which a float can't hold either;</li>
 *   <li>{@code counts(Track, XTrack)}, short, the {@code data} value;</li>
 *   <li>{@code unlisted(Track, XTrack)}, not in the product list.</li>
 * </ul>
 */
class GranuleAggregationTest {

    /** Cross-track length of every granule. */
    private static final int X = 5;

    private static final float GOOD_LATITUDE = 45.0f;
    private static final float FILL_LATITUDE = -999.0f;

    /** Value of every {@code marked} element; it is the fill value of granule 1 only. */
    private static final float MARKED_VALUE = -1001.0f;

    /** Added to the {@code data} value to make {@code lonInt}. */
    private static final int INT_BASE = 100_000_001;

    /** Added to the {@code data} value to make {@code height}. */
    private static final double DOUBLE_FRACTION = 0.123456789;

    private static final Set<String> PRODUCTS =
        new HashSet<>(Arrays.asList("data", "Latitude", "marked", "profile", "lonInt", "height", "counts"));

    /** No lines are fill scans. */
    private static final int[][] NO_FILL = null;

    @TempDir
    Path dir;

    private GranuleAggregation aggregation;

    @AfterEach
    void close() throws Exception {
        if (aggregation != null) {
            aggregation.close();
        }
    }

    // ---------------------------------------------------------------------
    // Shape and filtering
    // ---------------------------------------------------------------------

    @Test
    void aggregatedLengthIsTheSumOfTheGranuleLengths() throws Exception {
        aggregation = aggregate(new int[] {7, 5, 9}, NO_FILL, false);

        assertArrayEquals(new int[] {21, X}, aggregation.getDimensionLengths("data"));
        assertArrayEquals(new String[] {"Track", "XTrack"}, aggregation.getDimensionNames("data"));
        assertEquals(DataType.FLOAT, aggregation.getArrayType("data"));
    }

    @Test
    void variablesNotInTheProductListAreLeftOut() throws Exception {
        aggregation = aggregate(new int[] {5, 5}, NO_FILL, false);

        assertTrue(aggregation.hasArray("data"));
        assertFalse(aggregation.hasArray("unlisted"));
    }

    @Test
    void variablesNotOnTheSwathDimensionsGetNoDimensionNames() throws Exception {
        aggregation = aggregate(new int[] {5, 5}, NO_FILL, false);

        assertNull(aggregation.getDimensionNames("profile"));
    }

    // ---------------------------------------------------------------------
    // In-track subsets across granule boundaries
    // ---------------------------------------------------------------------

    @Test
    void readsFromLineZeroOrWithStrideOneMatchTheGranules() throws Exception {
        for (int[] lengths : new int[][] {{5, 5, 5}, {7, 5, 9}}) {
            aggregation = aggregate(lengths, NO_FILL, false);
            List<String> wrong = readEverySubset(aggregation, allLines(lengths), 1, min(lengths), SubsetKind.FROM_LINE_ZERO_OR_STRIDE_ONE);
            aggregation.close();
            aggregation = null;
            assertNoWrongReads(lengths, wrong);
        }
    }

    @Test
    void stridedReadsFromInsideTheSwathMatchTheGranules() throws Exception {
        for (int[] lengths : new int[][] {{5, 5, 5}, {7, 5, 9}}) {
            aggregation = aggregate(lengths, NO_FILL, false);
            List<String> wrong = readEverySubset(aggregation, allLines(lengths), 1, min(lengths), SubsetKind.STRIDED_FROM_INSIDE);
            aggregation.close();
            aggregation = null;
            assertNoWrongReads(lengths, wrong);
        }
    }

    @Test
    void stridesLongerThanAGranuleMatchTheGranules() throws Exception {
        int[] lengths = {5, 5, 5};
        aggregation = aggregate(lengths, NO_FILL, false);
        List<String> wrong = readEverySubset(aggregation, allLines(lengths), min(lengths) + 1, sum(lengths), SubsetKind.ANY);
        assertNoWrongReads(lengths, wrong);
    }

    // ---------------------------------------------------------------------
    // VIIRS fill scans
    // ---------------------------------------------------------------------

    @Test
    void fillScansAreCutFromVIIRSGranules() throws Exception {
        // granule 0 has fill on its lines 2 and 3
        int[] lengths = {6, 6};
        int[][] fill = {{2, 3}, {}};
        aggregation = aggregate(lengths, fill, true);

        assertArrayEquals(new int[] {10, X}, aggregation.getDimensionLengths("data"));
        int[] keptLines = {0, 1, 4, 5, 6, 7, 8, 9, 10, 11};
        assertArrayEquals(expectedValues(keptLines, 0, X, 1), readAll(aggregation, 10));
    }

    @Test
    void leadingAndTrailingFillScansAreCut() throws Exception {
        // granule 0 starts with two fill lines, granule 1 ends with two
        int[] lengths = {6, 6};
        int[][] fill = {{0, 1}, {4, 5}};
        aggregation = aggregate(lengths, fill, true);

        assertArrayEquals(new int[] {8, X}, aggregation.getDimensionLengths("data"));
        int[] keptLines = {2, 3, 4, 5, 6, 7, 8, 9};
        assertArrayEquals(expectedValues(keptLines, 0, X, 1), readAll(aggregation, 8));
    }

    @Test
    void readPastTheLinesLeftAfterCuttingReturnsTheLinesThatExist() throws Exception {
        // 12 lines before cutting, 10 after; a caller can still ask for 12,
        // as the chooser does when it counted lines before the cut
        int[] lengths = {6, 6};
        int[][] fill = {{2, 3}, {}};
        aggregation = aggregate(lengths, fill, true);

        int[] keptLines = {0, 1, 4, 5, 6, 7, 8, 9, 10, 11};
        assertArrayEquals(expectedValues(keptLines, 0, X, 1), readAll(aggregation, 12));

        // every other line: lines 0, 2, 4, 6 and 8 of the 10 exist, 10 doesn't
        int[] everyOther = {0, 4, 6, 8, 10};
        float[] values = aggregation.getFloatArray("data", new int[] {0, 0}, new int[] {6, X}, new int[] {2, 1});
        assertArrayEquals(expectedValues(everyOther, 0, X, 1), values);
    }

    @Test
    void fillScansAreKeptWhenTheGranulesAreNotVIIRS() throws Exception {
        int[] lengths = {6, 6};
        int[][] fill = {{2, 3}, {}};
        aggregation = aggregate(lengths, fill, false);

        assertArrayEquals(new int[] {12, X}, aggregation.getDimensionLengths("data"));
        assertArrayEquals(expectedValues(allLines(lengths), 0, X, 1), readAll(aggregation, 12));
    }

    @Test
    void readsFromLineZeroOrWithStrideOneSkipCutFillScans() throws Exception {
        // the middle granule loses its lines 2 and 3 (lines 8 and 9 overall)
        int[] lengths = {6, 6, 6};
        int[][] fill = {{}, {2, 3}, {}};
        aggregation = aggregate(lengths, fill, true);

        int[] keptLines = {0, 1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 13, 14, 15, 16, 17};
        List<String> wrong = readEverySubset(aggregation, keptLines, 1, 4, SubsetKind.FROM_LINE_ZERO_OR_STRIDE_ONE);
        assertNoWrongReads(lengths, wrong);
    }

    @Test
    void stridedReadsFromInsideTheSwathSkipCutFillScans() throws Exception {
        int[] lengths = {6, 6, 6};
        int[][] fill = {{}, {2, 3}, {}};
        aggregation = aggregate(lengths, fill, true);

        int[] keptLines = {0, 1, 2, 3, 4, 5, 6, 7, 10, 11, 12, 13, 14, 15, 16, 17};
        List<String> wrong = readEverySubset(aggregation, keptLines, 1, 4, SubsetKind.STRIDED_FROM_INSIDE);
        assertNoWrongReads(lengths, wrong);
    }

    // ---------------------------------------------------------------------
    // Quality flag and LUT names
    // ---------------------------------------------------------------------

    @Test
    void qualityFlagNameReadsItsPackedVariable() throws Exception {
        int[] lengths = {5, 5};
        aggregation = aggregate(lengths, NO_FILL, false);
        QualityFlag flag = new QualityFlag(0, 1, "Flag", new HashMap<>());
        flag.setPackedName("data");
        Map<String, QualityFlag> flags = new HashMap<>();
        flags.put("Flag", flag);
        aggregation.setQfMap(flags);

        assertEquals(DataType.FLOAT, aggregation.getArrayType("Flag"));
        assertArrayEquals(new int[] {10, X}, aggregation.getDimensionLengths("Flag"));
        assertArrayEquals(new String[] {"Track", "XTrack"}, aggregation.getDimensionNames("Flag"));
        float[] values = aggregation.getFloatArray("Flag", new int[] {0, 0}, new int[] {10, X}, new int[] {1, 1});
        assertArrayEquals(expectedValues(allLines(lengths), 0, X, 1), values);
    }

    @Test
    void lutNameReadsTheVariableWithoutItsLastThreeCharacters() throws Exception {
        int[] lengths = {5, 5};
        aggregation = aggregate(lengths, NO_FILL, false);
        Map<String, float[]> luts = new HashMap<>();
        luts.put("dataLUT", new float[] {0.0f, 1.0f});
        aggregation.setLUTMap(luts);

        assertEquals(DataType.FLOAT, aggregation.getArrayType("dataLUT"));
        assertArrayEquals(new int[] {10, X}, aggregation.getDimensionLengths("dataLUT"));
        float[] values = aggregation.getFloatArray("dataLUT", new int[] {0, 0}, new int[] {10, X}, new int[] {1, 1});
        assertArrayEquals(expectedValues(allLines(lengths), 0, X, 1), values);
    }

    // ---------------------------------------------------------------------
    // Range processing per granule
    // ---------------------------------------------------------------------

    @Test
    void eachGranuleUsesItsOwnRangeProcessor() throws Exception {
        aggregation = aggregate(new int[] {5, 5, 5}, NO_FILL, false);
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put(SwathAdapter.array_name, "marked");
        metadata.put("scale_name", "scale_factor");
        metadata.put("offset_name", "add_offset");
        metadata.put("fill_value_name", "_FillValue");
        // registers itself with the aggregation for "marked"
        RangeProcessor.createRangeProcessor(aggregation, metadata);

        // the whole swath: only granule 1 (lines 5 to 9) is fill
        float[] all = aggregation.getFloatArray("marked", new int[] {0, 0}, new int[] {15, X}, new int[] {1, 1});
        for (int line = 0; line < 15; line++) {
            boolean inGranuleOne = (line >= 5) && (line <= 9);
            for (int col = 0; col < X; col++) {
                float value = all[line * X + col];
                String where = "line " + line + ", element " + col;
                if (inGranuleOne) {
                    assertTrue(Float.isNaN(value), where + " should be fill");
                } else {
                    assertEquals(MARKED_VALUE, value, where);
                }
            }
        }

        // a read starting in granule 1 still uses granule 1's fill value there
        float[] fromGranuleOne = aggregation.getFloatArray("marked", new int[] {8, 0}, new int[] {4, 1}, new int[] {1, 1});
        assertTrue(Float.isNaN(fromGranuleOne[0]), "line 8");
        assertTrue(Float.isNaN(fromGranuleOne[1]), "line 9");
        assertEquals(MARKED_VALUE, fromGranuleOne[2], "line 10");
        assertEquals(MARKED_VALUE, fromGranuleOne[3], "line 11");
    }

    @Test
    void readThatSkipsAGranuleUsesTheRangeProcessorOfEachGranuleRead() throws Exception {
        aggregation = aggregate(new int[] {5, 5, 5}, NO_FILL, false);
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put(SwathAdapter.array_name, "marked");
        metadata.put("scale_name", "scale_factor");
        metadata.put("offset_name", "add_offset");
        metadata.put("fill_value_name", "_FillValue");
        RangeProcessor.createRangeProcessor(aggregation, metadata);

        // lines 0 and 10 are in granules 0 and 2; granule 1, whose fill value
        // the marked values have, is stepped over
        float[] values = aggregation.getFloatArray("marked", new int[] {0, 0}, new int[] {2, 1}, new int[] {10, 1});
        assertEquals(MARKED_VALUE, values[0], "line 0");
        assertEquals(MARKED_VALUE, values[1], "line 10");
    }

    // ---------------------------------------------------------------------
    // Typed getters
    // ---------------------------------------------------------------------

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void intArrayIsReadExactlyAsStoredAcrossGranules() throws Exception {
        aggregation = aggregate(new int[] {5, 5, 5}, NO_FILL, false);
        // lines 1, 4, 7, 10, 13: across both granule boundaries
        int[] lines = {1, 4, 7, 10, 13};
        int[] values = aggregation.getIntArray("lonInt", new int[] {1, 0}, new int[] {5, X}, new int[] {3, 1});
        assertArrayEquals(expectedInts(lines), values);
    }

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void intArrayIsReadExactlyAsStoredWithFillScansCut() throws Exception {
        int[] lengths = {6, 6};
        int[][] fill = {{2, 3}, {}};
        aggregation = aggregate(lengths, fill, true);
        // the 10 lines left after cutting lines 2 and 3 of granule 0
        int[] keptLines = {0, 1, 4, 5, 6, 7, 8, 9, 10, 11};
        int[] values = aggregation.getIntArray("lonInt", new int[] {0, 0}, new int[] {10, X}, new int[] {1, 1});
        assertArrayEquals(expectedInts(keptLines), values);
    }

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void doubleArrayIsReadExactlyAsStored() throws Exception {
        aggregation = aggregate(new int[] {4, 4}, NO_FILL, false);
        double[] values = aggregation.getDoubleArray("height", new int[] {2, 0}, new int[] {4, X}, new int[] {1, 1});
        int[] lines = {2, 3, 4, 5};
        double[] expected = new double[lines.length * X];
        for (int i = 0; i < lines.length; i++) {
            for (int col = 0; col < X; col++) {
                expected[i * X + col] = 100 * lines[i] + col + DOUBLE_FRACTION;
            }
        }
        assertArrayEquals(expected, values);
    }

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void shortArrayIsReadAsStored() throws Exception {
        aggregation = aggregate(new int[] {4, 4}, NO_FILL, false);
        short[] values = aggregation.getShortArray("counts", new int[] {3, 0}, new int[] {2, X}, new int[] {1, 1});
        short[] expected = new short[2 * X];
        for (int i = 0; i < 2; i++) {
            for (int col = 0; col < X; col++) {
                expected[i * X + col] = (short) (100 * (3 + i) + col);
            }
        }
        assertArrayEquals(expected, values);
    }

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void typedGetterRefusesAVariableStoredAsAnotherType() throws Exception {
        aggregation = aggregate(new int[] {4, 4}, NO_FILL, false);
        assertThrows(IllegalArgumentException.class,
            () -> aggregation.getIntArray("data", new int[] {0, 0}, new int[] {8, X}, new int[] {1, 1}));
    }

    @Test
    @Disabled("Known bug: the typed getters cast McV's always-float[] output, so they throw ClassCastException")
    void typedGetterReturnsStoredValuesEvenWithARangeProcessor() throws Exception {
        aggregation = aggregate(new int[] {4, 4}, NO_FILL, false);
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put(SwathAdapter.array_name, "lonInt");
        metadata.put("scale_name", "scale_factor");
        metadata.put("offset_name", "add_offset");
        metadata.put("fill_value_name", "_FillValue");
        // registers itself with the aggregation for "lonInt", as an adapter
        // on the geolocation variable would; navigation still wants the
        // stored integers, which it scales itself
        RangeProcessor.createRangeProcessor(aggregation, metadata);
        int[] lines = {0, 1, 2, 3, 4, 5, 6, 7};
        int[] values = aggregation.getIntArray("lonInt", new int[] {0, 0}, new int[] {8, X}, new int[] {1, 1});
        assertArrayEquals(expectedInts(lines), values);
    }

    // ---------------------------------------------------------------------
    // HYDRA2's constructors
    // ---------------------------------------------------------------------

    @Test
    void inTrackNameConstructorReadsEveryVariableAndCutsNothing() throws Exception {
        int[] lengths = {6, 6};
        int[][] fill = {{2, 3}, {}};
        aggregation = new GranuleAggregation(writeGranules(lengths, fill), "Track");

        assertTrue(aggregation.hasArray("unlisted"));
        assertArrayEquals(new int[] {12, X}, aggregation.getDimensionLengths("data"));
        assertArrayEquals(expectedValues(allLines(lengths), 0, X, 1), readAll(aggregation, 12));
    }

    @Test
    void rankConstructorTakesTheInTrackIndexFromTheRank() throws Exception {
        int[] lengths = {5, 5, 5};
        HashMap<Integer, Integer> rankToInTrackIndex = new HashMap<>();
        rankToInTrackIndex.put(2, 0);
        aggregation = new GranuleAggregation(writeGranules(lengths, NO_FILL), rankToInTrackIndex);

        assertArrayEquals(new int[] {15, X}, aggregation.getDimensionLengths("data"));
        // lines 1, 3, ..., 13: across both granule boundaries
        int[] lines = {1, 3, 5, 7, 9, 11, 13};
        float[] values = aggregation.getFloatArray("data", new int[] {1, 0}, new int[] {7, X}, new int[] {2, 1});
        assertArrayEquals(expectedValues(lines, 0, X, 1), values);
    }

    // ---------------------------------------------------------------------
    // Helpers
    // ---------------------------------------------------------------------

    /** Which in-track subsets {@link #readEverySubset} reads. */
    private enum SubsetKind {
        /** Start at line 0, or stride 1: reads McV's arithmetic gets right. */
        FROM_LINE_ZERO_OR_STRIDE_ONE,
        /** Start after line 0 with stride over 1. */
        STRIDED_FROM_INSIDE,
        /** Every start. */
        ANY
    }

    /**
     * Reads {@code data} through the aggregation for every in-track start,
     * count and stride of the given kind, with two cross-track subsets (all
     * elements; elements 1 and 3), and compares each read with the values
     * expected from the lines the aggregation keeps.
     *
     * @param keptLines for each line of the aggregation, the line of the
     *     uncut granules it should come from
     * @param minStride smallest in-track stride to read
     * @param maxStride largest in-track stride to read
     *
     * @return one description per wrong read or exception; empty if all
     *     reads were right
     */
    private static List<String> readEverySubset(GranuleAggregation reader, int[] keptLines, int minStride, int maxStride, SubsetKind kind) {
        List<String> wrong = new ArrayList<>();
        int total = keptLines.length;

        // cross-track subsets as {start, count, stride}
        int[][] crossTrackSubsets = {{0, X, 1}, {1, 2, 2}};

        for (int[] crossTrack : crossTrackSubsets) {
            for (int start = 0; start < total; start++) {
                for (int stride = minStride; stride <= maxStride; stride++) {
                    if (!isWanted(kind, start, stride)) {
                        continue;
                    }
                    // most lines that fit from start to the last line
                    int maxCount = (total - 1 - start) / stride + 1;
                    for (int count = 1; count <= maxCount; count++) {
                        int[] lines = new int[count];
                        for (int i = 0; i < count; i++) {
                            lines[i] = keptLines[start + i * stride];
                        }
                        float[] expected = expectedValues(lines, crossTrack[0], crossTrack[1], crossTrack[2]);
                        String read = "start " + start + ", count " + count + ", stride " + stride
                            + ", cross-track " + Arrays.toString(crossTrack);
                        try {
                            float[] got = reader.getFloatArray("data",
                                new int[] {start, crossTrack[0]},
                                new int[] {count, crossTrack[1]},
                                new int[] {stride, crossTrack[2]});
                            if (!Arrays.equals(expected, got)) {
                                wrong.add(read + ": " + describeDifference(expected, got));
                            }
                        } catch (Exception e) {
                            wrong.add(read + ": " + e);
                        }
                    }
                }
            }
        }
        return wrong;
    }

    private static boolean isWanted(SubsetKind kind, int start, int stride) {
        if (kind == SubsetKind.FROM_LINE_ZERO_OR_STRIDE_ONE) {
            return (start == 0) || (stride == 1);
        }
        if (kind == SubsetKind.STRIDED_FROM_INSIDE) {
            return (start > 0) && (stride > 1);
        }
        return true;
    }

    private static String describeDifference(float[] expected, float[] got) {
        int first = 0;
        int shorter = Math.min(expected.length, got.length);
        while ((first < shorter) && (expected[first] == got[first])) {
            first++;
        }
        String gotValue = (first < got.length) ? String.valueOf(got[first]) : "nothing";
        String expectedValue = (first < expected.length) ? String.valueOf(expected[first]) : "nothing";
        return got.length + " values instead of " + expected.length + ", first difference at " + first
            + ": " + gotValue + " instead of " + expectedValue;
    }

    private static void assertNoWrongReads(int[] lengths, List<String> wrong) {
        StringBuilder message = new StringBuilder();
        message.append(wrong.size()).append(" wrong reads over granules ").append(Arrays.toString(lengths));
        int shown = Math.min(wrong.size(), 5);
        for (int i = 0; i < shown; i++) {
            message.append("\n  ").append(wrong.get(i));
        }
        assertTrue(wrong.isEmpty(), message.toString());
    }

    /**
     * Expected {@code data} values for the given lines, line by line, each
     * with {@code count} elements from {@code start} every {@code stride}.
     */
    private static float[] expectedValues(int[] lines, int start, int count, int stride) {
        float[] values = new float[lines.length * count];
        for (int i = 0; i < lines.length; i++) {
            for (int j = 0; j < count; j++) {
                int col = start + j * stride;
                values[i * count + j] = 100 * lines[i] + col;
            }
        }
        return values;
    }

    private static float[] readAll(GranuleAggregation reader, int lines) throws Exception {
        return reader.getFloatArray("data", new int[] {0, 0}, new int[] {lines, X}, new int[] {1, 1});
    }

    /** Lines 0 to the total length minus 1: the kept lines when nothing is cut. */
    private static int[] allLines(int[] lengths) {
        int[] lines = new int[sum(lengths)];
        for (int i = 0; i < lines.length; i++) {
            lines[i] = i;
        }
        return lines;
    }

    private static int sum(int[] values) {
        int total = 0;
        for (int v : values) {
            total += v;
        }
        return total;
    }

    /** The {@code lonInt} values of the given lines, every element. */
    private static int[] expectedInts(int[] lines) {
        int[] expected = new int[lines.length * X];
        for (int i = 0; i < lines.length; i++) {
            for (int col = 0; col < X; col++) {
                expected[i * X + col] = INT_BASE + 100 * lines[i] + col;
            }
        }
        return expected;
    }

    private static int min(int[] values) {
        int smallest = Integer.MAX_VALUE;
        for (int v : values) {
            smallest = Math.min(smallest, v);
        }
        return smallest;
    }

    /**
     * Writes one granule per entry of {@code lengths} and aggregates them with
     * McV's constructor, as {@code SuomiNPPDataSource} does for VIIRS.
     *
     * @param fill see {@link #writeGranules}
     * @param isVIIRS whether the aggregation cuts fill scans
     */
    private GranuleAggregation aggregate(int[] lengths, int[][] fill, boolean isVIIRS) throws Exception {
        List<NetCDFFile> granules = writeGranules(lengths, fill);
        return new GranuleAggregation(granules, PRODUCTS, "Track", "XTrack", isVIIRS);
    }

    /**
     * Writes one granule per entry of {@code lengths} and opens each.
     *
     * @param fill for each granule, its lines (counted from the granule's
     *     first line) whose latitude is fill; {@code null} for none
     */
    private ArrayList<NetCDFFile> writeGranules(int[] lengths, int[][] fill) throws Exception {
        ArrayList<NetCDFFile> granules = new ArrayList<>();
        int firstLine = 0;
        for (int g = 0; g < lengths.length; g++) {
            int[] fillLines = (fill == null) ? new int[0] : fill[g];
            Path path = dir.resolve("granule" + g + "-" + System.nanoTime() + ".nc");
            writeGranule(path, g, lengths[g], firstLine, fillLines);
            granules.add(new NetCDFFile(path.toString()));
            firstLine += lengths[g];
        }
        return granules;
    }

    /**
     * Writes one granule (see the class comment).
     *
     * @param granule granule number, which sets {@code marked}'s fill value
     * @param lines in-track length
     * @param firstLine line number of this granule's first line in the whole
     *     swath, which sets the {@code data} values
     * @param fillLines lines of this granule whose latitude is fill
     */
    private static void writeGranule(Path path, int granule, int lines, int firstLine, int[] fillLines) throws Exception {
        int levels = 2;
        NetcdfFormatWriter.Builder builder = NetcdfFormatWriter.createNewNetcdf3(path.toString());
        builder.addDimension("Track", lines);
        builder.addDimension("XTrack", X);
        builder.addDimension("Level", levels);
        builder.addVariable("data", DataType.FLOAT, "Track XTrack");
        builder.addVariable("Latitude", DataType.FLOAT, "Track XTrack");
        builder.addVariable("marked", DataType.FLOAT, "Track XTrack")
            .addAttribute(new Attribute("_FillValue", -1000.0f - granule));
        builder.addVariable("profile", DataType.FLOAT, "Level XTrack");
        builder.addVariable("unlisted", DataType.FLOAT, "Track XTrack");
        builder.addVariable("lonInt", DataType.INT, "Track XTrack");
        builder.addVariable("height", DataType.DOUBLE, "Track XTrack");
        builder.addVariable("counts", DataType.SHORT, "Track XTrack");

        Set<Integer> fillSet = new HashSet<>();
        for (int line : fillLines) {
            fillSet.add(line);
        }

        ArrayFloat.D2 data = new ArrayFloat.D2(lines, X);
        ArrayFloat.D2 latitude = new ArrayFloat.D2(lines, X);
        ArrayFloat.D2 marked = new ArrayFloat.D2(lines, X);
        ArrayInt.D2 lonInt = new ArrayInt.D2(lines, X, false);
        ArrayDouble.D2 height = new ArrayDouble.D2(lines, X);
        ArrayShort.D2 counts = new ArrayShort.D2(lines, X, false);
        for (int line = 0; line < lines; line++) {
            float lat = fillSet.contains(line) ? FILL_LATITUDE : GOOD_LATITUDE;
            for (int col = 0; col < X; col++) {
                int value = 100 * (firstLine + line) + col;
                data.set(line, col, value);
                latitude.set(line, col, lat);
                marked.set(line, col, MARKED_VALUE);
                lonInt.set(line, col, INT_BASE + value);
                height.set(line, col, value + DOUBLE_FRACTION);
                counts.set(line, col, (short) value);
            }
        }
        try (NetcdfFormatWriter writer = builder.build()) {
            writer.write("data", data);
            writer.write("Latitude", latitude);
            writer.write("marked", marked);
            writer.write("profile", new ArrayFloat.D2(levels, X));
            writer.write("unlisted", new ArrayFloat.D2(lines, X));
            writer.write("lonInt", lonInt);
            writer.write("height", height);
            writer.write("counts", counts);
        }
    }
}

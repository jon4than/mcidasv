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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.lang.reflect.Array;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import ucar.ma2.DataType;

/**
 * Characterization tests for {@link AggregationRangeProcessor} and the range
 * processing in {@link GranuleAggregation}, written before HYDRA2's
 * {@code RangeProcessor} was merged [3158].
 *
 * <p>Each test writes two NcML granules holding a variable {@code v} of
 * one data type, with dimensions {@code (Track, XTrack)}, {@value #LINES} by
 * {@value #X}. The granules are calibrated differently, as the per-granule
 * processors exist for: granule {@code g} has {@code scale_factor}
 * {@link #SCALES}{@code [g]}, and its pixel (0, 0) holds the {@code _FillValue}.
 * Every other pixel holds {@code base + 10 * line + elem}. The tests read the
 * whole aggregation and check each pixel.
 */
class AggregationRangeProcessorTest {

    private static final int LINES = 3;
    private static final int X = 3;
    private static final int GRANULES = 2;

    /** {@code scale_factor} of each granule. */
    private static final float[] SCALES = {0.5f, 2.0f};

    private static final Set<String> PRODUCTS = new HashSet<>(Arrays.asList("v", "Latitude", "Longitude"));

    @TempDir
    Path dir;

    private GranuleAggregation aggregation;

    @AfterEach
    void close() throws Exception {
        if (aggregation != null) {
            for (NetCDFFile granule : aggregation.getReaders()) {
                granule.close();
            }
        }
    }

    /** How a variable is stored and what its counts are. */
    private static final class Kind {
        final DataType storage;
        final boolean unsigned;
        /** Count of every pixel but (0, 0) is {@code base + 10 * line + elem}. */
        final int base;
        /** Count of the fill value, as unsigned when {@code unsigned}. */
        final int fill;
        /** Whether the processor scales this type (float and double are only checked for fill). */
        final boolean scaled;

        Kind(DataType storage, boolean unsigned, int base, int fill, boolean scaled) {
            this.storage = storage;
            this.unsigned = unsigned;
            this.base = base;
            this.fill = fill;
            this.scaled = scaled;
        }
    }

    @Test
    void floatGranulesUseTheirOwnFillValues() throws Exception {
        checkEveryPixel(new Kind(DataType.FLOAT, false, 1, -5, false));
    }

    /** Unsigned shorts (VIIRS SDR radiances) are widened to int before processing. */
    @Test
    void unsignedShortGranulesAreScaledEachWithItsOwnScale() throws Exception {
        checkEveryPixel(new Kind(DataType.SHORT, true, 40000, 65000, true));
    }

    /**
     * Unsigned bytes are widened to int before processing, but then cast to
     * {@code byte[]} unless they are a quality flag.
     */
    @Test
    @Disabled("Known bug: unsigned byte data that isn't a quality flag throws ClassCastException")
    void unsignedByteGranulesAreScaledEachWithItsOwnScale() throws Exception {
        checkEveryPixel(new Kind(DataType.BYTE, true, 200, 250, true));
    }

    /** Signed types are converted to float before processing, then cast to their own type. */
    @Test
    @Disabled("Known bug: signed short data throws ClassCastException (converted to float, then cast to short[])")
    void shortGranulesAreScaledEachWithItsOwnScale() throws Exception {
        checkEveryPixel(new Kind(DataType.SHORT, false, 1, -5, true));
    }

    @Test
    @Disabled("Known bug: signed byte data throws ClassCastException (converted to float, then cast to byte[])")
    void byteGranulesAreScaledEachWithItsOwnScale() throws Exception {
        checkEveryPixel(new Kind(DataType.BYTE, false, 1, -5, true));
    }

    @Test
    @Disabled("Known bug: int data is not processed, so every value is 0")
    void intGranulesAreScaledEachWithItsOwnScale() throws Exception {
        checkEveryPixel(new Kind(DataType.INT, false, 1, -5, true));
    }

    @Test
    @Disabled("Known bug: double data throws ClassCastException (converted to float, then cast to double[])")
    void doubleGranulesUseTheirOwnFillValues() throws Exception {
        checkEveryPixel(new Kind(DataType.DOUBLE, false, 1, -5, false));
    }

    @Test
    void factoryMakesAnAggregationRangeProcessorRegisteredForTheArray() throws Exception {
        aggregation = aggregate(new Kind(DataType.FLOAT, false, 1, -5, false));

        RangeProcessor processor = RangeProcessor.createRangeProcessor(aggregation, metadata(false));

        assertSame(AggregationRangeProcessor.class, processor.getClass());
        assertSame(processor, aggregation.getPreProcessor("v"));
    }

    /**
     * Reads the whole aggregation of two granules of {@code kind} through a
     * range processor from the factory, and checks every pixel.
     */
    private void checkEveryPixel(Kind kind) throws Exception {
        checkEveryPixel(kind, metadata(kind.unsigned));
    }

    /** As {@link #checkEveryPixel(Kind)}, with the processor made from {@code metadata}. */
    private void checkEveryPixel(Kind kind, HashMap<String, Object> metadata) throws Exception {
        aggregation = aggregate(kind);
        checkEveryPixelOfTheAggregation(kind, metadata);
    }

    /** As {@link #checkEveryPixel(Kind, HashMap)}, for the aggregation already made. */
    private void checkEveryPixelOfTheAggregation(Kind kind, HashMap<String, Object> metadata) throws Exception {
        RangeProcessor.createRangeProcessor(aggregation, metadata);

        int[] start = {0, 0};
        int[] count = {GRANULES * LINES, X};
        int[] stride = {1, 1};
        Object values = aggregation.getArray("v", start, count, stride, null);

        assertEquals(GRANULES * LINES * X, Array.getLength(values), "number of values");
        List<String> wrong = new ArrayList<>();
        // values is row-major over (line, elem); line counts from the first
        // granule's first line, LINES lines per granule
        for (int line = 0; line < GRANULES * LINES; line++) {
            int granule = line / LINES;
            int lineInGranule = line % LINES;
            for (int elem = 0; elem < X; elem++) {
                double got = ((Number) Array.get(values, line * X + elem)).doubleValue();
                double expected;
                if (lineInGranule == 0 && elem == 0) {
                    expected = Double.NaN;
                } else {
                    int counts = kind.base + 10 * lineInGranule + elem;
                    expected = kind.scaled ? counts * SCALES[granule] : counts;
                }
                boolean same = Double.isNaN(expected) ? Double.isNaN(got) : Math.abs(got - expected) < 1e-3;
                if (!same) {
                    wrong.add("line " + line + " elem " + elem + ": " + got + " instead of " + expected);
                }
            }
        }
        assertTrue(wrong.isEmpty(), wrong.toString());
    }

    /** As {@code SuomiNPPDataSource} sets it up, without the range check after scaling. */
    private static HashMap<String, Object> metadata(boolean unsigned) {
        HashMap<String, Object> metadata = new HashMap<>();
        metadata.put(SwathAdapter.array_name, "v");
        metadata.put("scale_name", "scale_factor");
        metadata.put("offset_name", "add_offset");
        metadata.put("fill_value_name", "_FillValue");
        metadata.put("unpack", "true");
        if (unsigned) {
            metadata.put("unsigned", "true");
        }
        return metadata;
    }

    private GranuleAggregation aggregate(Kind kind) throws Exception {
        List<NetCDFFile> granules = new ArrayList<>();
        for (int g = 0; g < GRANULES; g++) {
            Path path = dir.resolve("granule" + g + "-" + System.nanoTime() + ".ncml");
            writeGranule(path, g, kind);
            granules.add(new NetCDFFile(path.toString()));
        }
        return new GranuleAggregation(granules, PRODUCTS, "Track", "XTrack", false);
    }

    /**
     * Writes one granule as NcML, which has unsigned types (netCDF-3 has
     * none: netCDF-Java reports a short with {@code _Unsigned = "true"} as
     * plain {@code SHORT} when the file isn't enhanced, as {@code NetCDFFile}
     * opens it). VIIRS SDR files (HDF5) have real unsigned types.
     */
    private static void writeGranule(Path path, int granule, Kind kind) throws Exception {
        // counts in row-major order; pixel (0, 0) is fill
        StringBuilder counts = new StringBuilder();
        StringBuilder latitudes = new StringBuilder();
        StringBuilder longitudes = new StringBuilder();
        for (int line = 0; line < LINES; line++) {
            for (int elem = 0; elem < X; elem++) {
                boolean fill = (line == 0) && (elem == 0);
                int value = fill ? kind.fill : kind.base + 10 * line + elem;
                counts.append(value).append(' ');
                latitudes.append(45 + line).append(' ');
                longitudes.append(-90 + elem).append(' ');
            }
        }
        String type = ncmlType(kind);
        String ncml = "<netcdf xmlns=\"http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2\">"
            + "<dimension name=\"Track\" length=\"" + LINES + "\"/>"
            + "<dimension name=\"XTrack\" length=\"" + X + "\"/>"
            + "<variable name=\"Latitude\" shape=\"Track XTrack\" type=\"float\">"
            + "<values>" + latitudes.toString().trim() + "</values></variable>"
            + "<variable name=\"Longitude\" shape=\"Track XTrack\" type=\"float\">"
            + "<values>" + longitudes.toString().trim() + "</values></variable>"
            + "<variable name=\"v\" shape=\"Track XTrack\" type=\"" + type + "\">"
            + "<attribute name=\"scale_factor\" type=\"float\" value=\"" + SCALES[granule] + "\"/>"
            + "<attribute name=\"_FillValue\" type=\"" + type + "\" value=\"" + kind.fill + "\"/>"
            + "<values>" + counts.toString().trim() + "</values></variable>"
            + "</netcdf>";
        Files.writeString(path, ncml);
    }

    /** The NcML type name of {@code kind}'s variable. */
    private static String ncmlType(Kind kind) {
        String name = kind.storage.toString().toLowerCase(Locale.ROOT);
        if (kind.unsigned) {
            name = "u" + name;
        }
        return name;
    }
}

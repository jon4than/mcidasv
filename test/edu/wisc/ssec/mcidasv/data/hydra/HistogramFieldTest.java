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

import org.junit.jupiter.api.Test;

import visad.CoordinateSystem;
import visad.DoubleSet;
import visad.FlatField;
import visad.FloatSet;
import visad.FunctionType;
import visad.Integer2DSet;
import visad.RealTupleType;
import visad.RealType;
import visad.Set;
import visad.Unit;

/**
 * Tests for {@link HistogramField}, which bins two images against each other
 * for the scatter display and marks the pixels inside a selected range of
 * bins in a mask image.
 *
 * <p>Written before HYDRA2's version of the class replaced McV's [3158], so
 * that both versions can be checked against the same small cases, worked out
 * by hand below.
 */
class HistogramFieldTest {

    /** Number of bins along each axis of the scatter histogram. */
    private static final int N_BINS = 4;

    /** Bin size argument as ScatterDisplay computes it for small images. */
    private static final int BIN_SIZE = 2;

    /**
     * X and Y values of the 8 samples. With values from 0 to 3 and 4 bins per
     * axis, the bins are centered on 0, 1, 2 and 3, so each value is its own
     * bin index. The density field is laid out with X varying fastest, so
     * bin (x, y) is element x + 4 * y.
     *
     * <p>Samples 0-3 fall in bins (0,0), (1,0), (2,0), (3,0), one each.
     * Samples 4 and 5 share bin (0,3) = element 12; samples 6 and 7 share
     * bin (3,3) = element 15. The other 10 bins are empty.
     */
    private static final float[] X_VALUES = {0, 1, 2, 3, 0, 0, 3, 3};
    private static final float[] Y_VALUES = {0, 0, 0, 0, 3, 3, 3, 3};

    @Test
    void densityIsLogOfCountPerBinForFloatImages() throws Exception {
        HistogramField histogram = makeHistogram(false);

        assertDensityMatchesHandCount(histogram);
    }

    @Test
    void densityIsLogOfCountPerBinForDoubleImages() throws Exception {
        HistogramField histogram = makeHistogram(true);

        assertDensityMatchesHandCount(histogram);
    }

    /**
     * Binning must not write into the images being binned. HYDRA2's version
     * writes into the arrays it gets from {@code getValues(false)} while
     * counting; that is harmless only because VisAD's {@code getValues}
     * returns a copy after unit conversion, even when asked not to copy.
     */
    @Test
    void binningDoubleImagesLeavesThemUnchanged() throws Exception {
        FlatField xField = makeImage("HistogramFieldTest_X", X_VALUES, true);
        FlatField yField = makeImage("HistogramFieldTest_Y", Y_VALUES, true);

        new HistogramField(xField, yField, makeMask(), N_BINS, BIN_SIZE);

        assertArrayEquals(X_VALUES, xField.getFloats(false)[0]);
        assertArrayEquals(Y_VALUES, yField.getFloats(false)[0]);
    }

    /**
     * Selecting X bins 0 to 1 and Y bin 0 covers samples 0 and 1 only, so
     * those become the mask value and the rest keep their initial values
     * (0 for sample 0 and NaN elsewhere, as ScatterDisplay sets them up).
     */
    @Test
    void rangeSelectionMarksOnlySamplesInSelectedBins() throws Exception {
        FlatField mask = makeMask();
        HistogramField histogram = new HistogramField(
            makeImage("HistogramFieldTest_X", X_VALUES, false),
            makeImage("HistogramFieldTest_Y", Y_VALUES, false),
            mask, N_BINS, BIN_SIZE);
        float maskValue = 1;

        histogram.markMaskFieldByRange(new double[] {0, 1}, new double[] {0, 0}, maskValue);

        float[] marked = mask.getFloats(false)[0];
        assertEquals(maskValue, marked[0]);
        assertEquals(maskValue, marked[1]);
        for (int k = 2; k < marked.length; k++) {
            assertTrue(Float.isNaN(marked[k]), "sample " + k + " should be unmarked, was " + marked[k]);
        }
    }

    /** Clearing a selection puts its samples back to missing. */
    @Test
    void resetClearsTheSelection() throws Exception {
        FlatField mask = makeMask();
        HistogramField histogram = new HistogramField(
            makeImage("HistogramFieldTest_X", X_VALUES, false),
            makeImage("HistogramFieldTest_Y", Y_VALUES, false),
            mask, N_BINS, BIN_SIZE);
        float maskValue = 1;
        histogram.markMaskFieldByRange(new double[] {0, 1}, new double[] {0, 0}, maskValue);

        histogram.resetMaskField(maskValue);

        float[] marked = mask.getFloats(false)[0];
        for (int k = 0; k < marked.length; k++) {
            assertTrue(Float.isNaN(marked[k]), "sample " + k + " should be unmarked, was " + marked[k]);
        }
    }

    /**
     * With two selections, clearing one leaves the other. Selection 1 covers
     * samples 0 and 1 (X bins 0 to 1, Y bin 0); selection 2 covers samples 4
     * and 5 (X bin 0, Y bin 3).
     */
    @Test
    void resetKeepsOtherSelections() throws Exception {
        FlatField mask = makeMask();
        HistogramField histogram = new HistogramField(
            makeImage("HistogramFieldTest_X", X_VALUES, false),
            makeImage("HistogramFieldTest_Y", Y_VALUES, false),
            mask, N_BINS, BIN_SIZE);
        float first = 1;
        float second = 2;
        histogram.markMaskFieldByRange(new double[] {0, 1}, new double[] {0, 0}, first);
        histogram.markMaskFieldByRange(new double[] {0, 0}, new double[] {3, 3}, second);

        histogram.resetMaskField(first);

        float[] marked = mask.getFloats(false)[0];
        for (int k = 0; k < marked.length; k++) {
            if (k == 4 || k == 5) {
                assertEquals(second, marked[k], "sample " + k);
            } else {
                assertTrue(Float.isNaN(marked[k]), "sample " + k + " should be unmarked, was " + marked[k]);
            }
        }
    }

    private static void assertDensityMatchesHandCount(HistogramField histogram) throws Exception {
        float[] density = histogram.getScatterDensityField().getFloats(false)[0];
        assertEquals(N_BINS * N_BINS, density.length);

        float logOfOne = 0f;
        float logOfTwo = (float) Math.log(2.0);
        for (int bin = 0; bin < density.length; bin++) {
            if (bin <= 3) {
                assertEquals(logOfOne, density[bin], 1e-6, "bin " + bin);
            } else if (bin == 12 || bin == 15) {
                assertEquals(logOfTwo, density[bin], 1e-6, "bin " + bin);
            } else {
                assertTrue(Float.isNaN(density[bin]), "bin " + bin + " should be empty, was " + density[bin]);
            }
        }
    }

    private static HistogramField makeHistogram(boolean storeAsDouble) throws Exception {
        return new HistogramField(
            makeImage("HistogramFieldTest_X", X_VALUES, storeAsDouble),
            makeImage("HistogramFieldTest_Y", Y_VALUES, storeAsDouble),
            makeMask(), N_BINS, BIN_SIZE);
    }

    /** An image of 4 elements by 2 lines; sample k is element k % 4 of line k / 4. */
    private static FlatField makeImage(String name, float[] values, boolean storeAsDouble) throws Exception {
        RealType rangeType = RealType.getRealType(name);
        FunctionType type = new FunctionType(RealTupleType.SpatialCartesian2DTuple, rangeType);
        Integer2DSet domain = new Integer2DSet(RealTupleType.SpatialCartesian2DTuple, 4, 2);
        Set rangeSet;
        if (storeAsDouble) {
            rangeSet = new DoubleSet(rangeType);
        } else {
            rangeSet = new FloatSet(rangeType);
        }
        CoordinateSystem noRangeCoordinates = null;
        Unit[] defaultUnits = null;
        FlatField field = new FlatField(type, domain, noRangeCoordinates, new Set[] {rangeSet}, defaultUnits);
        field.setSamples(new float[][] {values.clone()});
        return field;
    }

    /** A mask image as ScatterDisplay makes it: missing everywhere except 0 in the first sample. */
    private static FlatField makeMask() throws Exception {
        FunctionType type = new FunctionType(RealTupleType.SpatialCartesian2DTuple, RealType.Generic);
        Integer2DSet domain = new Integer2DSet(RealTupleType.SpatialCartesian2DTuple, 4, 2);
        FlatField mask = new FlatField(type, domain);
        float[][] values = new float[1][X_VALUES.length];
        java.util.Arrays.fill(values[0], Float.NaN);
        values[0][0] = 0;
        mask.setSamples(values, false);
        return mask;
    }
}

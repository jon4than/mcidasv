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
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashMap;

import org.junit.jupiter.api.Test;

import visad.FlatField;
import visad.Linear2DSet;
import visad.RealType;
import visad.SetType;

/**
 * Tests for {@link GOESGridAdapter} and {@link GOESNavigation}, HYDRA2's
 * reader for geostationary fixed grids, moved into data.hydra in Phase 1
 * step 3 [3158].
 *
 * <p>The data is a {@code (y, x)} array of 4 rows and 6 columns in an
 * {@link InMemoryReader}; pixel (row, column) holds {@code 10 * row + column},
 * so every value says where it came from. The projection is a small piece of
 * an ABI-like grid around the sub-satellite point (75 W): scan angle =
 * index * scale + offset, radians. Only zero-based grids are tested: HYDRA2
 * always creates the adapter zero-based (GEOSDirectory hard-codes it).
 */
class GOESGridAdapterTest {

    private static final String DATA = "Rad";
    private static final int ROWS = 4;
    private static final int COLUMNS = 6;

    private static final double SCALE = 5.6e-5;

    private static float valueAt(int row, int column) {
        return 10f * row + column;
    }

    private static InMemoryReader reader() {
        float[] values = new float[ROWS * COLUMNS];
        for (int row = 0; row < ROWS; row++) {
            for (int column = 0; column < COLUMNS; column++) {
                values[row * COLUMNS + column] = valueAt(row, column);
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"y", "x"}, new int[] {ROWS, COLUMNS}, values);
        return reader;
    }

    private static HashMap<String, Object> metadata() {
        HashMap<String, Object> metadata = GOESGridAdapter.getEmptyMetadataTable();
        metadata.put("array_name", DATA);
        metadata.put("range_name", DATA);
        metadata.put(GOESGridAdapter.gridX_name, "x");
        metadata.put(GOESGridAdapter.gridY_name, "y");
        return metadata;
    }

    /** Column 2.5 and row 1.5 (the middle of the test grid) are at angle 0. */
    private static GEOSProjection projection() throws Exception {
        GEOSTransform transform = new GEOSTransform(-75.0, GEOSTransform.GOES);
        GEOSProjection projection = new GEOSProjection(transform, 0.0, 0.0, COLUMNS, ROWS,
            SCALE, -2.5 * SCALE, -SCALE, 1.5 * SCALE);
        return projection;
    }

    private static GOESGridAdapter adapter(double defaultStride) throws Exception {
        GOESGridAdapter adapter = new GOESGridAdapter(reader(), metadata(), projection(), defaultStride);
        return adapter;
    }

    private static HashMap<String, double[]> subset(double[] x, double[] y) {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put(GOESGridAdapter.gridX_name, x);
        subset.put(GOESGridAdapter.gridY_name, y);
        return subset;
    }

    @Test
    void defaultSubsetCoversTheGridAtTheDefaultStride() throws Exception {
        HashMap subset = adapter(2).getDefaultSubset();

        assertArrayEquals(new double[] {0, COLUMNS - 1, 2}, (double[]) subset.get(GOESGridAdapter.gridX_name));
        assertArrayEquals(new double[] {0, ROWS - 1, 2}, (double[]) subset.get(GOESGridAdapter.gridY_name));
    }

    /** With rows before columns in the file, x (columns) is the domain's first, fastest-varying component. */
    @Test
    void datasetDomainIsColumnsThenRows() throws Exception {
        Linear2DSet domain = (Linear2DSet) adapter(1).getDatasetDomain();

        assertArrayEquals(new int[] {COLUMNS, ROWS}, domain.getLengths());
        assertEquals(GOESGridAdapter.gridX_name, ((RealType) ((SetType) domain.getType()).getDomain().getComponent(0)).getName());
        assertEquals(0.0, domain.getX().getFirst());
        assertEquals((double) (COLUMNS - 1), domain.getX().getLast());
    }

    /**
     * A strided subset reads the right pixels: columns 1, 3, 5 and rows 0 to
     * 3. FlatField samples run column fastest, so sample (row i, column j)
     * is at index i * 3 + j.
     */
    @Test
    void stridedSubsetReadsTheRightPixels() throws Exception {
        FlatField field = adapter(1).getData(subset(new double[] {1, 5, 2}, new double[] {0, 3, 1}));

        float[] values = field.getFloats(false)[0];
        int[] columns = {1, 3, 5};
        assertEquals(ROWS * columns.length, values.length);
        for (int row = 0; row < ROWS; row++) {
            for (int j = 0; j < columns.length; j++) {
                assertEquals(valueAt(row, columns[j]), values[row * columns.length + j], "row " + row + ", column " + columns[j]);
            }
        }
    }

    /**
     * The domain of a subset keeps the full grid's coordinates (columns 1 to
     * 5, not 0 to 2), and its coordinate system is a sub-area of the
     * adapter's projection, so a sample's location doesn't depend on the
     * subset.
     */
    @Test
    void subsetDomainKeepsTheFullGridsCoordinates() throws Exception {
        GEOSProjection full = projection();
        Linear2DSet domain = (Linear2DSet) adapter(1).makeDomain(subset(new double[] {1, 5, 2}, new double[] {0, 3, 1}));

        assertEquals(1.0, domain.getX().getFirst());
        assertEquals(5.0, domain.getX().getLast());
        assertEquals(3, domain.getX().getLength());
        assertEquals(0.0, domain.getY().getFirst());
        assertEquals(3.0, domain.getY().getLast());

        GEOSProjection subsetProjection = (GEOSProjection) domain.getCoordinateSystem();
        double[][] grid = {{1.0, 5.0}, {0.0, 3.0}};
        double[][] expected = full.toReference(new double[][] {grid[0].clone(), grid[1].clone()});
        double[][] actual = subsetProjection.toReference(new double[][] {grid[0].clone(), grid[1].clone()});
        for (int k = 0; k < grid[0].length; k++) {
            assertEquals(expected[0][k], actual[0][k]);
            assertEquals(expected[1][k], actual[1][k]);
        }
    }

    /** Fractional subset bounds are rounded inward to whole pixels, in the caller's subset too. */
    @Test
    void fractionalSubsetBoundsAreRoundedInward() throws Exception {
        HashMap<String, double[]> subset = subset(new double[] {0.4, 4.6, 1}, new double[] {0.5, 2.5, 1});

        Linear2DSet domain = (Linear2DSet) adapter(1).makeDomain(subset);

        assertEquals(1.0, domain.getX().getFirst());
        assertEquals(4.0, domain.getX().getLast());
        assertEquals(1.0, domain.getY().getFirst());
        assertEquals(2.0, domain.getY().getLast());
        assertArrayEquals(new double[] {1, 4, 1}, subset.get(GOESGridAdapter.gridX_name));
    }

    /** The navigation's coordinate system is the projection the adapter was given. */
    @Test
    void navigationUsesTheAdaptersProjection() throws Exception {
        GEOSProjection projection = projection();
        GOESGridAdapter adapter = new GOESGridAdapter(reader(), metadata(), projection, 1);
        Navigation navigation = adapter.getNavigation();

        assertSame(projection, navigation.getVisADCoordinateSystem(null));

        // grid column 2.5 and row 1.5 are the sub-satellite point; whole pixels are a little off it
        double[] lonLat = navigation.getEarthLocOfDataCoord(new int[] {2, 1});
        assertTrue(Math.abs(lonLat[0] - (-75.0)) < 0.1, "lon " + lonLat[0]);
        assertTrue(Math.abs(lonLat[1]) < 0.1, "lat " + lonLat[1]);
    }
}

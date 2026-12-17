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

import java.lang.reflect.Array;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import ucar.ma2.DataType;

/**
 * A {@link MultiDimensionReader} over arrays held in memory, for tests of the
 * HYDRA reader classes without sample files.
 *
 * <p>Each array is stored flattened in row-major order (the last dimension
 * varies fastest), as netCDF and HDF return it. Reads honor start, count and
 * stride in every dimension, and each read is recorded in {@link #reads} so a
 * test can check which part of an array a class asked for.
 */
class InMemoryReader implements MultiDimensionReader {

    /** One read: the array's name and the start, count and stride asked for. */
    static final class Read {
        final String name;
        final int[] start;
        final int[] count;
        final int[] stride;

        Read(String name, int[] start, int[] count, int[] stride) {
            this.name = name;
            this.start = start.clone();
            this.count = count.clone();
            this.stride = stride.clone();
        }

        @Override
        public String toString() {
            return name + " start=" + Arrays.toString(start) + " count=" + Arrays.toString(count)
                + " stride=" + Arrays.toString(stride);
        }
    }

    private static final class StoredArray {
        String[] dimNames;
        int[] dimLengths;
        /** A float[], double[], int[], short[] or byte[], row-major. */
        Object values;
        Map<String, HDFArray> attributes = new HashMap<>();
    }

    private final Map<String, StoredArray> arrays = new HashMap<>();

    /** Every read so far, in order. */
    final List<Read> reads = new ArrayList<>();

    /**
     * Adds an array.
     *
     * @param name Array name.
     * @param dimNames Dimension names, slowest-varying first.
     * @param dimLengths Dimension lengths, in the same order.
     * @param values Flattened values: a float[], double[], int[], short[] or byte[].
     */
    void addArray(String name, String[] dimNames, int[] dimLengths, Object values) {
        int total = 1;
        for (int length : dimLengths) {
            total *= length;
        }
        if (Array.getLength(values) != total) {
            throw new IllegalArgumentException(name + ": " + Array.getLength(values)
                + " values for dimensions " + Arrays.toString(dimLengths));
        }
        StoredArray stored = new StoredArray();
        stored.dimNames = dimNames;
        stored.dimLengths = dimLengths;
        stored.values = values;
        arrays.put(name, stored);
    }

    /** Adds an attribute to an array added earlier. */
    void addAttribute(String arrayName, String attrName, HDFArray value) {
        arrays.get(arrayName).attributes.put(attrName, value);
    }

    /** The reads of one array, in order. */
    List<Read> readsOf(String name) {
        List<Read> result = new ArrayList<>();
        for (Read read : reads) {
            if (read.name.equals(name)) {
                result.add(read);
            }
        }
        return result;
    }

    @Override
    public float[] getFloatArray(String name, int[] start, int[] count, int[] stride) throws Exception {
        return (float[]) getArray(name, start, count, stride, null);
    }

    @Override
    public double[] getDoubleArray(String name, int[] start, int[] count, int[] stride) throws Exception {
        return (double[]) getArray(name, start, count, stride, null);
    }

    @Override
    public int[] getIntArray(String name, int[] start, int[] count, int[] stride) throws Exception {
        return (int[]) getArray(name, start, count, stride, null);
    }

    @Override
    public short[] getShortArray(String name, int[] start, int[] count, int[] stride) throws Exception {
        return (short[]) getArray(name, start, count, stride, null);
    }

    @Override
    public byte[] getByteArray(String name, int[] start, int[] count, int[] stride) throws Exception {
        return (byte[]) getArray(name, start, count, stride, null);
    }

    /**
     * Copies the requested hyperslab, checking that it lies inside the array,
     * as netCDF-Java's {@code Variable.read(Section)} does. The subset is
     * ignored, as {@code NetCDFFile} ignores it.
     */
    @Override
    public Object getArray(String name, int[] start, int[] count, int[] stride, Object subset) throws Exception {
        reads.add(new Read(name, start, count, stride));

        StoredArray stored = arrays.get(name);
        int rank = stored.dimLengths.length;
        if (start.length != rank || count.length != rank || stride.length != rank) {
            throw new IllegalArgumentException(name + ": rank " + rank + ", asked for " + new Read(name, start, count, stride));
        }

        int total = 1;
        for (int d = 0; d < rank; d++) {
            int lastIndex = start[d] + (count[d] - 1) * stride[d];
            boolean inside = start[d] >= 0 && count[d] > 0 && stride[d] > 0 && lastIndex < stored.dimLengths[d];
            if (!inside) {
                throw new IndexOutOfBoundsException(name + ": dimension " + d + " has length "
                    + stored.dimLengths[d] + ", asked for " + new Read(name, start, count, stride));
            }
            total *= count[d];
        }

        // How far apart consecutive indexes of each dimension are in the
        // flattened source: 1 for the last dimension, its length for the one
        // before it, and so on.
        int[] sourceStep = new int[rank];
        int step = 1;
        for (int d = rank - 1; d >= 0; d--) {
            sourceStep[d] = step;
            step *= stored.dimLengths[d];
        }

        Object result = Array.newInstance(stored.values.getClass().getComponentType(), total);

        // position[d] counts 0 .. count[d]-1 in dimension d, last dimension
        // fastest, so the output comes out in row-major order too.
        int[] position = new int[rank];
        for (int out = 0; out < total; out++) {
            int source = 0;
            for (int d = 0; d < rank; d++) {
                int index = start[d] + position[d] * stride[d];
                source += index * sourceStep[d];
            }
            Array.set(result, out, Array.get(stored.values, source));

            for (int d = rank - 1; d >= 0; d--) {
                position[d]++;
                if (position[d] < count[d]) {
                    break;
                }
                position[d] = 0;
            }
        }
        return result;
    }

    /** The array's type, or {@code null} if there is no such array (as {@code NetCDFFile} does). */
    @Override
    public DataType getArrayType(String name) {
        if (!arrays.containsKey(name)) {
            return null;
        }
        Class<?> type = arrays.get(name).values.getClass().getComponentType();
        DataType dataType;
        if (type == float.class) {
            dataType = DataType.FLOAT;
        } else if (type == double.class) {
            dataType = DataType.DOUBLE;
        } else if (type == int.class) {
            dataType = DataType.INT;
        } else if (type == short.class) {
            dataType = DataType.SHORT;
        } else {
            dataType = DataType.BYTE;
        }
        return dataType;
    }

    @Override
    public String[] getDimensionNames(String arrayName) {
        return arrays.get(arrayName).dimNames.clone();
    }

    @Override
    public int[] getDimensionLengths(String arrayName) {
        return arrays.get(arrayName).dimLengths.clone();
    }

    @Override
    public HDFArray getGlobalAttribute(String attrName) throws Exception {
        return null;
    }

    /** The attribute, or {@code null} if the array doesn't have it (as {@code NetCDFFile} does). */
    @Override
    public HDFArray getArrayAttribute(String arrayName, String attrName) throws Exception {
        return arrays.get(arrayName).attributes.get(attrName);
    }

    @Override
    public Number getAttributeValue(String path, String attrName) throws Exception {
        return null;
    }

    @Override
    public boolean hasArray(String arrayName) {
        return arrays.containsKey(arrayName);
    }

    @Override
    public void close() throws Exception {
    }
}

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

package edu.wisc.ssec.hydra.data;

import java.util.HashMap;

import visad.FlatField;

import edu.wisc.ssec.mcidasv.data.hydra.MultiDimensionSubset;

/** Reads HYDRA2 data choices in tests. */
final class DataChoiceReader {

    private DataChoiceReader() {
    }

    /**
     * The named choice's values at full resolution, whatever the data source's
     * default stride.
     *
     * @return One value per pixel, row-major (line, element).
     */
    static float[] readFullResolution(DataSource source, String choiceName) throws Exception {
        for (Object item : source.getDataChoices()) {
            DataChoice choice = (DataChoice) item;
            if (!choice.getName().equals(choiceName)) {
                continue;
            }
            // Each entry is {first, last, stride} for one dimension. getSubset
            // returns a copy, so the changed one has to be set on the choice.
            HashMap<String, double[]> subset =
                ((MultiDimensionSubset) choice.getDataSelection()).getSubset();
            for (double[] coords : subset.values()) {
                coords[2] = 1;
            }
            choice.setDataSelection(new MultiDimensionSubset(subset));

            FlatField field = (FlatField) source.getData(choice, null);
            return field.getFloats(false)[0];
        }
        throw new IllegalArgumentException("No data choice named " + choiceName);
    }
}

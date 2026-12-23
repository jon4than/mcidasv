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

import java.nio.file.Files;
import java.nio.file.Path;

/**
 * Builds small files laid out like GOES-R ABI level 2 products.
 *
 * <p>They are NcML with the values inline, since netCDF-Java can't write
 * netCDF-4 without the netCDF C library and netCDF-3 has no unsigned types.
 * {@code NetCDFFile} opens them because their names end in {@code .ncml}.
 *
 * <p>Images are (line, element), row-major. A physical value is
 * {@code count * scale_factor + add_offset}.
 */
final class AbiFixture {

    static final int LINES = 6;
    static final int ELEMENTS = 8;
    static final int SIZE = LINES * ELEMENTS;

    private final StringBuilder variables = new StringBuilder();

    AbiFixture() {
        // Scan angles of the fixed grid, in radians, from a real CONUS file.
        addCoordinate("y", "projection_y_coordinate", LINES, "-2.8e-05", "0.128226");
        addCoordinate("x", "projection_x_coordinate", ELEMENTS, "2.8e-05", "-0.101346");

        variables.append("<variable name='goes_imager_projection' type='int'>"
            + "<attribute name='grid_mapping_name' value='geostationary'/>"
            + "<attribute name='perspective_point_height' type='double' value='35786023.0'/>"
            + "<attribute name='semi_major_axis' type='double' value='6378137.0'/>"
            + "<attribute name='semi_minor_axis' type='double' value='6356752.31414'/>"
            + "<attribute name='inverse_flattening' type='double' value='298.2572221'/>"
            + "<attribute name='longitude_of_projection_origin' type='double' value='-75.0'/>"
            + "<attribute name='sweep_angle_axis' value='x'/>"
            + "<values>0</values></variable>\n");
    }

    /** Counts {@code first, first + 1, ...}, one per pixel. */
    static int[] consecutiveCounts(int first) {
        int[] counts = new int[SIZE];
        for (int i = 0; i < SIZE; i++) {
            counts[i] = first + i;
        }
        return counts;
    }

    /** Adds a CMIP or MCMIP band: a signed short with {@code _Unsigned = "true"}, fill -1. */
    AbiFixture addBand(String name, float scale, float offset, int[] counts) {
        return addImage(name, "short", "-1", "0 16383", scale, offset, counts);
    }

    /** Adds a cloud product such as cloud top height: an unsigned short, fill 65535. */
    AbiFixture addCloudProduct(String name, float scale, float offset, int[] counts) {
        return addImage(name, "ushort", "65535", "0 65530", scale, offset, counts);
    }

    private AbiFixture addImage(String name, String type, String fill, String validRange,
                                float scale, float offset, int[] counts) {
        variables.append("<variable name='" + name + "' shape='y x' type='" + type + "'>"
            + "<attribute name='_FillValue' type='" + type + "' value='" + fill + "'/>"
            + "<attribute name='_Unsigned' value='true'/>"
            + "<attribute name='valid_range' type='" + type + "' value='" + validRange + "'/>"
            + "<attribute name='scale_factor' type='float' value='" + scale + "'/>"
            + "<attribute name='add_offset' type='float' value='" + offset + "'/>"
            + "<attribute name='grid_mapping' value='goes_imager_projection'/>"
            + "<values>");
        for (int count : counts) {
            variables.append(count).append(' ');
        }
        variables.append("</values></variable>\n");
        return this;
    }

    private void addCoordinate(String name, String standardName, int length, String scale, String offset) {
        variables.append("<variable name='" + name + "' shape='" + name + "' type='short'>"
            + "<attribute name='scale_factor' type='float' value='" + scale + "'/>"
            + "<attribute name='add_offset' type='float' value='" + offset + "'/>"
            + "<attribute name='units' value='rad'/>"
            + "<attribute name='standard_name' value='" + standardName + "'/>"
            + "<values>");
        for (int i = 0; i < length; i++) {
            variables.append(i).append(' ');
        }
        variables.append("</values></variable>\n");
    }

    void write(Path path) throws Exception {
        Files.writeString(path, "<netcdf xmlns='http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2'>\n"
            + "<dimension name='y' length='" + LINES + "'/>\n"
            + "<dimension name='x' length='" + ELEMENTS + "'/>\n"
            + variables + "</netcdf>\n");
    }
}

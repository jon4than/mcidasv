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
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import ucar.ma2.Array;
import ucar.ma2.DataType;
import ucar.nc2.Attribute;
import ucar.nc2.write.NetcdfFormatWriter;

/**
 * Characterization tests for {@link NetCDFFile}, written before HYDRA2's
 * version of the class replaced McV's [3158].
 *
 * <p>Each test writes a small netCDF-3 file into a temporary directory:
 * <ul>
 *   <li>{@code grid(y=4, x=5)}, float, value {@code 5 * y + x} (so the value
 *       is its own flattened index), with attributes of several types;</li>
 *   <li>{@code counts(y=4, x=5)}, short, same values;</li>
 *   <li>four record variables along the unlimited dimension {@code rec}
 *       (6 records): floats {@code a}, {@code b}, {@code c} with values
 *       {@code 100 + r}, {@code 200 + r}, {@code 300 + r} for record r, and
 *       {@code vec(rec, n=3)} with value {@code 400 + 3 * r + k}.</li>
 * </ul>
 *
 * <p>Opened directly, every variable is a plain {@code Variable}. Opened
 * through NcML with {@code addRecords="true"}, the record variables are also
 * presented as one {@code Structure} named {@code record}, which
 * {@code NetCDFFile} treats as a 2-D array of (record, member): member 0 is
 * {@code a}, 1 is {@code b}, 2 is {@code c} and 3 is {@code vec}. Structures
 * are how netCDF-java presents HDF4 Vdata.
 */
class NetCDFFileTest {

    private static final int Y = 4;
    private static final int X = 5;
    private static final int RECORDS = 6;
    private static final int VEC_LENGTH = 3;

    /** Index of each record variable among the {@code record} structure's members. */
    private static final int MEMBER_A = 0;
    private static final int MEMBER_VEC = 3;
    private static final int MEMBERS = 4;

    @TempDir
    Path dir;

    private Path ncPath;
    private Path ncmlPath;
    private NetCDFFile file;

    @BeforeEach
    void writeFixture() throws Exception {
        ncPath = dir.resolve("fixture.nc");
        NetcdfFormatWriter.Builder builder = NetcdfFormatWriter.createNewNetcdf3(ncPath.toString());
        builder.addUnlimitedDimension("rec");
        builder.addDimension("y", Y);
        builder.addDimension("x", X);
        builder.addDimension("n", VEC_LENGTH);
        builder.addAttribute(new Attribute("title", "fixture"));
        builder.addVariable("grid", DataType.FLOAT, "y x")
            .addAttribute(new Attribute("units", "K"))
            .addAttribute(new Attribute("scale_factor", 0.5f))
            .addAttribute(new Attribute("add_offset", 2.0))
            .addAttribute(new Attribute("_FillValue", -1.0f))
            .addAttribute(Attribute.builder("valid_range")
                .setValues(Array.factory(DataType.SHORT, new int[] {2}, new short[] {0, 300})).build())
            .addAttribute(new Attribute("flag", 7))
            .addAttribute(Attribute.builder("flag_bytes")
                .setValues(Array.factory(DataType.BYTE, new int[] {2}, new byte[] {1, 2})).build());
        builder.addVariable("counts", DataType.SHORT, "y x");
        builder.addVariable("a", DataType.FLOAT, "rec");
        builder.addVariable("b", DataType.FLOAT, "rec");
        builder.addVariable("c", DataType.FLOAT, "rec");
        builder.addVariable("vec", DataType.FLOAT, "rec n");

        try (NetcdfFormatWriter writer = builder.build()) {
            // grid and counts hold their own flattened index, 5 * y + x.
            float[] gridValues = new float[Y * X];
            short[] countValues = new short[Y * X];
            for (int i = 0; i < Y * X; i++) {
                gridValues[i] = i;
                countValues[i] = (short) i;
            }
            writer.write("grid", Array.factory(DataType.FLOAT, new int[] {Y, X}, gridValues));
            writer.write("counts", Array.factory(DataType.SHORT, new int[] {Y, X}, countValues));

            int[] firstRecord = {0};
            writer.write("a", firstRecord, Array.factory(DataType.FLOAT, new int[] {RECORDS}, recordValues(100)));
            writer.write("b", firstRecord, Array.factory(DataType.FLOAT, new int[] {RECORDS}, recordValues(200)));
            writer.write("c", firstRecord, Array.factory(DataType.FLOAT, new int[] {RECORDS}, recordValues(300)));

            // vec holds 400 + 3 * r + k for record r and element k, so it is
            // 400 plus its own flattened index.
            float[] vecValues = new float[RECORDS * VEC_LENGTH];
            for (int i = 0; i < vecValues.length; i++) {
                vecValues[i] = 400 + i;
            }
            writer.write("vec", new int[] {0, 0},
                Array.factory(DataType.FLOAT, new int[] {RECORDS, VEC_LENGTH}, vecValues));
        }

        ncmlPath = dir.resolve("records.ncml");
        String ncml = "<netcdf xmlns=\"http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2\""
            + " location=\"" + ncPath.toUri() + "\" addRecords=\"true\"/>";
        Files.writeString(ncmlPath, ncml);
    }

    /** {@code base + r} for each record r. */
    private static float[] recordValues(float base) {
        float[] values = new float[RECORDS];
        for (int r = 0; r < RECORDS; r++) {
            values[r] = base + r;
        }
        return values;
    }

    @AfterEach
    void closeFile() throws Exception {
        if (file != null) {
            file.close();
        }
    }

    private NetCDFFile openPlain() throws Exception {
        file = new NetCDFFile(ncPath.toString());
        return file;
    }

    private NetCDFFile openWithRecords() throws Exception {
        file = new NetCDFFile(ncmlPath.toString());
        return file;
    }

    // ---- plain variables ----

    @Test
    void variablesAreDescribedByTheirDimensions() throws Exception {
        NetCDFFile reader = openPlain();

        assertTrue(reader.hasArray("grid"));
        assertFalse(reader.hasArray("nosuch"));
        assertArrayEquals(new String[] {"y", "x"}, reader.getDimensionNames("grid"));
        assertArrayEquals(new int[] {Y, X}, reader.getDimensionLengths("grid"));
        assertEquals("K", reader.getArrayUnitString("grid"));
        assertNull(reader.getArrayUnitString("counts"));
        assertEquals(DataType.FLOAT, reader.getArrayType("grid"));
        assertEquals(DataType.SHORT, reader.getArrayType("counts"));
    }

    @Test
    void dimensionsAreLookedUpByName() throws Exception {
        NetCDFFile reader = openPlain();

        assertTrue(reader.hasDimension("x"));
        assertFalse(reader.hasDimension("nosuch"));
        assertEquals(X, reader.getDimensionLength("x"));
        assertEquals(-1, reader.getDimensionLength("nosuch"));
    }

    @Test
    void readUsesStartCountAndStride() throws Exception {
        NetCDFFile reader = openPlain();

        // Lines 1 and 3, elements 0, 2 and 4: values 5 * y + x.
        float[] values = reader.getFloatArray("grid", new int[] {1, 0}, new int[] {2, 3}, new int[] {2, 2});

        assertArrayEquals(new float[] {5, 7, 9, 15, 17, 19}, values);
    }

    @Test
    void typedReadsReturnTheVariablesValues() throws Exception {
        NetCDFFile reader = openPlain();
        int[] start = {2, 1};
        int[] count = {1, 3};
        int[] stride = {1, 1};

        assertArrayEquals(new short[] {11, 12, 13}, reader.getShortArray("counts", start, count, stride));
        // getArray returns a Java array of the variable's own type.
        Object untyped = reader.getArray("counts", start, count, stride, null);
        assertInstanceOf(short[].class, untyped);
        assertArrayEquals(new short[] {11, 12, 13}, (short[]) untyped);
    }

    // ---- attributes ----

    @Test
    void numericAttributesAreReturnedWithTheirType() throws Exception {
        NetCDFFile reader = openPlain();

        HDFArray scale = reader.getArrayAttribute("grid", "scale_factor");
        assertArrayEquals(new float[] {0.5f}, (float[]) scale.getArray());

        HDFArray offset = reader.getArrayAttribute("grid", "add_offset");
        assertArrayEquals(new double[] {2.0}, (double[]) offset.getArray());

        HDFArray range = reader.getArrayAttribute("grid", "valid_range");
        assertArrayEquals(new short[] {0, 300}, (short[]) range.getArray());

        HDFArray flag = reader.getArrayAttribute("grid", "flag");
        assertArrayEquals(new int[] {7}, (int[]) flag.getArray());
    }

    @Test
    void missingAttributeIsNull() throws Exception {
        NetCDFFile reader = openPlain();

        assertNull(reader.getArrayAttribute("grid", "nosuch"));
    }

    @Test
    void attributeOfMissingVariableIsNull() throws Exception {
        NetCDFFile reader = openPlain();

        // Same answer as for a missing attribute, rather than an exception.
        assertNull(reader.getArrayAttribute("nosuch", "units"));
    }

    @Test
    void textAttributeIsReturnedAsStrings() throws Exception {
        NetCDFFile reader = openPlain();

        HDFArray units = reader.getArrayAttribute("grid", "units");

        assertArrayEquals(new String[] {"K"}, (String[]) units.getArray());
    }

    @Test
    void byteAttributeIsReturned() throws Exception {
        NetCDFFile reader = openPlain();

        HDFArray flags = reader.getArrayAttribute("grid", "flag_bytes");

        assertArrayEquals(new byte[] {1, 2}, (byte[]) flags.getArray());
    }

    @Test
    void globalAttributeIsReturned() throws Exception {
        NetCDFFile reader = openPlain();

        HDFArray title = reader.getGlobalAttribute("title");

        assertArrayEquals(new String[] {"fixture"}, (String[]) title.getArray());
        assertNull(reader.getGlobalAttribute("nosuch"));
    }

    @Test
    void groupAttributeValueIsLookedUpByPath() throws Exception {
        // netCDF-3 has no groups, so this file is NcML alone. HYDRA2 reads
        // AIRS start times this way ("L1B_AIRS_Science/Swath_Attributes").
        Path groups = dir.resolve("groups.ncml");
        Files.writeString(groups, "<netcdf xmlns=\"http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2\">"
            + "<group name=\"science\"><group name=\"attributes\">"
            + "<attribute name=\"start_year\" type=\"int\" value=\"2026\"/>"
            + "</group></group></netcdf>");
        file = new NetCDFFile(groups.toString());

        Number year = file.getAttributeValue("science/attributes", "start_year");

        assertEquals(2026, year.intValue());
    }

    // ---- union of two files ----

    @Test
    void unionHasTheVariablesOfBothFiles() throws Exception {
        // A second file with a geolocation-like variable, as for the AVHRR
        // and MAS products whose geolocation is in a separate file.
        Path otherPath = dir.resolve("other.nc");
        NetcdfFormatWriter.Builder builder = NetcdfFormatWriter.createNewNetcdf3(otherPath.toString());
        builder.addDimension("y", Y);
        builder.addDimension("x", X);
        builder.addVariable("lat", DataType.FLOAT, "y x");
        try (NetcdfFormatWriter writer = builder.build()) {
            float[] lats = new float[Y * X];
            for (int i = 0; i < lats.length; i++) {
                lats[i] = 30 + i;
            }
            writer.write("lat", Array.factory(DataType.FLOAT, new int[] {Y, X}, lats));
        }

        file = NetCDFFile.makeUnion(ncPath.toString(), otherPath.toString());

        assertTrue(file.hasArray("grid"));
        assertTrue(file.hasArray("lat"));
        float[] lats = file.getFloatArray("lat", new int[] {1, 0}, new int[] {1, 2}, new int[] {1, 1});
        assertArrayEquals(new float[] {35, 36}, lats);
    }

    // ---- structures (netCDF-3 records through NcML addRecords) ----

    @Test
    void structureIsPresentedAsRecordsByMembers() throws Exception {
        NetCDFFile reader = openWithRecords();

        assertTrue(reader.hasArray("record"));
        assertArrayEquals(new int[] {RECORDS, MEMBERS}, reader.getDimensionLengths("record"));
        assertArrayEquals(new String[] {"dim0", "dim1"}, reader.getDimensionNames("record"));
        assertEquals(DataType.STRUCTURE, reader.getArrayType("record"));
    }

    @Test
    void structureReadTakesMembersOfEachRecord() throws Exception {
        NetCDFFile reader = openWithRecords();

        // Records 1 and 2, members a, b, c.
        float[] values = reader.getFloatArray("record",
            new int[] {1, MEMBER_A}, new int[] {2, 3}, new int[] {1, 1});

        assertArrayEquals(new float[] {101, 201, 301, 102, 202, 302}, values);
    }

    @Test
    void structureMemberWithSeveralValuesGivesAllItsValues() throws Exception {
        NetCDFFile reader = openWithRecords();

        // Record 1 of vec holds 403, 404, 405. McV's NetCDFFile returned only
        // the first; HYDRA2's returns the member's whole array.
        float[] values = reader.getFloatArray("record",
            new int[] {1, MEMBER_VEC}, new int[] {1, 1}, new int[] {1, 1});

        assertArrayEquals(new float[] {403, 404, 405}, values);
    }

    @Test
    void structureReadOfSeveralValuesTakesTheFirstValueOfAnArrayMember() throws Exception {
        NetCDFFile reader = openWithRecords();

        // Records 0 to 2, members c and vec. vec's first value in record r is
        // 400 + 3 * r.
        int memberC = 2;
        float[] values = reader.getFloatArray("record",
            new int[] {0, memberC}, new int[] {3, 2}, new int[] {1, 1});

        assertArrayEquals(new float[] {300, 400, 301, 403, 302, 406}, values);
    }

    @Test
    void structureReadHonorsStride() throws Exception {
        NetCDFFile reader = openWithRecords();

        // Records 0, 2 and 4, members a and c.
        float[] values = reader.getFloatArray("record",
            new int[] {0, MEMBER_A}, new int[] {3, 2}, new int[] {2, 2});

        assertArrayEquals(new float[] {100, 300, 102, 302, 104, 304}, values);
    }
}

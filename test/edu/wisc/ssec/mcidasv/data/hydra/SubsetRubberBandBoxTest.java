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
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

import edu.wisc.ssec.mcidasv.data.GeoSubsetRubberBandBox;
import visad.CartesianProductCoordinateSystem;
import visad.CoordinateSystem;
import visad.Display;
import visad.FlatField;
import visad.FunctionType;
import visad.IdentityCoordinateSystem;
import visad.InverseLinearScaledCS;
import visad.Linear2DSet;
import visad.RealTupleType;
import visad.RealType;
import visad.VisADException;

/**
 * Characterization tests for {@link SubsetRubberBandBox}, the box drawn on a preview or scatter image to pick a
 * region, and its {@code DataToDisplayCoordinateSystem}. They run without a display: the box only needs its data and
 * the display's coordinate system to be built.
 */
class SubsetRubberBandBoxTest {

    private static final float TOLERANCE = 1.0e-5f;

    /**
     * A field on a 100 x 50 grid: dimension 0 runs over 0 to 99, dimension 1 over 0 to 49. The domain has no
     * coordinate system, so the box falls back to a {@code GridCoordinateSystem}.
     */
    private static FlatField gridField() throws Exception {
        RealTupleType domain = new RealTupleType(RealType.getRealType("srbb_test_dim0"),
                                                 RealType.getRealType("srbb_test_dim1"));
        Linear2DSet set = new Linear2DSet(domain, 0, 99, 100, 0, 49, 50);
        FunctionType type = new FunctionType(domain, RealType.getRealType("srbb_test_value"));
        return new FlatField(type, set);
    }

    /** The 100 x 50 grid of {@link #gridField()}, but with {@code dataCS} as the domain's coordinate system. */
    private static FlatField fieldWithCS(String prefix, CoordinateSystem dataCS) throws Exception {
        RealTupleType domain = new RealTupleType(new RealType[] {RealType.getRealType(prefix + "_dim0"),
                                                                 RealType.getRealType(prefix + "_dim1")},
                                                 dataCS, null);
        Linear2DSet set = new Linear2DSet(domain, 0, 99, 100, 0, 49, 50);
        FunctionType type = new FunctionType(domain, RealType.getRealType(prefix + "_value"));
        return new FlatField(type, set);
    }

    /** A field whose domain is earth coordinates themselves, in the given order. */
    private static FlatField earthField(RealTupleType domain) throws Exception {
        Linear2DSet set = new Linear2DSet(domain, 0, 10, 11, 0, 10, 11);
        return new FlatField(new FunctionType(domain, RealType.getRealType("srbb_test_earth_value")), set);
    }

    /** Stands in for the map display's coordinate system: see {@link TestDisplayCS}. */
    private static CoordinateSystem displayCS() throws VisADException {
        return new TestDisplayCS();
    }

    @Test
    void maximaAreTheDomainsLastLineAndElement() throws Exception {
        SubsetRubberBandBox box = new SubsetRubberBandBox(false, gridField(), displayCS(), 1);

        // "line" is dimension 0 and "element" dimension 1; PreviewSelection clamps the box to these ([1470])
        assertEquals(99, box.getLineMax());
        assertEquals(49, box.getElemMax());
    }

    @Test
    void boundsAreInDomainOrderLineThenElement() throws Exception {
        SubsetRubberBandBox box = new SubsetRubberBandBox(true, gridField(), displayCS(), 1, false);

        RealTupleType boundsType = ((visad.SetType) box.getBounds().getType()).getDomain();
        String first = ((RealType) boundsType.getComponent(0)).getName();
        String second = ((RealType) boundsType.getComponent(1)).getName();

        assertTrue(first.startsWith("line_"), first);
        assertTrue(second.startsWith("elem_"), second);
    }

    /** HYDRA2's constructors name dimension 0 "elem"; the order of the bounds is the same. */
    @Test
    void hydraConstructorsNameDimensionZeroElement() throws Exception {
        SubsetRubberBandBox box = new SubsetRubberBandBox(gridField(), displayCS(), 0, false);

        RealTupleType boundsType = ((visad.SetType) box.getBounds().getType()).getDomain();
        String first = ((RealType) boundsType.getComponent(0)).getName();

        assertTrue(first.startsWith("elem_"), first);
        assertEquals(99, box.getLineMax());
        assertEquals(49, box.getElemMax());
    }

    /**
     * When the display is in the data's own projection, HYDRA2's constructors map the box straight to the display
     * (DataToDisplayCoordinateSystemInv) instead of through latitude and longitude.
     */
    @Test
    void hydraConstructorsUseTheInversePathInTheDataProjection() throws Exception {
        TestGridCS dataCS = new TestGridCS(false);
        FlatField field = fieldWithCS("srbb_test_inv", dataCS);

        SubsetRubberBandBox inDataProjection = new SubsetRubberBandBox(field, new TestInverseDisplayCS(dataCS), 0, false);
        SubsetRubberBandBox inOtherProjection =
            new SubsetRubberBandBox(field, new TestInverseDisplayCS(new TestGridCS(true)), 0, false);

        assertInstanceOf(DataToDisplayCoordinateSystemInv.class, inDataProjection.getDataToDisplayCS());
        assertInstanceOf(DataToDisplayCoordinateSystem.class, inOtherProjection.getDataToDisplayCS());
    }

    /** McV's constructors (the ADDE Region tab, HYDRA previews, scatter boxes) always go through latitude and longitude. */
    @Test
    void mcvConstructorsNeverUseTheInversePath() throws Exception {
        TestGridCS dataCS = new TestGridCS(false);
        FlatField field = fieldWithCS("srbb_test_mcv", dataCS);

        SubsetRubberBandBox box = new SubsetRubberBandBox(false, field, new TestInverseDisplayCS(dataCS), 1, false);
        GeoSubsetRubberBandBox geoBox = new GeoSubsetRubberBandBox(false, field, new TestInverseDisplayCS(dataCS), 1);

        assertInstanceOf(DataToDisplayCoordinateSystem.class, box.getDataToDisplayCS());
        assertInstanceOf(DataToDisplayCoordinateSystem.class, ((SubsetRubberBandBox) geoBox).getDataToDisplayCS());
    }

    @Test
    void latLonOrderComesFromTheDomainOrItsReference() throws Exception {
        assertTrue(SubsetRubberBandBox.isLatLonOrder(earthField(RealTupleType.LatitudeLongitudeTuple)));
        assertFalse(SubsetRubberBandBox.isLatLonOrder(earthField(RealTupleType.SpatialEarth2DTuple)));
        assertTrue(SubsetRubberBandBox.isLatLonOrder(fieldWithCS("srbb_test_ll", new TestGridCS(true))));
        assertFalse(SubsetRubberBandBox.isLatLonOrder(fieldWithCS("srbb_test_lonlat", new TestGridCS(false))));
        // HYDRA2's threw a NullPointerException for a domain without a coordinate system
        assertFalse(SubsetRubberBandBox.isLatLonOrder(gridField()));
    }

    /** The ADDE chooser's Region tab subclasses the box; boxes made before it must not break it. */
    @Test
    void geoBoxStillBuildsAfterOtherBoxes() throws Exception {
        new SubsetRubberBandBox(false, gridField(), displayCS(), 1);
        new SubsetRubberBandBox(false, gridField(), displayCS(), 1, false);

        GeoSubsetRubberBandBox geoBox = new GeoSubsetRubberBandBox(false, gridField(), displayCS(), 1);

        assertEquals(99, geoBox.getLineMax());
        assertEquals(49, geoBox.getElemMax());
    }

    /**
     * The same geography, described by a data coordinate system with a longitude, latitude reference and by one with
     * a latitude, longitude reference ({@code isLL}), lands on the same display position.
     */
    @Test
    void latLonOrderGivesTheSameDisplayPosition() throws Exception {
        CoordinateSystem lonLatOrder = withAltitude(new TestGridCS(false));
        CoordinateSystem latLonOrder = withAltitude(new TestGridCS(true));
        CoordinateSystem fromLonLat = new DataToDisplayCoordinateSystem(false, lonLatOrder, displayCS());
        CoordinateSystem fromLatLon = new DataToDisplayCoordinateSystem(true, latLonOrder, displayCS());

        // grid point (10, 20) is at longitude -100 + 0.5 * 10 = -95 and latitude 30 + 0.25 * 20 = 35
        double[][] gridPoint = {{10}, {20}, {0}};
        double[][] expected = {{-0.95}, {0.35}, {0}};

        assertDisplayEquals(expected, fromLonLat.toReference(copy(gridPoint)));
        assertDisplayEquals(expected, fromLatLon.toReference(copy(gridPoint)));
    }

    @Test
    void fromReferenceUndoesToReference() throws Exception {
        for (boolean isLL : new boolean[] {false, true}) {
            CoordinateSystem cs = new DataToDisplayCoordinateSystem(isLL, withAltitude(new TestGridCS(isLL)), displayCS());
            float[][] gridPoints = {{10, 0, 99}, {20, 0, 49}, {0, 0, 0}};

            float[][] display = cs.toReference(copy(gridPoints));
            float[][] back = cs.fromReference(display);

            for (int i = 0; i < 2; i++) {
                assertArrayEquals(gridPoints[i], back[i], 1.0e-3f, "isLL " + isLL + ", component " + i);
            }
        }
    }

    /** The data coordinate system with a pass-through third component, as the box builds it. */
    private static CoordinateSystem withAltitude(CoordinateSystem dataCS) throws VisADException {
        IdentityCoordinateSystem altitude =
            new IdentityCoordinateSystem(new RealTupleType(new RealType[] {RealType.getRealType("ZZtop")}));
        return new CartesianProductCoordinateSystem(new CoordinateSystem[] {dataCS, altitude});
    }

    private static void assertDisplayEquals(double[][] expected, double[][] actual) {
        for (int i = 0; i < expected.length; i++) {
            assertArrayEquals(expected[i], actual[i], TOLERANCE, "component " + i);
        }
    }

    private static double[][] copy(double[][] values) {
        double[][] out = new double[values.length][];
        for (int i = 0; i < values.length; i++) {
            out[i] = values[i].clone();
        }
        return out;
    }

    private static float[][] copy(float[][] values) {
        float[][] out = new float[values.length][];
        for (int i = 0; i < values.length; i++) {
            out[i] = values[i].clone();
        }
        return out;
    }

    /**
     * Grid (dimension 0, dimension 1) to earth: longitude = -100 + 0.5 * d0, latitude = 30 + 0.25 * d1. With
     * {@code latLonOrder} the reference is (latitude, longitude), otherwise (longitude, latitude).
     */
    static final class TestGridCS extends CoordinateSystem {

        private final boolean latLonOrder;

        TestGridCS(boolean latLonOrder) throws VisADException {
            super(latLonOrder ? RealTupleType.LatitudeLongitudeTuple : RealTupleType.SpatialEarth2DTuple, null);
            this.latLonOrder = latLonOrder;
        }

        @Override public double[][] toReference(double[][] grid) {
            int n = grid[0].length;
            double[] lon = new double[n];
            double[] lat = new double[n];
            for (int i = 0; i < n; i++) {
                lon[i] = -100 + 0.5 * grid[0][i];
                lat[i] = 30 + 0.25 * grid[1][i];
            }
            double[][] earth;
            if (latLonOrder) {
                earth = new double[][] {lat, lon};
            } else {
                earth = new double[][] {lon, lat};
            }
            return earth;
        }

        @Override public double[][] fromReference(double[][] earth) {
            double[] lon = latLonOrder ? earth[1] : earth[0];
            double[] lat = latLonOrder ? earth[0] : earth[1];
            int n = lon.length;
            double[][] grid = new double[2][n];
            for (int i = 0; i < n; i++) {
                grid[0][i] = (lon[i] + 100) / 0.5;
                grid[1][i] = (lat[i] - 30) / 0.25;
            }
            return grid;
        }

        @Override public boolean equals(Object obj) {
            return (obj instanceof TestGridCS) && (((TestGridCS) obj).latLonOrder == latLonOrder);
        }
    }

    /**
     * (latitude, longitude, altitude) to display (x, y, z): x = longitude / 100, y = latitude / 100, z = altitude.
     * The map display's coordinate system takes latitude first, like this one.
     */
    static class TestDisplayCS extends CoordinateSystem {

        TestDisplayCS() throws VisADException {
            super(Display.DisplaySpatialCartesianTuple, null);
        }

        @Override public double[][] toReference(double[][] latLonAlt) {
            int n = latLonAlt[0].length;
            double[][] xyz = new double[3][n];
            for (int i = 0; i < n; i++) {
                xyz[0][i] = latLonAlt[1][i] / 100;
                xyz[1][i] = latLonAlt[0][i] / 100;
                xyz[2][i] = latLonAlt[2][i];
            }
            return xyz;
        }

        @Override public double[][] fromReference(double[][] xyz) {
            int n = xyz[0].length;
            double[][] latLonAlt = new double[3][n];
            for (int i = 0; i < n; i++) {
                latLonAlt[0][i] = xyz[1][i] * 100;
                latLonAlt[1][i] = xyz[0][i] * 100;
                latLonAlt[2][i] = xyz[2][i];
            }
            return latLonAlt;
        }

        @Override public boolean equals(Object obj) {
            return obj instanceof TestDisplayCS;
        }
    }

    /**
     * A display coordinate system that says which map projection it shows, like {@code MapProjectionDisplay}'s
     * {@code MapProjection3DAdapter}. Only {@link #getInvertedCoordinateSystem()} matters to the box.
     */
    static final class TestInverseDisplayCS extends TestDisplayCS implements InverseLinearScaledCS {

        private final CoordinateSystem projection;

        TestInverseDisplayCS(CoordinateSystem projection) throws VisADException {
            this.projection = projection;
        }

        @Override public double[] getScale() {
            return new double[] {1, 1};
        }

        @Override public double[] getOffset() {
            return new double[] {0, 0};
        }

        @Override public CoordinateSystem getInvertedCoordinateSystem() {
            return projection;
        }
    }
}

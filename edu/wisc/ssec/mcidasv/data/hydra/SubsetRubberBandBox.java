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

// McIDAS-V [3158] start: no edu.wisc.ssec.hydra.Hydra import (see isLatLonOrder), explicit imports, SLF4J logging
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import ucar.visad.display.Displayable;
import ucar.visad.display.LineDrawing;

import visad.CartesianProductCoordinateSystem;
import visad.CoordinateSystem;
import visad.DataRenderer;
import visad.Display;
import visad.DisplayRealType;
import visad.DisplayTupleType;
import visad.FlatField;
import visad.FunctionType;
import visad.GridCoordinateSystem;
import visad.Gridded2DSet;
import visad.Gridded3DSet;
import visad.GriddedSet;
import visad.IdentityCoordinateSystem;
import visad.InverseLinearScaledCS;
import visad.RealTupleType;
import visad.RealType;
import visad.ScalarMap;
import visad.VisADException;
// McIDAS-V [3158] end

import java.rmi.RemoteException;

import visad.georef.MapProjection;


public class SubsetRubberBandBox extends LineDrawing {

    private static final Logger logger = LoggerFactory.getLogger(SubsetRubberBandBox.class); // McIDAS-V [3158]

    /**
     * x type for the box
     */
    private RealType xType;

    /**
     * y type for the box
     */
    private RealType yType;

    /**
     * renderer
     */
    private MyRubberBandBoxRendererJ3D rubberBandBox;

    /**
     * bounds defined by the rubber band box
     */
    private Gridded2DSet bounds;

    /**
     * mouse event mask
     */
    private int mask;

    private FlatField data;
    private boolean isLL;
    private boolean lastBoxOn;

    private CoordinateSystem dataCS;

    private CoordinateSystem displayCS;

    private static int count = 0;

    ScalarMap elemMap;
    ScalarMap lineMap;

    private boolean flipY = false;
    private boolean flipX = false;

    // McIDAS-V [3158] start: McV's box maxima ([1470]), and the coordinate system the box was built with (for tests)
    /** Last index of the data's domain along dimension 0, which McV's callers call "line". */
    private int lineMax = -1;

    /** Last index of the data's domain along dimension 1, which McV's callers call "element". */
    private int elemMax = -1;

    private CoordinateSystem dataToDisplayCS;
    // McIDAS-V [3158] end

    /**
     * Construct a RubberBandBox using xType as the X coordinate and
     * yType as the Y coordinate of the box.
     *
     * @param xType RealType of the X coordinate of the box
     * @param yType RealType of the Y coordinate of the box
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    public SubsetRubberBandBox(FlatField data, CoordinateSystem displayCS)
            throws VisADException, RemoteException {
        this(data, displayCS, 0);
    }

    public SubsetRubberBandBox(FlatField data, CoordinateSystem displayCS, int mask)
            throws VisADException, RemoteException {
        this(data, displayCS, mask, true);
    }

    /**
     * Construct a RubberBandBox using xType as the X coordinate and
     * yType as the Y coordinate of the box.
     *
     * @param xType RealType of the X coordinate of the box
     * @param yType RealType of the Y coordinate of the box
     * @param mask  key mask to use for rubberbanding
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    public SubsetRubberBandBox(FlatField data, CoordinateSystem displayCS, int mask, boolean lastBoxOn)
            throws VisADException, RemoteException {
        // McIDAS-V [3158]: HYDRA2's behavior, with the lat/lon order worked out here instead of in Hydra
        this(isLatLonOrder(data), data, displayCS, mask, lastBoxOn, true);
    }

    // McIDAS-V [3158] start: McV's constructors, which take the lat/lon order from the caller and keep McV's behavior
    /**
     * Construct a box for McV's previews and scatter displays, which give the lat/lon order themselves.
     *
     * @param isLL      whether the data's coordinate system has a (latitude, longitude) reference
     * @param data      the image the box is drawn on
     * @param displayCS the display's coordinate system
     * @param mask      key mask to use for rubberbanding
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    public SubsetRubberBandBox(boolean isLL, FlatField data, CoordinateSystem displayCS, int mask)
            throws VisADException, RemoteException {
        this(isLL, data, displayCS, mask, true);
    }

    /**
     * Construct a box for McV's previews and scatter displays, and for {@code GeoSubsetRubberBandBox}.
     *
     * <p>Unlike HYDRA2's constructors, these always go through latitude and longitude to the display (never the
     * inverse path for a display in the data's own projection), ignore {@code MapProjection} flips, and name
     * dimension 0 "line" and dimension 1 "element". {@code GeoSubsetRubberBandBox} builds its own scalar maps on the
     * same {@code line_N} and {@code elem_N} types after this constructor, so they must agree with these.</p>
     *
     * @param isLL      whether the data's coordinate system has a (latitude, longitude) reference
     * @param data      the image the box is drawn on
     * @param displayCS the display's coordinate system
     * @param mask      key mask to use for rubberbanding
     * @param lastBoxOn whether the last box stays drawn
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    public SubsetRubberBandBox(boolean isLL, FlatField data, CoordinateSystem displayCS, int mask, boolean lastBoxOn)
            throws VisADException, RemoteException {
        this(isLL, data, displayCS, mask, lastBoxOn, false);
    }

    /**
     * HYDRA2's constructor body, shared by both kinds of constructor.
     *
     * @param hydraBehavior true for HYDRA2's behavior (inverse path, flips, dimension 0 named "elem"), false for
     *                      McV's (see the public constructor that takes {@code isLL} and {@code lastBoxOn})
     */
    private SubsetRubberBandBox(boolean isLL, FlatField data, CoordinateSystem displayCS, int mask,
                                boolean lastBoxOn, boolean hydraBehavior)
            throws VisADException, RemoteException {
        super("Subset Rubber Band Box");

        this.data = data;
        this.displayCS = displayCS;
        this.isLL = isLL;
        this.lastBoxOn = lastBoxOn;
        // McIDAS-V [3158] end

        boolean inverseCS = false;

        RealTupleType rtype = ((FunctionType) data.getType()).getDomain();
        dataCS = rtype.getCoordinateSystem();
        if (dataCS == null) {
            dataCS = new GridCoordinateSystem((GriddedSet) data.getDomainSet());
        } else if (hydraBehavior && (dataCS instanceof MapProjection)) { // McIDAS-V [3158]: HYDRA2's only
            flipX = ((MapProjection) dataCS).getFlipX();
            flipY = ((MapProjection) dataCS).getFlipY();
        }

        if (hydraBehavior && (displayCS instanceof InverseLinearScaledCS)) { // McIDAS-V [3158]: HYDRA2's only
            inverseCS = ((InverseLinearScaledCS) displayCS).getInvertedCoordinateSystem().equals(dataCS);
        }

        IdentityCoordinateSystem iCS =
                new IdentityCoordinateSystem(
                        new RealTupleType(new RealType[]{RealType.getRealType("ZZtop")}));

        CoordinateSystem cs =
                new CartesianProductCoordinateSystem(new CoordinateSystem[]{dataCS, iCS});


        DisplayRealType displayLineType;
        DisplayRealType displayElemType;

        if (!inverseCS) {
            displayLineType = new DisplayRealType("displayLine_" + count, true, 0.0, 10000.0, 0.0, null);
            displayElemType = new DisplayRealType("displayElem_" + count, true, 0.0, 10000.0, 0.0, null);
        } else {
            displayLineType = new DisplayRealType("displayLine_" + count, true, -1.0, 1.0, 0.0, null);
            displayElemType = new DisplayRealType("displayElem_" + count, true, -1.0, 1.0, 0.0, null);
        }
        DisplayRealType displayAltType = new DisplayRealType("displayAlt_" + count, true, -1.0, 1.0, 0.0, null);

        RealType elemType = RealType.getRealType("elem_" + count);
        RealType lineType = RealType.getRealType("line_" + count);
        // McIDAS-V [3158] start: McV names dimension 0 "line"; HYDRA2 names it "elem"
        if (hydraBehavior) {
            this.xType = elemType;
            this.yType = lineType;
        } else {
            this.xType = lineType;
            this.yType = elemType;
        }
        // McIDAS-V [3158] end
        this.mask = mask;
        bounds = new Gridded2DSet(new RealTupleType(xType, yType), null, 1);

        elemMap = new ScalarMap(elemType, displayElemType);
        lineMap = new ScalarMap(lineType, displayLineType);
        GriddedSet domainSet = (GriddedSet) data.getDomainSet();
        float[] low = domainSet.getLow();
        float[] hi = domainSet.getHi();

        // McIDAS-V [3158] start: McV's maxima, and McV's ranges (line is dimension 0, element dimension 1)
        logger.trace("{}: element range: {} to {}", hashCode(), low[1], hi[1]);
        logger.trace("{}: line range: {} to {}", hashCode(), low[0], hi[0]);
        lineMax = (int) hi[0];
        elemMax = (int) hi[1];

        if (!hydraBehavior) {
            elemMap.setRange(low[1], hi[1]);
            lineMap.setRange(low[0], hi[0]);
        } else {
        // McIDAS-V [3158] end
        elemMap.setRange(low[0], hi[0]);
        if (!flipY) {
            lineMap.setRange(low[1], hi[1]);
        } else {
            lineMap.setRange(hi[1], low[1]);
        }
        } // McIDAS-V [3158]

        CoordinateSystem new_cs;

        if (!inverseCS) {
            new_cs = new DataToDisplayCoordinateSystem(isLL, cs, displayCS);
        } else {
            new_cs = new DataToDisplayCoordinateSystemInv(lineMap, elemMap, flipY, flipX);
        }

        // McIDAS-V [3158] start: display components in the same order as the domain (McV: line first)
        dataToDisplayCS = new_cs;
        if (!hydraBehavior) {
            DisplayTupleType dtt = new DisplayTupleType(new DisplayRealType[]{displayLineType, displayElemType, displayAltType}, new_cs);
        } else {
        // McIDAS-V [3158] end
        DisplayTupleType dtt = new DisplayTupleType(new DisplayRealType[]{displayElemType, displayLineType, displayAltType}, new_cs);
        } // McIDAS-V [3158]

        addScalarMap(elemMap);
        addScalarMap(lineMap);

        setData(bounds);
        count += 1;
    }

    /**
     * Constructor for creating a RubberBandBox from another instance
     *
     * @param that other instance
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    protected SubsetRubberBandBox(SubsetRubberBandBox that)
            throws VisADException, RemoteException {

        super(that);

        this.xType = that.xType;
        this.yType = that.yType;
        this.bounds = that.bounds;
    }

    /**
     * Invoked when box mouse is released. Subclasses should invoke
     * super.dataChange() to ensure the the bounds are set.
     *
     * @throws RemoteException
     * @throws VisADException
     */
    protected void dataChange() throws VisADException, RemoteException {
        bounds = (Gridded2DSet) getData();
        // McIDAS-V [3158] start: tell listeners, once the box has corners
        float[] highs = bounds.getHi();
        float[] lows = bounds.getLow();
        if (highs != null && lows != null) super.dataChange();
        // McIDAS-V [3158] end
    }

    /**
     * Return the bounds of the RubberBandBox.  The Gridded2DSet that
     * is returned contains the opposite (starting and ending) corners
     * of the box.
     *
     * @return set containing the opposite corners of the box.
     */
    public Gridded2DSet getBounds() {
        return bounds;
    }

    // McIDAS-V [3158] start: McV's box maxima ([1470]), the lat/lon order helper, and an accessor for tests
    /**
     * @return the last index of the data's domain along dimension 1 ("element" in McV's callers)
     */
    public int getElemMax() {
        return elemMax;
    }

    /**
     * @return the last index of the data's domain along dimension 0 ("line" in McV's callers)
     */
    public int getLineMax() {
        return lineMax;
    }

    /**
     * Whether a field's earth coordinates come in (latitude, longitude) order: either its domain is
     * (latitude, longitude), or its domain's coordinate system has that reference. Copied from HYDRA2's
     * {@code Hydra.getIsLatLonOrder} (the same as {@code ScatterDisplay.getIsLatLon}), so the reader layer doesn't
     * depend on HYDRA2's UI; McV's copy also answers false for a domain without a coordinate system instead of
     * throwing.
     *
     * @param field the field to check
     * @return true for (latitude, longitude) order
     * @throws VisADException  VisAD error
     * @throws RemoteException Remote error
     */
    public static boolean isLatLonOrder(FlatField field) throws VisADException, RemoteException {
        boolean isLL = false;
        FunctionType fnc_type = (FunctionType) field.getType();
        RealTupleType rtt = fnc_type.getDomain();
        if (rtt.equals(RealTupleType.LatitudeLongitudeTuple)) {
            isLL = true;
        } else if (!rtt.equals(RealTupleType.SpatialEarth2DTuple)) {
            CoordinateSystem cs = rtt.getCoordinateSystem();
            if (cs != null && cs.getReference().equals(RealTupleType.LatitudeLongitudeTuple)) {
                isLL = true;
            }
        }
        return isLL;
    }

    /**
     * @return the coordinate system from the box's coordinates to the display: a {@code DataToDisplayCoordinateSystem},
     *         or HYDRA2's {@code DataToDisplayCoordinateSystemInv} when the display is in the data's own projection
     */
    CoordinateSystem getDataToDisplayCS() {
        return dataToDisplayCS;
    }
    // McIDAS-V [3158] end

    /**
     * Get the DataRenderer used for this displayable.
     *
     * @return RubberBandBoxRendererJ3D associated with this displayable
     */
    protected DataRenderer getDataRenderer() {
        rubberBandBox = new MyRubberBandBoxRendererJ3D(xType, yType, mask,
                mask);
        rubberBandBox.setKeepLastBoxOn(lastBoxOn);

        return rubberBandBox;
    }

    /**
     * Returns a clone of this instance suitable for another VisAD display.
     * Underlying data objects are not cloned.
     *
     * @return A semi-deep clone of this instance.
     * @throws VisADException  VisAD failure.
     * @throws RemoteException Java RMI failure.
     */
    public Displayable cloneForDisplay()
            throws RemoteException, VisADException {
        return new SubsetRubberBandBox(this);
    }

    public void setBox(SubsetRubberBandBox rbb) {
        rubberBandBox.setLastBox((MyRubberBandBoxRendererJ3D) rbb.getDataRenderer());
    }

    public Gridded3DSet getLastBox() {
        return rubberBandBox.last_box;
    }
}


class DataToDisplayCoordinateSystem extends CoordinateSystem {
    private CoordinateSystem dataCS;
    private CoordinateSystem displayCS;
    private boolean isLL;


    DataToDisplayCoordinateSystem(boolean isLL, CoordinateSystem dataCS, CoordinateSystem displayCS) throws VisADException {
        super(displayCS.getReference(), null);
        this.dataCS = dataCS;
        this.displayCS = displayCS;
        this.isLL = isLL;
    }

    public float[][] toReference(float[][] values) throws VisADException {
        float[][] new_values = dataCS.toReference(values);
        if (isLL) {
            new_values = new float[][]{new_values[1], new_values[0], new_values[2]};
        }
        new_values = displayCS.toReference(new float[][]{new_values[1], new_values[0], new_values[2]});
        return new_values;
    }

    public float[][] fromReference(float[][] values) throws VisADException {
        float[][] new_values = displayCS.fromReference(values);
        if (isLL) {
            new_values = new float[][]{new_values[1], new_values[0], new_values[2]};
        }
        new_values = dataCS.fromReference(new float[][]{new_values[1], new_values[0], new_values[2]});

        return new_values;
    }

    public double[][] toReference(double[][] values) throws VisADException {
        double[][] new_values = dataCS.toReference(values);
        if (isLL) {
            new_values = new double[][]{new_values[1], new_values[0], new_values[2]};
        }
        new_values = displayCS.toReference(new double[][]{new_values[1], new_values[0], new_values[2]});

        return new_values;
    }

    public double[][] fromReference(double[][] values) throws VisADException {
        double[][] new_values = displayCS.fromReference(values);
        if (isLL) {
            new_values = new double[][]{new_values[1], new_values[0], new_values[2]};
        }
        new_values = dataCS.fromReference(new double[][]{new_values[1], new_values[0], new_values[2]});
        return new_values;
    }

    public boolean equals(Object obj) {
        return true;
    }
}

class DataToDisplayCoordinateSystemInv extends CoordinateSystem {
    ScalarMap elemMap;
    ScalarMap lineMap;
    double[] elemRng;
    double[] lineRng;
    boolean flipX;
    boolean flipY;


    DataToDisplayCoordinateSystemInv(ScalarMap lineMap, ScalarMap elemMap, boolean flipY, boolean flipX) throws VisADException {
        super(Display.DisplaySpatialCartesianTuple, null);
        this.elemMap = elemMap;
        this.lineMap = lineMap;
        this.elemRng = elemMap.getRange();
        this.lineRng = lineMap.getRange();
        this.flipY = flipY;
        this.flipX = flipX;
    }

    public float[][] toReference(float[][] values) throws VisADException {
        float[] vals0 = elemMap.scaleValues(values[0], true);
        float[] vals1 = lineMap.scaleValues(values[1], true);
        return new float[][]{vals0, vals1, values[2]};
    }

    public float[][] fromReference(float[][] values) throws VisADException {
        float[] vals0 = elemMap.inverseScaleValues(values[0], true);
        float[] vals1 = lineMap.inverseScaleValues(values[1], true);

        // Check range to prevent drawing box (selecting coordinates) outside the data's domain
        for (int k = 0; k < vals0.length; k++) {
            float val = vals0[k];
            if (!flipX) {
                if (!(val >= elemRng[0] && val <= elemRng[1])) vals0[k] = Float.NaN;
            } else {
                if (!(val >= elemRng[1] && val <= elemRng[0])) vals0[k] = Float.NaN;
            }

            val = vals1[k];
            if (!flipY) {
                if (!(val >= lineRng[0] && val <= lineRng[1])) vals1[k] = Float.NaN;
            } else {
                if (!(val >= lineRng[1] && val <= lineRng[0])) vals1[k] = Float.NaN;
            }
        }

        return new float[][]{vals0, vals1, values[2]};
    }

    public double[][] toReference(double[][] values) throws VisADException {
        return values;
    }

    public double[][] fromReference(double[][] values) throws VisADException {
        return values;
    }

    public boolean equals(Object obj) {
        return true;
    }

}

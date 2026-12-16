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

// McIDAS-V [3158] start: extend IDV's DataSelection, not HYDRA2's empty one.
// McV's data sources store subsets under new MultiDimensionSubset() and look
// them up with MultiDimensionSubset.key, which relies on IDV's field-based
// equals(); ProfileAlongTrackControl calls setGeoSelection().
//import edu.wisc.ssec.hydra.data.DataSelection;
import ucar.unidata.data.DataSelection;
// McIDAS-V [3158] end

import java.util.HashMap;
import java.util.Hashtable; // McIDAS-V [3158]
import java.util.Iterator;
import java.util.LinkedHashMap; // McIDAS-V [3158]
import java.util.Map; // McIDAS-V [3158]


public class MultiDimensionSubset extends DataSelection {

    public static final MultiDimensionSubset key = new MultiDimensionSubset();

    // McIDAS-V [3158]: LinkedHashMap keeps the keys in the order of the map
    // given to the constructor, as McV's arrays did. background.py sets
    // strides with coords[0][2] and coords[1][2], so the order matters.
    //private final HashMap<String, double[]> coordsMap = new HashMap<>();
    private final HashMap<String, double[]> coordsMap = new LinkedHashMap<>();

    // McIDAS-V [3158] start: Keys or Coords set before the other one, while a
    // bundle is being restored; see setKeys and setCoords.
    private String[] pendingKeys = null;
    private double[][] pendingCoords = null;
    // McIDAS-V [3158] end

    public MultiDimensionSubset() {
        super();
    }

    // McIDAS-V [3158]: take any Map, since McV's callers pass Map<String, double[]>
    //public MultiDimensionSubset(HashMap<String, double[]> subset) {
    public MultiDimensionSubset(Map<String, double[]> subset) {
        super();

        Iterator<String> iter = subset.keySet().iterator();
        while (iter.hasNext()) {
            String key = iter.next();
            double[] coords = (double[]) subset.get(key);
            coordsMap.put(key, coords);
        }
    }


    public HashMap getSubset() {
        HashMap hmap = new HashMap();
        Iterator iter = coordsMap.keySet().iterator();
        while (iter.hasNext()) {
            String key = (String) iter.next();
            double[] coords = coordsMap.get(key);
            double[] new_coords = new double[coords.length];
            System.arraycopy(coords, 0, new_coords, 0, new_coords.length);
            hmap.put(key, new_coords);
        }
        return hmap;
    }


    public double[] getCoords(String key) {
        double[] dblA = new double[3];
        double[] tmp = coordsMap.get(key);
        if (tmp == null) {
            return null;
        }
        System.arraycopy(tmp, 0, dblA, 0, dblA.length);
        return dblA;
    }


    public void setCoords(String key, double[] rpl) {
        coordsMap.put(key, rpl);
    }

    public void setCoords(HashMap subset) {
        Iterator iter = subset.keySet().iterator();
        while (iter.hasNext()) {
            String key = (String) iter.next();
            double[] coords = (double[]) subset.get(key);
            double[] new_coords = new double[coords.length];
            System.arraycopy(coords, 0, new_coords, 0, new_coords.length);
            coordsMap.put(key, new_coords);
        }
    }

    // McIDAS-V [3158] start: McV's bundle and Jython API.
    // IDV's XmlEncoder saves a subset through the Coords and Keys properties
    // (a no-argument getter with a matching one-argument setter), so bundles
    // saved by McV hold them. background.py writes strides into the arrays
    // that getCoords() returns.

    public MultiDimensionSubset(double[][] coords, String[] keys) {
        super();
        setKeys(keys);
        setCoords(coords);
    }

    /**
     * @return the dimension names, in the order of {@link #getCoords()}, or
     * null if the subset is empty
     */
    public String[] getKeys() {
        if (coordsMap.isEmpty()) {
            return null;
        }
        String[] keys = coordsMap.keySet().toArray(new String[0]);
        return keys;
    }

    /**
     * @return {first, last, stride} for each dimension, in the order of
     * {@link #getKeys()}, or null if the subset is empty. These are the
     * subset's own arrays, not copies: changing them changes the subset.
     */
    public double[][] getCoords() {
        if (coordsMap.isEmpty()) {
            return null;
        }
        double[][] coords = coordsMap.values().toArray(new double[0][]);
        return coords;
    }

    /**
     * Replaces the dimension names, keeping the coordinates. A bundle may set
     * Keys before Coords; then the keys wait until the coordinates arrive.
     */
    public void setKeys(String[] keys) {
        double[][] coords = (pendingCoords != null) ? pendingCoords : getCoords();
        boolean replaced = replaceAll(keys, coords);
        if (!replaced) {
            pendingKeys = keys;
        }
    }

    /**
     * Replaces the coordinates, keeping the dimension names. A bundle may set
     * Coords before Keys; then the coordinates wait until the keys arrive.
     */
    public void setCoords(double[][] coords) {
        String[] keys = (pendingKeys != null) ? pendingKeys : getKeys();
        boolean replaced = replaceAll(keys, coords);
        if (!replaced) {
            pendingCoords = coords;
        }
    }

    /**
     * Makes the subset hold keys[i] -> coords[i] for each i, if both are
     * there and the same length.
     *
     * @return whether the subset was replaced
     */
    private boolean replaceAll(String[] keys, double[][] coords) {
        if (keys == null || coords == null || keys.length != coords.length) {
            return false;
        }
        coordsMap.clear();
        for (int i = 0; i < keys.length; i++) {
            coordsMap.put(keys[i], coords[i]);
        }
        pendingKeys = null;
        pendingCoords = null;
        return true;
    }
    // McIDAS-V [3158] end

    public boolean isEmtpy() {
        return coordsMap.isEmpty();
    }

    // McIDAS-V [3158] start: copy in the subset's own key order (getSubset()
    // returns a HashMap, which loses it, and getKeys()/getCoords() follow
    // it), and file the clone in its properties under MultiDimensionSubset.key
    // as McV's clone did, since HydraCombo, LinearCombo and
    // MultiSpectralDataSource look subsets up there.
    //public MultiDimensionSubset clone() {
    //    MultiDimensionSubset subset = new MultiDimensionSubset(getSubset());
    //    return subset;
    //}
    public MultiDimensionSubset clone() {
        Map<String, double[]> copies = new LinkedHashMap<>();
        for (Map.Entry<String, double[]> entry : coordsMap.entrySet()) {
            double[] coordsCopy = entry.getValue().clone();
            copies.put(entry.getKey(), coordsCopy);
        }
        MultiDimensionSubset subset = new MultiDimensionSubset(copies);

        Hashtable props = new Hashtable();
        props.put(MultiDimensionSubset.key, subset);
        subset.setProperties(props);
        return subset;
    }
    // McIDAS-V [3158] end

    public String toString() {
        StringBuffer sb = new StringBuffer();
        Iterator<String> iter = coordsMap.keySet().iterator();
        while (iter.hasNext()) {
            String key = iter.next();
            double[] coords = coordsMap.get(key);
            sb.append(new String(key + ": " + coords[0] + ", " + coords[1] + ", " + coords[2] + "\n"));
        }
        return sb.toString();
    }
}

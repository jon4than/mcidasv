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

import visad.FlatField;
import visad.Set;

import java.util.HashMap;


public class IASI_L1C_SwathAdapter extends SwathAdapter {

    public IASI_L1C_SwathAdapter(MultiDimensionReader reader, HashMap metadata) {
        super(reader, metadata);
    }

    protected void setLengths() {
        int len = getTrackLength();
        setTrackLength(len *= 2);
        len = getXTrackLength();
        setXTrackLength(len /= 2);
    }

    public FlatField getData(Object subset) throws Exception {

        // McIDAS-V [3158]: a subset that ends inside its first EFOV (one line
        // or pixel at an EFOV's start) would round down to nothing below
        subset = atLeastOneEfov((HashMap) subset);

        HashMap new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        // reform subset to integral numbers of EFOV (FORs)
        // you may not get exactly what you ask for in this case.

        double[] coords = (double[]) new_subset.get(SwathAdapter.track_name);
        double[] new_trk_coords = new double[]{2.0 * Math.floor((coords[0]) / 2), 2.0 * Math.floor((coords[1] + 1) / 2) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_trk_coords);

        coords = (double[]) new_subset.get(SwathAdapter.xtrack_name);
        double[] new_xtrk_coords = new double[]{2.0 * Math.floor((coords[0]) / 2), 2.0 * Math.floor((coords[1] + 1) / 2) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_xtrk_coords);

        Set domainSet = makeDomain(new_subset);

        // transform the integral swath EFOV coordinates to dataset storage indexes.

        new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        new_trk_coords = new double[]{new_trk_coords[0] / 2, ((new_trk_coords[1] + 1) / 2) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_trk_coords);

        new_xtrk_coords = new double[]{2.0 * new_xtrk_coords[0], (2.0 * (new_xtrk_coords[1] + 1)) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_xtrk_coords);

        return makeFlatField(domainSet, new_subset);
    }

    // McIDAS-V [3158] start: round the subset to whole EFOVs for callers that
    // build the domain without getData, and keep at least one EFOV
    /**
     * The domain of {@code subset} after the rounding {@link #getData} does:
     * whole EFOVs, at stride 1. Callers that only want the domain (the data
     * source's map projection for a region, through
     * {@code MultiSpectralData.getLonLatBoundingBox(subset)}) call this
     * without {@code getData}; without the rounding, the navigation reads the
     * geolocation of the wrong IFOVs for a subset starting inside an EFOV or
     * with a stride. {@code subset} itself is left as it is.
     *
     * @param subset Swath subset, a {@code HashMap} of track and cross-track
     * coordinates {first, last, stride}.
     * @return Domain of the rounded subset, with its navigation.
     * @throws Exception if the navigation can't be read.
     */
    @Override
    public Set makeDomain(Object subset) throws Exception {
        HashMap<String, double[]> rounded = wholeEfovs(atLeastOneEfov((HashMap) subset));
        Set domain = super.makeDomain(rounded);
        return domain;
    }

    /**
     * A copy of {@code subset} rounded to whole EFOVs as {@link #getData}
     * rounds it: each range starts at the first line or pixel of the EFOV
     * holding its start and ends at the last line or pixel of the last EFOV
     * it ends after, at stride 1. An EFOV is 2 swath lines by 2 swath pixels,
     * so EFOVs start at even coordinates and end at odd ones.
     *
     * @param subset Swath subset.
     * @return Rounded copy; {@code subset} is not changed.
     */
    private static HashMap<String, double[]> wholeEfovs(HashMap<String, double[]> subset) {
        HashMap<String, double[]> rounded = new HashMap<>(subset);
        String[] axes = {SwathAdapter.track_name, SwathAdapter.xtrack_name};
        for (String axis : axes) {
            double[] coords = subset.get(axis);
            double first = 2.0 * Math.floor(coords[0] / 2);
            // the last odd coordinate not after the end, so a range that ends
            // on an EFOV's first line or pixel leaves that EFOV out (as HYDRA2's
            // getData does)
            double last = 2.0 * Math.floor((coords[1] + 1) / 2) - 1;
            rounded.put(axis, new double[] {first, last, 1.0});
        }
        return rounded;
    }

    /**
     * A copy of {@code subset} whose line and pixel ranges each end no
     * earlier than the last line or pixel of the EFOV holding their start.
     * The rounding to whole EFOVs ({@link #wholeEfovs}) moves an end on an
     * EFOV's first line or pixel back to the previous EFOV's last, and
     * without this a range such as [10, 10] would round to [10, 9], nothing.
     * Swath lengths are even, so the new end stays inside the swath.
     *
     * @param subset Swath subset.
     * @return {@code subset} itself when no range needs to change, otherwise
     * a copy with the ends moved.
     */
    private static HashMap<String, double[]> atLeastOneEfov(HashMap<String, double[]> subset) {
        HashMap<String, double[]> result = subset;
        String[] axes = {SwathAdapter.track_name, SwathAdapter.xtrack_name};
        for (String axis : axes) {
            double[] coords = subset.get(axis);
            double efovStart = 2.0 * Math.floor(coords[0] / 2);
            double efovEnd = efovStart + 1;
            if (coords[1] < efovEnd) {
                if (result == subset) {
                    result = new HashMap<>(subset);
                }
                result.put(axis, new double[] {coords[0], efovEnd, coords[2]});
            }
        }
        return result;
    }
    // McIDAS-V [3158] end
}

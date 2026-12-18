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

import java.util.HashMap;

import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import visad.FlatField;
import visad.Set;

public class CrIS_SDR_SwathAdapter extends SwathAdapter {
    // McIDAS-V [3158]: SLF4J logging ([2782])
    private static final Logger logger = LoggerFactory.getLogger(CrIS_SDR_SwathAdapter.class);

    int apod_offset = 2;

    // McIDAS-V [3158]: whether getData regrids the swath to a map grid (McV's
    // displays, data choices and Jython) or returns it as read (HYDRA2's
    // viewers, which regrid it themselves)
    private final boolean regridToMap;


    // McIDAS-V [3158] start: McV's behavior, getData returns a map grid
    public CrIS_SDR_SwathAdapter(MultiDimensionReader reader, HashMap metadata, MultiDimensionReader geoReader) {
        this(reader, metadata, geoReader, true);
    }

    /**
     * @param regridToMap {@code true} for {@link #getData} to return the
     *     swath regridded to a 14.4 km map grid, {@code false} for the swath
     *     as read (scans x 3 by FORs x 3).
     */
    public CrIS_SDR_SwathAdapter(MultiDimensionReader reader, HashMap metadata, MultiDimensionReader geoReader, boolean regridToMap) {
        super(reader, metadata, geoReader);
        this.regridToMap = regridToMap;
    // McIDAS-V [3158] end

        try {
            RangeProcessor crisRngProcessor = new CrIS_RangeProcessor();
            setRangeProcessor(crisRngProcessor);

        } catch (Exception e) {
            // McIDAS-V [3158]: SLF4J logging ([2782])
            //e.printStackTrace();
            logger.error("Could not create the CrIS range processor", e);
        }
    }

    protected void setLengths() { // define the swath dimensions
        // define the 2D swath dimensions transforming from native (scan, EFOV, 9 IFOVs) -> (scan*3, EFOV*3)
        int len = getTrackLength();
        setTrackLength(len *= 3);
        len = getXTrackLength();
        setXTrackLength(len *= 3);
    }

    public FlatField getData(Object subset) throws Exception {

        // McIDAS-V [3158]: a subset that ends inside its first FOR (a line or
        // pixel range such as [0, 1]) would round down to nothing below
        subset = atLeastOneFor((HashMap) subset);

        HashMap new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        // reform subset to integral numbers of EFOV (FORs)
        // you may not get exactly what you ask for in this case.
        // Keep the spatial coordinates in the 2D coords, but carry along the IFOV indexes.

        double[] coords = (double[]) new_subset.get(SwathAdapter.track_name);
        double[] new_coords = new double[]{3.0 * Math.floor((coords[0]) / 3), 3.0 * Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_coords);

        coords = (double[]) new_subset.get(SwathAdapter.xtrack_name);
        new_coords = new double[]{3.0 * Math.floor((coords[0]) / 3), 3.0 * Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_coords);

        new_coords = new double[]{0.0, (9.0 - 1.0), 1.0};
        new_subset.put(SpectrumAdapter.FOVindex_name, new_coords);

        Set domainSet = makeDomain(new_subset);


        // transfrom the coordinates from the 2D form back to the (scan, EFOV, 9 IFOVs) form
        // which is the native storage order.  Needed for makeFlatField which accesses readArray directly.

        new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        coords = (double[]) new_subset.get(SwathAdapter.track_name);
        new_coords = new double[]{Math.floor(coords[0] / 3), Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_coords);

        coords = (double[]) new_subset.get(SwathAdapter.xtrack_name);
        new_coords = new double[]{Math.floor(coords[0] / 3), Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_coords);

        new_coords = new double[]{0.0, (9.0 - 1.0), 1.0};
        new_subset.put(SpectrumAdapter.FOVindex_name, new_coords);

        FlatField swath = makeFlatField(domainSet, new_subset);

        // McIDAS-V [3158] start: return the swath regridded to a map grid, as
        // McV's version did. McV's displays, data choices and Jython take
        // what getData returns; HYDRA2 regrids in its viewers instead, so its
        // data sources ask for the swath (regridToMap false).
        //return swath;
        if (!regridToMap) {
            return swath;
        }
        FlatField grid = CrIS_SDR_Utility.reprojectCrIS_SDR_swath(swath);
        return grid;
        // McIDAS-V [3158] end
    }

    // McIDAS-V [3158] start: keep at least the FOR that holds the start
    /**
     * A copy of {@code subset} whose line and pixel ranges each end no
     * earlier than the last line or pixel of the FOR holding their start.
     * {@code getData} rounds ranges to whole FORs (3 lines and 3 pixels), and
     * without this a range ending inside its first FOR rounds to an end
     * before its start.
     */
    static HashMap atLeastOneFor(HashMap subset) {
        HashMap adjusted = new HashMap(subset);
        String[] names = {SwathAdapter.track_name, SwathAdapter.xtrack_name};
        for (String name : names) {
            double[] coords = (double[]) subset.get(name);
            if (coords == null) {
                continue;
            }
            // first and last line (or pixel) of the FOR holding the start
            double forStart = 3.0 * Math.floor(coords[0] / 3);
            double forEnd = forStart + 2;
            if (coords[1] < forEnd) {
                adjusted.put(name, new double[]{coords[0], forEnd, coords[2]});
            }
        }
        return adjusted;
    }
    // McIDAS-V [3158] end

    public FlatField makeConvolvedRadiances(HashMap subset, float[] wghts) throws Exception {
        HashMap new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        // reform subset to integral numbers of EFOV (FORs)
        // you may not get exactly what you ask for in this case.
        // Keep the spatial coordinates in the 2D coords, but carry along the IFOV indexes.

        double[] coords = (double[]) new_subset.get(SwathAdapter.track_name);
        double[] new_coords = new double[]{3.0 * Math.floor((coords[0]) / 3), 3.0 * Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_coords);

        coords = (double[]) new_subset.get(SwathAdapter.xtrack_name);
        new_coords = new double[]{3.0 * Math.floor((coords[0]) / 3), 3.0 * Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_coords);

        new_coords = new double[]{0.0, (9.0 - 1.0), 1.0};
        new_subset.put(SpectrumAdapter.FOVindex_name, new_coords);

        Set domainSet = makeDomain(new_subset);


        // transfrom the coordinates from the 2D form back to the (scan, EFOV, 9 IFOVs) form
        // which is the native storage order.  Needed for makeFlatField which accesses readArray directly.

        new_subset = (HashMap) ((HashMap) subset).clone();
        new_subset.putAll((HashMap) subset);

        coords = (double[]) new_subset.get(SwathAdapter.track_name);
        new_coords = new double[]{Math.floor(coords[0] / 3), Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.track_name, new_coords);
        int YLen = (int) (new_coords[1] - new_coords[0]) + 1;

        coords = (double[]) new_subset.get(SwathAdapter.xtrack_name);
        new_coords = new double[]{Math.floor(coords[0] / 3), Math.floor((coords[1] + 1) / 3) - 1, 1.0};
        new_subset.put(SwathAdapter.xtrack_name, new_coords);
        int XLen = (int) (new_coords[1] - new_coords[0]) + 1;

        new_coords = new double[]{0.0, (9.0 - 1.0), 1.0};
        new_subset.put(SpectrumAdapter.FOVindex_name, new_coords);

        double[] chans = (double[]) new_subset.get(SpectrumAdapter.channelIndex_name);
        int numChans = ((int) chans[1] - (int) chans[0]) + 1;
        chans[0] += apod_offset;
        chans[1] += apod_offset;

        float[] svalues = (float[]) readArray(new_subset);

        int nFOV = 9;
        float[] spectra = new float[numChans];
        float[] convldRads = new float[YLen * XLen * nFOV];

        for (int j = 0; j < YLen; j++) {
            for (int i = 0; i < XLen; i++) {
                for (int f = 0; f < nFOV; f++) {

                    int idx = j * XLen * nFOV * numChans + i * nFOV * numChans + f * numChans;

                    System.arraycopy(svalues, idx, spectra, 0, numChans);
                    /* convolve here, using incoming weights */
                    float val = 0;
                    for (int k = 0; k < numChans; k++) {
                        val += wghts[k] * spectra[k];
                    }
                    convldRads[j * XLen * nFOV + i * nFOV + f] = val;
                }
            }
        }

        convldRads = CrIS_SDR_Utility.psuedoScanReorder(convldRads, XLen * 3, YLen * 3);

        FlatField swath = makeFlatField(domainSet, new float[][]{convldRads});

        return swath;

    }
}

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
import java.io.BufferedReader;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.util.StringTokenizer;


public class AIRS_L1B_Spectrum extends SpectrumAdapter {

    String propertyFileName;
    float[] srf_centroid_freq;
    int[] radiance_quality;

    // McIDAS-V [3158] start: McV's limits for invalid AIRS radiances ([2382])
    private static final float AIRS_VALID_MIN = 0.0f;
    private static final float AIRS_MISSING_VALUE = -9999.0f;
    // McIDAS-V [3158] end

    public AIRS_L1B_Spectrum(MultiDimensionReader reader, HashMap metadata) {
        super(reader, metadata);
    }

    public float[] getChannels() throws Exception {
        srf_centroid_freq = new float[numChannels];
        radiance_quality = new int[numChannels];
        propertyFileName = (String) metadata.get(SpectrumAdapter.ancillary_file_name);
        InputStream ios = getClass().getResourceAsStream(propertyFileName);
        BufferedReader ancillaryReader = new BufferedReader(new InputStreamReader(ios));

        int cnt = 0;
        while (true) {
            String line = ancillaryReader.readLine();
            if (line == null) break;
            if (line.startsWith("!")) continue;
            StringTokenizer strTok = new StringTokenizer(line);
            String[] tokens = new String[strTok.countTokens()];
            int tokCnt = 0;
            while (strTok.hasMoreElements()) {
                tokens[tokCnt++] = strTok.nextToken();
            }
            srf_centroid_freq[cnt] = Float.valueOf(tokens[1]);
            radiance_quality[cnt] = Integer.valueOf(tokens[12]);
            cnt++;
        }
        ios.close();

        float[] channels = new float[numChannels];
        System.arraycopy(srf_centroid_freq, 0, channels, 0, numChannels);
        return srf_centroid_freq;
    }

    @Override // McIDAS-V [3158]: as McV's version had
    public float[] processRange(float[] range, Object subset) {
        for (int k = 0; k < numChannels; k++) {
            if (radiance_quality[k] != 0) range[k] = Float.NaN;
        }
        float[] new_range = sortRange(range);

        // McIDAS-V [3158] start: TJJ Jul 2016, Patch for Inq #2382
        for (int k = 0; k < new_range.length; k++) {
            if ((new_range[k] < AIRS_VALID_MIN) || (new_range[k] == AIRS_MISSING_VALUE)) {
                new_range[k] = Float.NaN;
            }
        }
        // McIDAS-V [3158] end
        return new_range;
    }

    @Override // McIDAS-V [3158]: as McV's version had
    public double[] processRange(double[] range, Object subset) {
        for (int k = 0; k < numChannels; k++) {
            if (radiance_quality[k] != 0) range[k] = Double.NaN;
        }
        double[] new_range = sortRange(range);

        // McIDAS-V [3158] start: TJJ Jul 2016, Patch for Inq #2382
        for (int k = 0; k < new_range.length; k++) {
            if ((new_range[k] < AIRS_VALID_MIN) || (new_range[k] == AIRS_MISSING_VALUE)) {
                new_range[k] = Double.NaN;
            }
        }
        // McIDAS-V [3158] end
        return new_range;
    }


}

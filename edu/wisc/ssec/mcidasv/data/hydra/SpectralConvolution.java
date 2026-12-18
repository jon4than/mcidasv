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

/**
 * Weights for convolving hyperspectral radiances into one broad band, as
 * HYDRA2's hyperspectral-to-broadband tool ({@code HyperToBroadBand}) computes
 * them. Moved here from HYDRA2's UI class [3158] so the reader layer
 * ({@link MultiSpectralData#makeConvolvedRadiances(MultiDimensionSubset, Kernel, float, float, float)})
 * doesn't depend on it; the arithmetic is HYDRA2's, unchanged.
 */
public final class SpectralConvolution {

    /**
     * The shape of the band's response across its channels: a boxcar (every
     * channel weighted the same) or a Gaussian centered on the band center.
     * For a Gaussian, {@code halfWidth} is how many standard deviations the
     * distance from the center to the band's right edge spans, so the named
     * percentage of the Gaussian's area falls inside the band.
     */
    public enum Kernel {
        TH(Float.NaN, "Boxcar"),
        G68(1f, "68%"),
        FWHM(1.1676f, "FWHM"),
        G95(2f, "95%"),
        G99(3f, "99.7%");

        public final float halfWidth;
        public final String guiName;

        Kernel(float halfWidth, String guiName) {
            this.halfWidth = halfWidth;
            this.guiName = guiName;
        }
    }

    private SpectralConvolution() {
    }

    /**
     * Weights for the channels from {@code wavenumL} to {@code wavenumR}
     * (cm^-1) of {@code msd}, in that order: channel
     * {@code msd.getChannelIndexFromWavenumber(wavenumL)} gets the first weight.
     * If {@code wavenumR} maps to a lower channel index than {@code wavenumL},
     * the channels are taken in decreasing index order. HYDRA2's
     * {@code HyperToBroadBand.generate_convolution_weights}.
     *
     * @param kernel band shape
     * @param msd spectral data, for the channel indices and wavenumbers
     * @param wavenumL left edge of the band (cm^-1)
     * @param cntrWavenum center of the band (cm^-1)
     * @param wavenumR right edge of the band (cm^-1)
     * @return one weight per channel, summing to 1
     * @throws Exception if a wavenumber lookup fails
     */
    public static float[] generateConvolutionWeights(Kernel kernel, MultiSpectralData msd,
                                                     float wavenumL, float cntrWavenum, float wavenumR)
            throws Exception {
        int loIdx = msd.getChannelIndexFromWavenumber(wavenumL);
        int hiIdx = msd.getChannelIndexFromWavenumber(wavenumR);

        // Walk from loIdx toward hiIdx, whichever way that is.
        int dir = 1;
        int numChans = (hiIdx - loIdx) + 1;
        if (hiIdx < loIdx) {
            numChans = (loIdx - hiIdx) + 1;
            dir = -1;
        }

        float[] channelWavenums = new float[numChans];
        for (int k = 0; k < numChans; k++) {
            int chanIdx = loIdx + k * dir;
            channelWavenums[k] = msd.getWavenumberFromChannelIndex(chanIdx);
        }

        float[] weights = generateConvolutionWeights(kernel, channelWavenums, cntrWavenum, wavenumR);
        return weights;
    }

    /**
     * Weights for channels at the given wavenumbers, in the same order.
     *
     * @param kernel band shape
     * @param channelWavenums wavenumber of each channel in the band (cm^-1)
     * @param cntrWavenum center of the band (cm^-1)
     * @param wavenumR right edge of the band (cm^-1); with {@code cntrWavenum},
     *                 sets the Gaussian's width (ignored for the boxcar)
     * @return one weight per channel, summing to 1
     */
    public static float[] generateConvolutionWeights(Kernel kernel, float[] channelWavenums,
                                                     float cntrWavenum, float wavenumR) {
        int numChans = channelWavenums.length;
        float[] wght = new float[numChans];

        if (kernel.equals(Kernel.TH)) {
            // boxcar: every channel the same
            for (int k = 0; k < numChans; k++) {
                wght[k] = 1f / numChans;
            }
            return wght;
        }

        // Gaussian with sigma = 1 in scaled units: the scale maps the distance
        // from the center to the right edge onto kernel.halfWidth sigmas.
        double sigma = 1.0;
        float scale = kernel.halfWidth / (wavenumR - cntrWavenum);

        // The 1 / (sqrt(2 pi) sigma) factor cancels in the normalization below;
        // it is kept so the float results match HYDRA2's exactly.
        float wghtSum = 0;
        for (int k = 0; k < numChans; k++) {
            float dist = (channelWavenums[k] - cntrWavenum) * scale;
            float distsqrd = dist * dist;
            wght[k] = (float) (1.0 / (Math.sqrt(2.0 * Math.PI) * sigma) * Math.exp(-distsqrd / (2 * sigma * sigma)));
            wghtSum += wght[k];
        }
        for (int k = 0; k < numChans; k++) {
            wght[k] /= wghtSum;
        }
        return wght;
    }
}

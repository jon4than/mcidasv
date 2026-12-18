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
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashMap;

import org.junit.jupiter.api.Test;

import edu.wisc.ssec.mcidasv.data.hydra.SpectralConvolution.Kernel;

/**
 * Tests for {@link SpectralConvolution}, the broadband convolution weights
 * moved from HYDRA2's HyperToBroadBand in Phase 1 step 3 [3158].
 *
 * <p>Wavenumbers are in cm^-1. The tests through {@link MultiSpectralData}
 * use a one-pixel swath whose channels 0 to 9 are at 700, 701, ..., 709.
 */
class SpectralConvolutionTest {

    private static final float FIRST_WAVENUMBER = 700f;
    private static final int CHANNELS = 10;

    /**
     * Spectral data over a one-pixel swath with channel i at 700 + i cm^-1.
     * Only the wavenumber lookups are used; the radiances are zeros.
     */
    private static MultiSpectralData evenlySpacedChannels() {
        float[] wavenumbers = new float[CHANNELS];
        for (int chan = 0; chan < CHANNELS; chan++) {
            wavenumbers[chan] = FIRST_WAVENUMBER + chan;
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray("lon", new String[] {"line", "elem"}, new int[] {1, 1}, new float[] {-100f});
        reader.addArray("lat", new String[] {"line", "elem"}, new int[] {1, 1}, new float[] {30f});
        reader.addArray("rad", new String[] {"line", "elem", "chan"}, new int[] {1, 1, CHANNELS}, new float[CHANNELS]);

        HashMap<String, Object> swathMetadata = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        swathMetadata.put("array_name", "rad");
        swathMetadata.put("range_name", "Radiance");
        swathMetadata.put("lon_array_name", "lon");
        swathMetadata.put("lat_array_name", "lat");
        swathMetadata.put("Track", "line");
        swathMetadata.put("XTrack", "elem");
        swathMetadata.put("geo_Track", "line");
        swathMetadata.put("geo_XTrack", "elem");
        swathMetadata.put(SpectrumAdapter.channelIndex_name, "chan");

        HashMap<String, Object> spectrumMetadata = new HashMap<>(SpectrumAdapter.getEmptyMetadataTable());
        spectrumMetadata.put(SpectrumAdapter.array_name, "rad");
        spectrumMetadata.put(SpectrumAdapter.range_name, "Radiance");
        spectrumMetadata.put(SpectrumAdapter.channelIndex_name, "chan");
        spectrumMetadata.put(SpectrumAdapter.x_dim_name, "elem");
        spectrumMetadata.put(SpectrumAdapter.y_dim_name, "line");
        spectrumMetadata.put(SpectrumAdapter.channelValues, wavenumbers);

        SwathAdapter swath = new SwathAdapter(reader, swathMetadata);
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata);
        MultiSpectralData data = new MultiSpectralData(swath, spectrum, "Radiance", "Radiance", null, null);
        return data;
    }

    private static float sum(float[] values) {
        float total = 0f;
        for (float value : values) {
            total += value;
        }
        return total;
    }

    @Test
    void boxcarWeightsEveryChannelTheSame() {
        float[] weights = SpectralConvolution.generateConvolutionWeights(Kernel.TH,
            new float[] {700f, 701f, 702f, 703f}, 701.5f, 703f);

        assertArrayEquals(new float[] {0.25f, 0.25f, 0.25f, 0.25f}, weights);
    }

    /** Channels the same distance either side of the center get the same weight, and the weights add up to 1. */
    @Test
    void gaussianIsSymmetricAboutTheCenterAndSumsToOne() {
        float[] channelWavenums = {700f, 701f, 702f, 703f, 704f};
        for (Kernel kernel : new Kernel[] {Kernel.G68, Kernel.FWHM, Kernel.G95, Kernel.G99}) {
            float[] weights = SpectralConvolution.generateConvolutionWeights(kernel, channelWavenums, 702f, 704f);

            assertEquals(weights[0], weights[4], 1.0e-7f, kernel.toString());
            assertEquals(weights[1], weights[3], 1.0e-7f, kernel.toString());
            assertTrue(weights[2] > weights[1] && weights[1] > weights[0], kernel.toString());
            assertEquals(1f, sum(weights), 1.0e-6f, kernel.toString());
        }
    }

    /**
     * For a kernel with half width h, the band edge is h standard deviations
     * from the center, so the edge-to-center weight ratio is exp(-h^2 / 2).
     */
    @Test
    void gaussianEdgeIsHalfWidthStandardDeviationsOut() {
        float[] weights = SpectralConvolution.generateConvolutionWeights(Kernel.G95,
            new float[] {700f, 702f, 704f}, 702f, 704f);

        double expectedRatio = Math.exp(-Kernel.G95.halfWidth * Kernel.G95.halfWidth / 2.0);
        assertEquals(expectedRatio, weights[2] / weights[1], 1.0e-6);
    }

    @Test
    void weightsThroughSpectralDataCoverTheBandsChannels() throws Exception {
        float[] weights = SpectralConvolution.generateConvolutionWeights(Kernel.TH,
            evenlySpacedChannels(), 702f, 704f, 706f);

        assertEquals(5, weights.length);
        assertEquals(1f, sum(weights), 1.0e-6f);
    }

    /**
     * A band given right to left takes its channels in decreasing index order,
     * so the first weight belongs to the left (here higher) wavenumber: with a
     * center off the middle, the weights come out mirrored.
     */
    @Test
    void reversedBandTakesChannelsInDecreasingOrder() throws Exception {
        MultiSpectralData msd = evenlySpacedChannels();

        float[] forward = SpectralConvolution.generateConvolutionWeights(Kernel.G68, msd, 702f, 703f, 706f);
        float[] reversed = SpectralConvolution.generateConvolutionWeights(Kernel.G68, msd, 706f, 703f, 702f);

        float[] forwardChannels = {702f, 703f, 704f, 705f, 706f};
        float[] reversedChannels = {706f, 705f, 704f, 703f, 702f};
        assertArrayEquals(SpectralConvolution.generateConvolutionWeights(Kernel.G68, forwardChannels, 703f, 706f), forward);
        assertArrayEquals(SpectralConvolution.generateConvolutionWeights(Kernel.G68, reversedChannels, 703f, 702f), reversed);
    }
}

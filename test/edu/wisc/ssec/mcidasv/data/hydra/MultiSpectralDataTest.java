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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.FlatField;
import visad.RealTuple;
import visad.RealTupleType;
import visad.SampledSet;

/**
 * Characterization tests for the spectral layer ({@link MultiSpectralData},
 * {@link MultiSpectralAggr}, {@link SpectrumAdapter}), written before HYDRA2's
 * versions of the classes replaced McV's [3158].
 *
 * <p>The data is a small {@code (line, elem, chan)} array in an
 * {@link InMemoryReader}: 4 lines along track, 5 elements across, and one
 * value per channel. The value of pixel (line, elem) in channel c is
 * {@code 100 * line + 10 * elem + c + 1}, so every value says where it came
 * from. Geolocation is two {@code (line, elem)} arrays with longitude
 * {@code -100 + elem} and latitude {@code 30 + line} (degrees).
 *
 * <p>Wavenumbers come from the {@code channelValues} metadata entry, not
 * from the file. Subsets are {@code HashMap<String, double[]>}, so the tests
 * compile against both McV's {@code Map} signatures and HYDRA2's
 * {@code HashMap} ones.
 */
class MultiSpectralDataTest {

    private static final int LINES = 4;
    private static final int ELEMS = 5;

    private static final String LON = "lon";
    private static final String LAT = "lat";

    /** Value of pixel (line, elem) in channel {@code chan} of every test array. */
    private static float valueAt(int line, int elem, int chan) {
        return 100f * line + 10f * elem + chan + 1f;
    }

    /**
     * Adds a {@code (line, elem, chan)} data array with {@code numChannels}
     * channels to a reader.
     */
    private static void addData(InMemoryReader reader, String name, int numChannels) {
        float[] values = new float[LINES * ELEMS * numChannels];
        for (int line = 0; line < LINES; line++) {
            for (int elem = 0; elem < ELEMS; elem++) {
                for (int chan = 0; chan < numChannels; chan++) {
                    // row-major: channel varies fastest, then elem, then line
                    int k = (line * ELEMS + elem) * numChannels + chan;
                    values[k] = valueAt(line, elem, chan);
                }
            }
        }
        reader.addArray(name, new String[] {"line", "elem", "chan"}, new int[] {LINES, ELEMS, numChannels}, values);
    }

    /** A reader holding the geolocation arrays and nothing else yet. */
    private static InMemoryReader geolocatedReader() {
        float[] lons = new float[LINES * ELEMS];
        float[] lats = new float[LINES * ELEMS];
        for (int line = 0; line < LINES; line++) {
            for (int elem = 0; elem < ELEMS; elem++) {
                int k = line * ELEMS + elem;
                lons[k] = -100f + elem;
                lats[k] = 30f + line;
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(LON, new String[] {"line", "elem"}, new int[] {LINES, ELEMS}, lons);
        reader.addArray(LAT, new String[] {"line", "elem"}, new int[] {LINES, ELEMS}, lats);
        return reader;
    }

    /** Swath metadata for an array added by {@link #addData}. */
    private static HashMap<String, Object> swathMetadata(String arrayName) {
        HashMap<String, Object> metadata = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        metadata.put("array_name", arrayName);
        metadata.put("range_name", "Radiance");
        metadata.put("lon_array_name", LON);
        metadata.put("lat_array_name", LAT);
        metadata.put("Track", "line");
        metadata.put("XTrack", "elem");
        metadata.put("geo_Track", "line");
        metadata.put("geo_XTrack", "elem");
        metadata.put(SpectrumAdapter.channelIndex_name, "chan");
        return metadata;
    }

    /** Spectrum metadata for an array added by {@link #addData}, with the given wavenumbers. */
    private static HashMap<String, Object> spectrumMetadata(String arrayName, float[] wavenumbers) {
        HashMap<String, Object> metadata = new HashMap<>(SpectrumAdapter.getEmptyMetadataTable());
        metadata.put(SpectrumAdapter.array_name, arrayName);
        metadata.put(SpectrumAdapter.range_name, "Radiance");
        metadata.put(SpectrumAdapter.channelIndex_name, "chan");
        metadata.put(SpectrumAdapter.x_dim_name, "elem");
        metadata.put(SpectrumAdapter.y_dim_name, "line");
        metadata.put(SpectrumAdapter.channelValues, wavenumbers.clone());
        return metadata;
    }

    /**
     * Spectral data over array {@code name}, reporting radiances as they
     * are read (input and output parameter both "Radiance", no sensor).
     */
    private static MultiSpectralData radianceData(InMemoryReader reader, String name, float[] wavenumbers) {
        addData(reader, name, wavenumbers.length);
        SwathAdapter swath = new SwathAdapter(reader, swathMetadata(name));
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata(name, wavenumbers));
        MultiSpectralData data = new MultiSpectralData(swath, spectrum, "Radiance", "Radiance", null, null);
        return data;
    }

    /** The whole swath at stride 1, in channel {@code chan}. */
    private static HashMap<String, double[]> wholeSwath(int chan) {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put("Track", new double[] {0, LINES - 1, 1});
        subset.put("XTrack", new double[] {0, ELEMS - 1, 1});
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {chan, chan, 1});
        return subset;
    }

    /** The image values a whole-swath image of channel {@code chan} should have. */
    private static float[] expectedImage(int chan) {
        float[] expected = new float[LINES * ELEMS];
        for (int line = 0; line < LINES; line++) {
            for (int elem = 0; elem < ELEMS; elem++) {
                // the image domain is (XTrack, Track), so elem varies fastest
                expected[line * ELEMS + elem] = valueAt(line, elem, chan);
            }
        }
        return expected;
    }

    private static float[] rangeOf(FlatField field) throws Exception {
        float[] values = field.getFloats(false)[0];
        return values;
    }

    private static float[] wavenumbersOf(FlatField spectrum) throws Exception {
        float[] wavenumbers = ((SampledSet) spectrum.getDomainSet()).getSamples(false)[0];
        return wavenumbers;
    }

    /** The radiance of a black body at {@code kelvin}, in McV's units (mW/m2/sr/cm-1). */
    private static float planckRadiance(float wavenumber, float kelvin) {
        double c1 = 1.191066E-5;
        double c2 = 1.438833;
        double radiance = c1 * Math.pow(wavenumber, 3) / (Math.exp(c2 * wavenumber / kelvin) - 1.0);
        return (float) radiance;
    }

    @Test
    void imageBySubsetReadsTheSubsetsChannel() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});

        FlatField image = data.getImage(wholeSwath(2));

        assertArrayEquals(expectedImage(2), rangeOf(image));
    }

    @Test
    void imageByWavenumberReadsThatChannel() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});

        FlatField image = data.getImage(900f, wholeSwath(0));

        assertArrayEquals(expectedImage(1), rangeOf(image));
    }

    @Test
    void brightnessTemperatureImageInvertsPlanck() throws Exception {
        float wavenumber = 900f;
        float kelvin = 280f;
        float[] radiances = new float[LINES * ELEMS];
        java.util.Arrays.fill(radiances, planckRadiance(wavenumber, kelvin));
        InMemoryReader reader = geolocatedReader();
        reader.addArray("rad", new String[] {"line", "elem", "chan"}, new int[] {LINES, ELEMS, 1}, radiances);
        SwathAdapter swath = new SwathAdapter(reader, swathMetadata("rad"));
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("rad", new float[] {wavenumber}));
        // the two-argument constructor converts Radiance to BrightnessTemp
        MultiSpectralData data = new MultiSpectralData(swath, spectrum);

        float[] temperatures = rangeOf(data.getImage(wavenumber, wholeSwath(0)));

        for (float temperature : temperatures) {
            assertEquals(kelvin, temperature, 0.01f);
        }
    }

    /** McV keeps MODIS reflectance as read: no solar zenith correction (user's decision, [3158] batch 8). */
    @Test
    void modisReflectanceIsNotCorrectedForSolarZenith() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "refl", 2);
        SwathAdapter swath = new SwathAdapter(reader, swathMetadata("refl"));
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("refl", new float[] {0.65f, 0.86f}));
        MultiSpectralData data = new MultiSpectralData(swath, spectrum, "Reflectance", "Reflectance", "MODIS", "Aqua");

        FlatField image = data.getImage(0.86f, wholeSwath(0));
        FlatField spectra = data.getSpectrum(new int[] {3, 2});

        assertArrayEquals(expectedImage(1), rangeOf(image));
        assertArrayEquals(new float[] {valueAt(2, 3, 0), valueAt(2, 3, 1)}, rangeOf(spectra));
    }

    /**
     * McV's {@code SuomiNPPDataSource} passes ATMS as ("SuomiNPP", "ATMS"),
     * sensor then platform swapped, and reads BrightnessTemperature, so ATMS
     * images are returned as read.
     */
    @Test
    void atmsImagesFromSuomiNppDataSourceAreReturnedAsRead() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "bt", 2);
        SwathAdapter swath = new SwathAdapter(reader, swathMetadata("bt"));
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("bt", new float[] {23.8f, 31.4f}));
        MultiSpectralData data = new MultiSpectralData(swath, spectrum,
            "BrightnessTemperature", "BrightnessTemperature", "SuomiNPP", "ATMS");

        FlatField image = data.getImage(31.4f, wholeSwath(0));

        assertArrayEquals(expectedImage(1), rangeOf(image));
    }

    /** {@code getSpectrum(int[])} takes {elem, line}: x (cross-track) first. */
    @Test
    void spectrumAtSwathCoordinatesIsThatPixelsSpectrum() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        int line = 2;
        int elem = 3;

        FlatField spectrum = data.getSpectrum(new int[] {elem, line});

        float[] expected = {valueAt(line, elem, 0), valueAt(line, elem, 1), valueAt(line, elem, 2)};
        assertArrayEquals(expected, rangeOf(spectrum));
        assertArrayEquals(new float[] {800f, 900f, 1000f}, wavenumbersOf(spectrum));
    }

    /**
     * A spectrum can be read before any image, for any pixel; here the
     * element index (4) is past the last line (3).
     */
    @Test
    void spectrumAtSwathCoordinatesBeforeAnyImage() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        int line = 0;
        int elem = ELEMS - 1;

        FlatField spectrum = data.getSpectrum(new int[] {elem, line});

        float[] expected = {valueAt(line, elem, 0), valueAt(line, elem, 1), valueAt(line, elem, 2)};
        assertArrayEquals(expected, rangeOf(spectrum));
    }

    /**
     * {@code getSpectrum(RealTuple)} needs the image's navigation, so it
     * returns null until an image has been read.
     */
    @Test
    void spectrumAtLocationNeedsAnImageFirst() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple, new double[] {32.0, -97.0});

        assertNull(data.getSpectrum(location));
    }

    @Test
    void spectrumAtLocationIsTheNearestPixelsSpectrum() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        data.getImage(wholeSwath(0));
        // latitude first: line 2 is at 32 N, elem 3 at 97 W
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple, new double[] {32.1, -96.9});

        FlatField spectrum = data.getSpectrum(location);

        assertNotNull(spectrum);
        float[] expected = {valueAt(2, 3, 0), valueAt(2, 3, 1), valueAt(2, 3, 2)};
        assertArrayEquals(expected, rangeOf(spectrum));
    }

    /** Swath coordinates are {elem, line} array indices of the nearest pixel. */
    @Test
    void swathCoordinatesOfALocationAreItsPixelIndices() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        data.getImage(wholeSwath(0));
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple, new double[] {33.0, -99.0});

        int[] coords = data.getSwathCoordinates(location, data.getCoordinateSystem());

        assertArrayEquals(new int[] {1, 3}, coords);
    }

    @Test
    void defaultSubsetIsTheSwathsWithTheInitialWavenumbersChannel() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});
        data.setInitialWavenumber(1000f);

        Map<String, double[]> subset = data.getDefaultSubset();

        assertArrayEquals(new double[] {2, 2, 1}, subset.get(SpectrumAdapter.channelIndex_name));
        assertArrayEquals(new double[] {0, LINES - 1, 1}, subset.get("Track"));
        assertArrayEquals(new double[] {0, ELEMS - 1, 1}, subset.get("XTrack"));
    }

    @Test
    void initialWavenumberIsTheFirstChannels() throws Exception {
        MultiSpectralData data = radianceData(geolocatedReader(), "rad", new float[] {800f, 900f, 1000f});

        assertEquals(800f, data.init_wavenumber);
    }

    @Test
    void bandNamesMapToTheirWavenumbers() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "rad", 3);
        HashMap<String, Object> spectrumMetadata = spectrumMetadata("rad", new float[] {800f, 900f, 1000f});
        spectrumMetadata.put(SpectrumAdapter.bandNames, new String[] {"B8", "B9", "B10"});
        SwathAdapter swath = new SwathAdapter(reader, swathMetadata("rad"));
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata);
        MultiSpectralData data = new MultiSpectralData(swath, spectrum, "Radiance", "Radiance", null, null);

        List<String> names = data.getBandNames();
        Map<String, Float> wavenumbers = data.getBandNameMap();

        assertTrue(data.hasBandNames());
        assertEquals(List.of("B8", "B9", "B10"), names);
        assertEquals(900f, wavenumbers.get("B9"));
        assertEquals("B10", data.getBandNameFromWaveNumber(1000f));
        assertEquals("B8", data.init_bandName);
    }

    @Test
    void channelIndexAndWavenumberConvertBothWays() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "rad", 3);
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("rad", new float[] {800f, 900f, 1000f}));

        assertEquals(3, spectrum.getNumChannels());
        assertEquals(1, spectrum.getChannelIndexFromWavenumber(900f));
        assertEquals(1, spectrum.getChannelIndexFromWavenumber(910f), "nearest channel");
        assertEquals(1000f, spectrum.getWavenumberFromChannelIndex(2));
    }

    /** Channels out of wavenumber order: looking up a channel's index by wavenumber works. */
    @Test
    void channelIndexOfAWavenumberWorksForUnsortedChannels() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "rad", 3);
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("rad", new float[] {1000f, 800f, 900f}));

        assertEquals(0, spectrum.getChannelIndexFromWavenumber(1000f));
        assertEquals(1, spectrum.getChannelIndexFromWavenumber(800f));
        assertEquals(2, spectrum.getChannelIndexFromWavenumber(900f));
    }

    /**
     * The reverse lookup applies the sort permutation the wrong way round:
     * channel 0 (1000) comes back as 900. McV and HYDRA2 both have it;
     * AIRS channels are not in wavenumber order.
     */
    @Disabled("Known bug: getWavenumberFromChannelIndex is wrong for channels out of wavenumber order")
    @Test
    void wavenumberOfAChannelWorksForUnsortedChannels() throws Exception {
        InMemoryReader reader = geolocatedReader();
        addData(reader, "rad", 3);
        SpectrumAdapter spectrum = new SpectrumAdapter(reader, spectrumMetadata("rad", new float[] {1000f, 800f, 900f}));

        assertEquals(1000f, spectrum.getWavenumberFromChannelIndex(0));
        assertEquals(800f, spectrum.getWavenumberFromChannelIndex(1));
        assertEquals(900f, spectrum.getWavenumberFromChannelIndex(2));
    }

    /**
     * Two spectral data sets whose wavenumbers interleave: "a" has 800 and
     * 1000, "b" has 900.
     */
    private static MultiSpectralAggr interleavedAggregation() throws Exception {
        InMemoryReader reader = geolocatedReader();
        MultiSpectralData a = radianceData(reader, "a", new float[] {800f, 1000f});
        MultiSpectralData b = radianceData(reader, "b", new float[] {900f});
        MultiSpectralAggr aggr = new MultiSpectralAggr(new MultiSpectralData[] {a, b});
        return aggr;
    }

    @Test
    void aggregationSortsTheWavenumbersOfAllItsParts() throws Exception {
        MultiSpectralAggr aggr = interleavedAggregation();

        assertEquals(800f, aggr.getWavenumberFromChannelIndex(0));
        assertEquals(900f, aggr.getWavenumberFromChannelIndex(1));
        assertEquals(1000f, aggr.getWavenumberFromChannelIndex(2));
        assertEquals(2, aggr.getChannelIndexFromWavenumber(1000f));
    }

    @Test
    void aggregationImageComesFromThePartWithThatWavenumber() throws Exception {
        MultiSpectralAggr aggr = interleavedAggregation();

        // 900 is channel 0 of "b"; 1000 is channel 1 of "a"
        assertArrayEquals(expectedImage(0), rangeOf(aggr.getImage(900f, wholeSwath(0))));
        assertArrayEquals(expectedImage(1), rangeOf(aggr.getImage(1000f, wholeSwath(0))));
        // by aggregated channel index: 2 is 1000
        assertArrayEquals(expectedImage(1), rangeOf(aggr.getImage(wholeSwath(2))));
    }

    /** McV starts an aggregation at its lowest wavenumber. */
    @Test
    void aggregationStartsAtItsLowestWavenumber() throws Exception {
        MultiSpectralAggr aggr = interleavedAggregation();

        assertEquals(800f, aggr.init_wavenumber);
    }

    /** A wavenumber outside the aggregation falls back to the middle channel ([2780]). */
    @Test
    void aggregationImageOutsideItsWavenumbersIsTheMiddleChannel() throws Exception {
        MultiSpectralAggr aggr = interleavedAggregation();

        FlatField image = aggr.getImage(5000f, wholeSwath(0));

        // the middle of 800, 900, 1000 is 900, channel 0 of "b"
        assertArrayEquals(expectedImage(0), rangeOf(image));
    }

    /**
     * The spectrum is reordered in place, so a value moved to an earlier
     * slot overwrites one not yet read: here 1000's value is replaced by
     * 900's. HYDRA2 sorts into a new array.
     */
    @Disabled("Known bug: an aggregated spectrum with interleaved wavenumbers repeats values")
    @Test
    void aggregationSpectrumIsInWavenumberOrder() throws Exception {
        MultiSpectralAggr aggr = interleavedAggregation();
        int line = 1;
        int elem = 4;

        FlatField spectrum = aggr.getSpectrum(new int[] {elem, line});

        // 800 and 1000 are channels 0 and 1 of "a", 900 is channel 0 of "b"
        float[] expected = {valueAt(line, elem, 0), valueAt(line, elem, 0), valueAt(line, elem, 1)};
        assertArrayEquals(new float[] {800f, 900f, 1000f}, wavenumbersOf(spectrum));
        assertArrayEquals(expected, rangeOf(spectrum));
    }

    /**
     * AIRS channels flagged bad in the channel properties file, negative
     * radiances and the -9999 missing value all become NaN ([2382]).
     */
    @Test
    void airsBadChannelsAndInvalidRadiancesBecomeNaN() throws Exception {
        int numChannels = 2378;
        InMemoryReader reader = new InMemoryReader();
        reader.addArray("radiances", new String[] {"GeoTrack", "GeoXTrack", "Channel"},
            new int[] {1, 1, numChannels}, new float[numChannels]);
        HashMap<String, Object> metadata = new HashMap<>(SpectrumAdapter.getEmptyMetadataTable());
        metadata.put(SpectrumAdapter.array_name, "radiances");
        metadata.put(SpectrumAdapter.range_name, "Radiance");
        metadata.put(SpectrumAdapter.channelIndex_name, "Channel");
        metadata.put(SpectrumAdapter.x_dim_name, "GeoXTrack");
        metadata.put(SpectrumAdapter.y_dim_name, "GeoTrack");
        metadata.put(SpectrumAdapter.ancillary_file_name,
            "/edu/wisc/ssec/mcidasv/data/hydra/resources/airs/L2.chan_prop.2003.11.19.v6.6.9.anc");
        AIRS_L1B_Spectrum airs = new AIRS_L1B_Spectrum(reader, metadata);

        float[] good = new float[numChannels];
        java.util.Arrays.fill(good, 50f);
        float[] processed = airs.processRange(good, null);
        int nanCount = 0;
        for (float value : processed) {
            if (Float.isNaN(value)) {
                nanCount++;
            }
        }
        // 276 of the 2378 channels have a non-zero quality flag in the file
        assertEquals(276, nanCount);

        float[] invalid = new float[numChannels];
        for (int k = 0; k < numChannels; k++) {
            invalid[k] = (k % 2 == 0) ? -1f : -9999f;
        }
        for (float value : airs.processRange(invalid, null)) {
            assertTrue(Float.isNaN(value));
        }
    }
}

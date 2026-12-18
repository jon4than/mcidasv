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

import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.FlatField;
import visad.Linear1DSet;
import visad.Linear2DSet;
import visad.RealTuple;
import visad.RealTupleType;

/**
 * Characterization tests for {@link IASI_L1C_SwathAdapter},
 * {@link IASI_RangeProcessor} and {@link IASI_L1C_Spectrum}: IASI L1C images
 * and spectra from EUMETSAT's HDF5 files. Written before HYDRA2's versions
 * replaced McV's [3158].
 *
 * <p>The file stores one row per scan line: 120 IFOVs (30 EFOVs of 4 IFOVs
 * each, see {@link IASI_L1C_LonLatNavigationTest} for the layout), each with
 * 8700 coded channel values. The adapter presents a swath of 2 lines per
 * scan line and 60 pixels across, each EFOV a 2 x 2 block of swath pixels.
 *
 * <p>The values are identifiable rather than realistic. The coded value of
 * IFOV {@code n} (its flattened position in the file, scan line times 120
 * plus position in the row) in channel {@code c} is {@code 20 n + c % 20};
 * the geolocation puts swath pixel {@code (line, pixel)} at longitude
 * {@code 100 + 0.1 pixel} and latitude {@code 10 + 0.1 line}.
 */
class IASI_L1C_SwathAdapterTest {

    private static final String DATA = "SPECT_DATA";
    private static final String LON = "SPECT_LON_ARRAY";
    private static final String LAT = "SPECT_LAT_ARRAY";

    private static final int SCAN_LINES = 4;
    private static final int IFOVS_PER_SCAN_LINE = 120;
    /** Channels stored per IFOV in the real files; spectra use the first 8461. */
    private static final int FILE_CHANNELS = 8700;
    private static final int SPECTRUM_CHANNELS = 8461;

    private static final int SWATH_LINES = 2 * SCAN_LINES;
    private static final int SWATH_PIXELS = IFOVS_PER_SCAN_LINE / 2;

    /** A channel in the first scale band (coded values times 0.01). */
    private static final int CHANNEL = 793;

    private static final double LON_TOLERANCE = 1.0e-5;
    private static final double VALUE_TOLERANCE = 1.0e-4;

    /** Coded values, built once: (scan line, IFOV, channel), channel fastest. */
    private static final short[] CODED = codedValues();

    private static short codedValue(int ifovNumber, int channel) {
        int coded = 20 * ifovNumber + channel % 20;
        return (short) coded;
    }

    private static short[] codedValues() {
        short[] values = new short[SCAN_LINES * IFOVS_PER_SCAN_LINE * FILE_CHANNELS];
        for (int n = 0; n < SCAN_LINES * IFOVS_PER_SCAN_LINE; n++) {
            for (int c = 0; c < FILE_CHANNELS; c++) {
                values[n * FILE_CHANNELS + c] = codedValue(n, c);
            }
        }
        return values;
    }

    private static double lonOf(int pixel) {
        return 100.0 + 0.1 * pixel;
    }

    private static double latOf(int line) {
        return 10.0 + 0.1 * line;
    }

    /**
     * The decoded radiance of a coded value in channel {@code channel}: each
     * scale band has its own power of ten (IASI L1C product format, as in
     * {@link IASI_L1C_Utility}).
     */
    private static double decoded(int coded, int channel) {
        int band = -1;
        for (int i = 0; i < IASI_L1C_Utility.IDefScaleSondNbScale; i++) {
            if (channel >= IASI_L1C_Utility.scaleFirstIdx[i] && channel <= IASI_L1C_Utility.scaleLastIdx[i]) {
                band = i;
            }
        }
        double factor = IASI_L1C_Utility.IDefSondScaleFactor[band];
        double radiance = 1.0e5 * coded * Math.pow(10.0, -factor);
        return radiance;
    }

    /** The flattened file position of the IFOV at swath line {@code line}, pixel {@code pixel}. */
    private static int ifovNumberOf(int line, int pixel) {
        int scanLine = line / 2;
        int efov = pixel / 2;
        int dy = line % 2;
        int dx = pixel % 2;
        // invert IASI_L1C_Utility.ifov_order2: (dy, dx) -> IFOV number within the EFOV
        int ifov;
        if (dy == 0 && dx == 1) {
            ifov = 0;
        } else if (dy == 1 && dx == 1) {
            ifov = 1;
        } else if (dy == 1 && dx == 0) {
            ifov = 2;
        } else {
            ifov = 3;
        }
        int number = scanLine * IFOVS_PER_SCAN_LINE + efov * 4 + ifov;
        return number;
    }

    private static InMemoryReader iasiReader() {
        int count = SCAN_LINES * IFOVS_PER_SCAN_LINE;
        int[] lons = new int[count];
        int[] lats = new int[count];
        for (int line = 0; line < SWATH_LINES; line++) {
            for (int pixel = 0; pixel < SWATH_PIXELS; pixel++) {
                int n = ifovNumberOf(line, pixel);
                // the files hold microdegrees as integers
                lons[n] = (int) Math.round(lonOf(pixel) * 1.0e6);
                lats[n] = (int) Math.round(latOf(line) * 1.0e6);
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(DATA, new String[] {"dim0", "dim1", "dim2"},
            new int[] {SCAN_LINES, IFOVS_PER_SCAN_LINE, FILE_CHANNELS}, CODED);
        reader.addArray(LON, new String[] {"dim0", "dim1"}, new int[] {SCAN_LINES, IFOVS_PER_SCAN_LINE}, lons);
        reader.addArray(LAT, new String[] {"dim0", "dim1"}, new int[] {SCAN_LINES, IFOVS_PER_SCAN_LINE}, lats);
        return reader;
    }

    /** The swath metadata {@code MultiSpectralDataSource} gives IASI L1C HDF5 files. */
    private static IASI_L1C_SwathAdapter swathAdapter(InMemoryReader reader) {
        HashMap<String, Object> table = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        table.put("array_name", DATA);
        table.put("lon_array_name", LON);
        table.put("lat_array_name", LAT);
        table.put("XTrack", "dim1");
        table.put("Track", "dim0");
        table.put("geo_XTrack", "dim1");
        table.put("geo_Track", "dim0");
        table.put("product_name", "IASI_L1C_xxx");
        table.put(SpectrumAdapter.channelIndex_name, "dim2");
        return new IASI_L1C_SwathAdapter(reader, table);
    }

    /** The spectrum metadata {@code MultiSpectralDataSource} gives IASI L1C HDF5 files. */
    private static IASI_L1C_Spectrum spectrumAdapter(InMemoryReader reader) {
        HashMap<String, Object> table = new HashMap<>(SpectrumAdapter.getEmptyMetadataTable());
        table.put(SpectrumAdapter.array_name, DATA);
        table.put(SpectrumAdapter.channelIndex_name, "dim2");
        table.put(SpectrumAdapter.x_dim_name, "dim1");
        table.put(SpectrumAdapter.y_dim_name, "dim0");
        return new IASI_L1C_Spectrum(reader, table);
    }

    private static HashMap<String, double[]> subset(double[] track, double[] xtrack) {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put("Track", track.clone());
        subset.put("XTrack", xtrack.clone());
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {CHANNEL, CHANNEL, 1});
        return subset;
    }

    /** First swath coordinate, step and length of each domain axis: {XTrack, Track}. */
    private static double[][] axesOf(Linear2DSet domain) throws Exception {
        double[][] axes = new double[2][];
        for (int k = 0; k < 2; k++) {
            Linear1DSet axis = domain.getLinear1DComponent(k);
            axes[k] = new double[] {axis.getFirst(), axis.getStep(), axis.getLength()};
        }
        return axes;
    }

    /**
     * Checks that {@code image} covers swath lines {@code firstLine} to
     * {@code lastLine} and pixels {@code firstPixel} to {@code lastPixel} at
     * stride 1, and holds each pixel's decoded value.
     */
    private static void assertImageCovers(FlatField image, int firstLine, int lastLine, int firstPixel,
        int lastPixel) throws Exception {
        int lines = lastLine - firstLine + 1;
        int pixels = lastPixel - firstPixel + 1;
        double[][] axes = axesOf((Linear2DSet) image.getDomainSet());
        assertArrayEquals(new double[] {firstPixel, 1, pixels}, axes[0], "XTrack first, step, length");
        assertArrayEquals(new double[] {firstLine, 1, lines}, axes[1], "Track first, step, length");

        float[] values = image.getFloats(false)[0];
        for (int line = 0; line < lines; line++) {
            for (int pixel = 0; pixel < pixels; pixel++) {
                // pixels vary fastest
                int k = line * pixels + pixel;
                int n = ifovNumberOf(firstLine + line, firstPixel + pixel);
                String where = "swath line " + (firstLine + line) + ", pixel " + (firstPixel + pixel);
                assertEquals(decoded(codedValue(n, CHANNEL), CHANNEL), values[k], VALUE_TOLERANCE, where);
            }
        }
    }

    /** Checks that {@code spectrum} is the decoded spectrum of IFOV {@code n}. */
    private static void assertSpectrumOf(FlatField spectrum, int n) throws Exception {
        float[] values = spectrum.getFloats(false)[0];
        assertEquals(SPECTRUM_CHANNELS, values.length);
        for (int c = 0; c < SPECTRUM_CHANNELS; c++) {
            assertEquals(decoded(codedValue(n, c), c), values[c], VALUE_TOLERANCE, "channel " + c);
        }
    }

    @Test
    void wholeSwathImageIsDecodedAndReorderedIntoSwathPixels() throws Exception {
        IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
        HashMap<String, double[]> whole = subset(new double[] {0, SWATH_LINES - 1, 1},
            new double[] {0, SWATH_PIXELS - 1, 1});

        FlatField image = adapter.getData(whole);

        assertImageCovers(image, 0, SWATH_LINES - 1, 0, SWATH_PIXELS - 1);
    }

    @Test
    @Disabled("Known bug: McV's getData reads every scan line from the first and the whole width, "
        + "so a subset that doesn't start at line 0 and pixel 0 fails to fill its domain [3158]")
    void subsetStartingOnAnEfovIsReadFromItsStart() throws Exception {
        IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
        // swath lines 2-5 (scan lines 1 and 2) and pixels 10-39 (EFOVs 5-19)
        HashMap<String, double[]> region = subset(new double[] {2, 5, 1}, new double[] {10, 39, 1});

        FlatField image = adapter.getData(region);

        assertImageCovers(image, 2, 5, 10, 39);
    }

    /**
     * A subset is widened to whole EFOVs at its start, since the file stores
     * whole EFOVs: line 3 is the second line of scan line 1, pixel 11 the
     * second pixel of EFOV 5.
     */
    @Test
    @Disabled("Known bug: McV's getData ignores the subset's start [3158]")
    void subsetStartingInsideAnEfovStartsAtThatEfov() throws Exception {
        IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
        HashMap<String, double[]> region = subset(new double[] {3, 5, 1}, new double[] {11, 39, 1});

        FlatField image = adapter.getData(region);

        assertImageCovers(image, 2, 5, 10, 39);
    }

    /**
     * A single swath line and pixel at the start of an EFOV still gets that
     * EFOV.
     */
    @Test
    @Disabled("Known bug: McV's getData ignores the subset's start [3158]")
    void singlePixelGetsItsEfov() throws Exception {
        IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
        HashMap<String, double[]> pixel = subset(new double[] {2, 2, 1}, new double[] {10, 10, 1});

        FlatField image = adapter.getData(pixel);

        assertImageCovers(image, 2, 3, 10, 11);
    }

    /**
     * The file can only be read in whole EFOVs, so a strided subset is
     * read at full resolution over the same region.
     */
    @Test
    @Disabled("Known bug: McV's getData reads at stride 1 into a domain built at the subset's stride [3158]")
    void stridedSubsetIsReadAtFullResolution() throws Exception {
        IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
        HashMap<String, double[]> strided = subset(new double[] {0, SWATH_LINES - 1, 2},
            new double[] {0, SWATH_PIXELS - 1, 2});

        FlatField image = adapter.getData(strided);

        assertImageCovers(image, 0, SWATH_LINES - 1, 0, SWATH_PIXELS - 1);
    }

    /**
     * Callers that only want the domain (the data source's map projection
     * for a region, {@code MultiSpectralData.getLonLatBoundingBox(subset)})
     * call {@code makeDomain} without {@code getData}. Its domain and
     * geolocation have to be those of the image {@code getData} returns for
     * the same subset.
     */
    @Test
    @Disabled("Known bug: makeDomain alone takes an odd start or a stride as asked, and the navigation "
        + "then reads geolocation from the wrong IFOVs [3158]")
    void domainAloneMatchesTheImagesDomain() throws Exception {
        double[][][] subsets = {
            {{3, 5, 1}, {11, 39, 1}},
            {{0, SWATH_LINES - 1, 2}, {0, SWATH_PIXELS - 1, 2}},
        };
        for (double[][] coords : subsets) {
            IASI_L1C_SwathAdapter adapter = swathAdapter(iasiReader());
            Linear2DSet imageDomain = (Linear2DSet) adapter.getData(subset(coords[0], coords[1])).getDomainSet();

            IASI_L1C_SwathAdapter fresh = swathAdapter(iasiReader());
            Linear2DSet domain = (Linear2DSet) fresh.makeDomain(subset(coords[0], coords[1]));

            assertArrayEquals(axesOf(imageDomain), axesOf(domain));
            float[][] lonLat = ((LongitudeLatitudeCoordinateSystem) domain.getCoordinateSystem())
                .getTheGridded2DSet().getSamples(false);
            float[][] imageLonLat = ((LongitudeLatitudeCoordinateSystem) imageDomain.getCoordinateSystem())
                .getTheGridded2DSet().getSamples(false);
            assertArrayEquals(imageLonLat[0], lonLat[0], (float) LON_TOLERANCE);
            assertArrayEquals(imageLonLat[1], lonLat[1], (float) LON_TOLERANCE);
        }
    }

    @Test
    void spectrumAtSwathPixelIsThatIfovs() throws Exception {
        InMemoryReader reader = iasiReader();
        IASI_L1C_Spectrum spectrumAdapter = spectrumAdapter(reader);
        int[][] linesAndPixels = {{0, 0}, {0, 1}, {1, 0}, {1, 1}, {5, 22}, {SWATH_LINES - 1, SWATH_PIXELS - 1}};
        for (int[] at : linesAndPixels) {
            HashMap<String, double[]> select = spectrumAdapter.getDefaultSubset();
            select.put(SpectrumAdapter.x_dim_name, new double[] {at[1], at[1], 1});
            select.put(SpectrumAdapter.y_dim_name, new double[] {at[0], at[0], 1});

            FlatField spectrum = spectrumAdapter.getData(select);

            assertSpectrumOf(spectrum, ifovNumberOf(at[0], at[1]));
        }
    }

    /**
     * The spectrum probe finds the pixel at a location through the last
     * image's navigation, so after an image of a region it has to find the
     * same IFOV as after the whole swath.
     */
    @Test
    @Disabled("Known bug: McV's getData fails for a region that doesn't start at line 0 and pixel 0 [3158]")
    void probeAfterARegionFindsTheIfovAtTheLocation() throws Exception {
        InMemoryReader reader = iasiReader();
        MultiSpectralData data = new MultiSpectralData(swathAdapter(reader), spectrumAdapter(reader));
        data.setParamName("Radiance");
        data.getImage(subset(new double[] {2, 7, 1}, new double[] {10, 39, 1}));

        int line = 5;
        int pixel = 23;
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple,
            new double[] {latOf(line), lonOf(pixel)});
        FlatField spectrum = data.getSpectrum(location);

        assertSpectrumOf(spectrum, ifovNumberOf(line, pixel));
    }

    @Test
    void probeAfterTheWholeSwathFindsTheIfovAtTheLocation() throws Exception {
        InMemoryReader reader = iasiReader();
        MultiSpectralData data = new MultiSpectralData(swathAdapter(reader), spectrumAdapter(reader));
        data.setParamName("Radiance");
        data.getImage(subset(new double[] {0, SWATH_LINES - 1, 1}, new double[] {0, SWATH_PIXELS - 1, 1}));

        int line = 5;
        int pixel = 23;
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple,
            new double[] {latOf(line), lonOf(pixel)});
        FlatField spectrum = data.getSpectrum(location);

        assertSpectrumOf(spectrum, ifovNumberOf(line, pixel));
    }
}

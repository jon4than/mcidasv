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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;

import visad.CoordinateSystem;
import visad.FlatField;
import visad.FunctionType;
import visad.GriddedSet;
import visad.Linear2DSet;
import visad.RealTuple;
import visad.RealTupleType;
import visad.georef.MapProjection;

/**
 * Characterization tests for McV's CrIS SDR classes
 * ({@link CrIS_SDR_SwathAdapter}, {@link CrIS_SDR_Spectrum},
 * {@link CrIS_SDR_MultiSpectralData}), written for the HYDRA2 merge [3158]
 * before HYDRA2's versions replace them.
 *
 * <p>CrIS SDR files store radiances as {@code (scan, FOR, FOV, channel)}: 30
 * fields of regard (FORs) per scan, each a 3 x 3 square of 9 fields of view
 * (FOVs), and geolocation as {@code (scan, FOR, FOV)}. The radiance arrays
 * hold 2 guard channels at each end of every band (NSR: 717 LW, 437 MW and
 * 163 SW channels in the file, of which 713, 433 and 159 are real).
 *
 * <p>The test swath lies on a regular 0.1 degree grid: FOR {@code f} of scan
 * {@code s} covers longitudes {@code 100 + 0.3 f} to {@code 100 + 0.3 f + 0.2}
 * and latitudes {@code 10 + 0.3 s} to {@code 10 + 0.3 s + 0.2}. Within a FOR,
 * FOV {@code k} is in column {@code k % 3} (east) and row {@code k / 3}
 * (north), as in the sample files (ascending passes of SNPP and NOAA-20: within
 * a FOR, latitude grows with {@code k / 3} as it does from scan to scan). The
 * radiance of FOV {@code k} of FOR {@code f} of scan {@code s} in file channel
 * {@code c} is {@link #valueAt}.
 */
class CrIS_SDR_MultiSpectralDataTest {

    private static final String LON = "Longitude";
    private static final String LAT = "Latitude";

    private static final int FORS = 30;
    private static final int FOVS = 9;

    /** Guard channels at each end of a band in the file. */
    private static final int GUARD_CHANNELS = 2;

    /** Channels in the file for each NSR band (real channels plus 2 guards at each end). */
    private static final int LW_FILE_CHANNELS = 717;
    private static final int MW_FILE_CHANNELS = 437;
    private static final int SW_FILE_CHANNELS = 163;

    /** Channels in the file for each full spectral resolution (FSR) band. */
    private static final int FSR_LW_FILE_CHANNELS = 717;
    private static final int FSR_MW_FILE_CHANNELS = 869;
    private static final int FSR_SW_FILE_CHANNELS = 637;

    private static final double FOV_SPACING_DEG = 0.1;

    /** Position of a FOV in the whole file, counting FOVs in storage order. */
    private static int fovNumber(int scan, int forIndex, int fov) {
        int number = (scan * FORS + forIndex) * FOVS + fov;
        return number;
    }

    /**
     * Radiance stored for a FOV in file channel {@code chan}: the FOV's
     * position times 8 plus the channel modulo 8, so a value tells which FOV
     * and (near enough) which channel it came from, and stays exact in a
     * float for the sizes used here.
     */
    private static float valueAt(int scan, int forIndex, int fov, int chan) {
        return 8f * fovNumber(scan, forIndex, fov) + chan % 8;
    }

    private static double lonOf(int forIndex, int fov) {
        int column = 3 * forIndex + fov % 3;
        return 100.0 + FOV_SPACING_DEG * column;
    }

    private static double latOf(int scan, int fov) {
        int row = 3 * scan + fov / 3;
        return 10.0 + FOV_SPACING_DEG * row;
    }

    /** A reader with one band's radiances and the geolocation, {@code scans} scans long. */
    private static InMemoryReader crisReader(String arrayName, int scans, int fileChannels) {
        int fovCount = scans * FORS * FOVS;
        float[] lons = new float[fovCount];
        float[] lats = new float[fovCount];
        float[] radiances = new float[fovCount * fileChannels];
        for (int scan = 0; scan < scans; scan++) {
            for (int forIndex = 0; forIndex < FORS; forIndex++) {
                for (int fov = 0; fov < FOVS; fov++) {
                    // storage order (scan, FOR, FOV), then channel fastest
                    int n = fovNumber(scan, forIndex, fov);
                    lons[n] = (float) lonOf(forIndex, fov);
                    lats[n] = (float) latOf(scan, fov);
                    for (int chan = 0; chan < fileChannels; chan++) {
                        radiances[n * fileChannels + chan] = valueAt(scan, forIndex, fov, chan);
                    }
                }
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray(arrayName, new String[] {"dim0", "dim1", "dim2", "dim3"},
            new int[] {scans, FORS, FOVS, fileChannels}, radiances);
        reader.addArray(LON, new String[] {"dim0", "dim1", "dim2"}, new int[] {scans, FORS, FOVS}, lons);
        reader.addArray(LAT, new String[] {"dim0", "dim1", "dim2"}, new int[] {scans, FORS, FOVS}, lats);
        return reader;
    }

    /** The swath metadata {@code SuomiNPPDataSource} gives CrIS SDR files. */
    private static HashMap<String, Object> swathMetadata(String arrayName) {
        HashMap<String, Object> table = new HashMap<>(SwathAdapter.getEmptyMetadataTable());
        table.put("array_name", arrayName);
        table.put("lon_array_name", LON);
        table.put("lat_array_name", LAT);
        table.put("XTrack", "dim1");
        table.put("Track", "dim0");
        table.put("geo_XTrack", "dim1");
        table.put("geo_Track", "dim0");
        table.put("product_name", "CrIS_SDR");
        table.put(SpectrumAdapter.channelIndex_name, "dim3");
        table.put(SpectrumAdapter.FOVindex_name, "dim2");
        return table;
    }

    /** The spectrum metadata {@code SuomiNPPDataSource} gives CrIS SDR files. */
    private static HashMap<String, Object> spectrumMetadata(String arrayName) {
        HashMap<String, Object> table = new HashMap<>(SpectrumAdapter.getEmptyMetadataTable());
        table.put("array_name", arrayName);
        table.put("product_name", "CrIS_SDR");
        table.put(SpectrumAdapter.channelIndex_name, "dim3");
        table.put(SpectrumAdapter.FOVindex_name, "dim2");
        table.put(SpectrumAdapter.x_dim_name, "dim1");
        table.put(SpectrumAdapter.y_dim_name, "dim0");
        return table;
    }

    private static CrIS_SDR_SwathAdapter swathAdapter(InMemoryReader reader, String arrayName) {
        // geolocation in the same reader, as in SuomiNPPDataSource's aggregations
        return new CrIS_SDR_SwathAdapter(reader, swathMetadata(arrayName), reader);
    }

    /**
     * CrIS spectral data as {@code SuomiNPPDataSource} makes it, but
     * reporting radiances as read rather than brightness temperatures, so the
     * values can be traced back to the FOV and channel they came from.
     */
    private static CrIS_SDR_MultiSpectralData crisData(InMemoryReader reader, String arrayName) {
        CrIS_SDR_SwathAdapter swath = swathAdapter(reader, arrayName);
        CrIS_SDR_Spectrum spectrum = new CrIS_SDR_Spectrum(reader, spectrumMetadata(arrayName));
        CrIS_SDR_MultiSpectralData data = new CrIS_SDR_MultiSpectralData(swath, spectrum);
        data.setParamName("Radiance");
        return data;
    }

    /**
     * The wavenumbers of a band's spectrum. Read from the spectrum's domain:
     * {@code CrIS_SDR_Spectrum.getChannels()} returns zeros once the object
     * is built, because its fields are initialized after the superclass
     * constructor has called {@code computeNumChannels} (same in HYDRA2's).
     */
    private static float[] wavenumbersOf(String arrayName, int fileChannels) throws Exception {
        InMemoryReader reader = crisReader(arrayName, 1, fileChannels);
        CrIS_SDR_Spectrum spectrum = new CrIS_SDR_Spectrum(reader, spectrumMetadata(arrayName));
        float[] wavenumbers = spectrum.getDomainSet().getSamples(false)[0];
        return wavenumbers;
    }

    /** The wavenumbers of a full spectral resolution band's spectrum. */
    private static float[] fsrWavenumbersOf(String arrayName, int fileChannels) throws Exception {
        InMemoryReader reader = crisReader(arrayName, 1, fileChannels);
        CrIS_FSR_SDR_Spectrum spectrum = new CrIS_FSR_SDR_Spectrum(reader, spectrumMetadata(arrayName));
        float[] wavenumbers = spectrum.getDomainSet().getSamples(false)[0];
        return wavenumbers;
    }

    /** The spectrum McV's probe asks for at a FOV's center. */
    private static FlatField spectrumAt(CrIS_SDR_MultiSpectralData data, int scan, int forIndex, int fov)
        throws Exception {
        double lat = latOf(scan, fov);
        double lon = lonOf(forIndex, fov);
        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple, new double[] {lat, lon});
        FlatField spectrum = data.getSpectrum(location);
        return spectrum;
    }

    @Test
    void nsrSpectraSkipTheGuardChannels() throws Exception {
        float[] lw = wavenumbersOf("ES_RealLW", LW_FILE_CHANNELS);
        float[] mw = wavenumbersOf("ES_RealMW", MW_FILE_CHANNELS);
        float[] sw = wavenumbersOf("ES_RealSW", SW_FILE_CHANNELS);

        // the first real channels are 650, 1210 and 2155 cm-1 (file
        // channel 2 of each band)
        assertEquals(LW_FILE_CHANNELS - 2 * GUARD_CHANNELS, lw.length);
        assertEquals(650f, lw[0]);
        assertEquals(MW_FILE_CHANNELS - 2 * GUARD_CHANNELS, mw.length);
        assertEquals(1210f, mw[0]);
        assertEquals(SW_FILE_CHANNELS - 2 * GUARD_CHANNELS, sw.length);
        assertEquals(2155f, sw[0]);

        InMemoryReader reader = crisReader("ES_RealLW", 1, LW_FILE_CHANNELS);
        FlatField spectrum = spectrumAt(crisData(reader, "ES_RealLW"), 0, 4, 7);
        float[] values = spectrum.getFloats(false)[0];
        assertEquals(valueAt(0, 4, 7, GUARD_CHANNELS), values[0]);
        assertEquals(LW_FILE_CHANNELS - 2 * GUARD_CHANNELS, values.length);
    }

    @Test
    void fsrSpectraHaveFullResolutionInEveryBand() throws Exception {
        float[] lw = fsrWavenumbersOf("ES_RealLW", FSR_LW_FILE_CHANNELS);
        float[] mw = fsrWavenumbersOf("ES_RealMW", FSR_MW_FILE_CHANNELS);
        float[] sw = fsrWavenumbersOf("ES_RealSW", FSR_SW_FILE_CHANNELS);

        // every band at 0.625 cm-1, guard channels skipped
        assertEquals(FSR_LW_FILE_CHANNELS - 2 * GUARD_CHANNELS, lw.length);
        assertEquals(650f, lw[0]);
        assertEquals(0.625f, lw[1] - lw[0]);
        assertEquals(FSR_MW_FILE_CHANNELS - 2 * GUARD_CHANNELS, mw.length);
        assertEquals(1210f, mw[0]);
        assertEquals(0.625f, mw[1] - mw[0]);
        assertEquals(FSR_SW_FILE_CHANNELS - 2 * GUARD_CHANNELS, sw.length);
        assertEquals(2155f, sw[0]);
        assertEquals(0.625f, sw[1] - sw[0]);
        // last real channels: 1095, 1750 and 2550 cm-1
        assertEquals(1095f, lw[lw.length - 1]);
        assertEquals(1750f, mw[mw.length - 1]);
        assertEquals(2550f, sw[sw.length - 1]);
    }

    @Test
    void spectrumAtLocationIsTheFovThere() throws Exception {
        int scans = 2;
        InMemoryReader reader = crisReader("ES_RealLW", scans, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");

        // spectrum channel 0 is the first real channel, after the guards
        int firstFileChannel = GUARD_CHANNELS;

        // every FOV of a few FORs, in both scans
        int[] forIndexes = {0, 13, FORS - 1};
        for (int scan = 0; scan < scans; scan++) {
            for (int forIndex : forIndexes) {
                for (int fov = 0; fov < FOVS; fov++) {
                    String where = "scan " + scan + " FOR " + forIndex + " FOV " + fov;
                    FlatField spectrum = spectrumAt(data, scan, forIndex, fov);
                    assertNotNull(spectrum, where);
                    float[] values = spectrum.getFloats(false)[0];
                    assertEquals(valueAt(scan, forIndex, fov, firstFileChannel), values[0], where);
                    assertEquals(valueAt(scan, forIndex, fov, firstFileChannel + 5), values[5], where);
                }
            }
        }
    }

    @Test
    void spectrumOutsideTheSwathIsNull() throws Exception {
        InMemoryReader reader = crisReader("ES_RealLW", 2, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");

        RealTuple location = new RealTuple(RealTupleType.LatitudeLongitudeTuple, new double[] {-40, 20});
        assertNull(data.getSpectrum(location));
    }

    @Test
    void spectrumAtLocationPastScan60() throws Exception {
        int scans = 62;
        InMemoryReader reader = crisReader("ES_RealLW", scans, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");

        FlatField spectrum = spectrumAt(data, 61, 20, 4);
        assertNotNull(spectrum);
        float[] values = spectrum.getFloats(false)[0];
        // compare the FOV only, whatever the channel offset (values are
        // 8 times the FOV's position plus the channel modulo 8)
        int fovFromValue = (int) (values[0] / 8);
        assertEquals(fovNumber(61, 20, 4), fovFromValue);
    }

    @Test
    void imageIsRegriddedToAMapGrid() throws Exception {
        // the regridding needs more than a few scans to find any data
        int scans = 20;
        int fileChannels = 8;
        InMemoryReader reader = crisReader("ES_RealLW", scans, fileChannels);
        CrIS_SDR_SwathAdapter adapter = swathAdapter(reader, "ES_RealLW");

        HashMap<String, double[]> subset = adapter.getDefaultSubset();
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {5, 5, 1});
        FlatField image = adapter.getData(subset);

        CoordinateSystem cs = ((FunctionType) image.getType()).getDomain().getCoordinateSystem();
        assertTrue(cs instanceof MapProjection, "grid navigation " + cs);

        // a 14.4 km grid, as HYDRA2's viewers use (map units are meters)
        Linear2DSet grid = (Linear2DSet) image.getDomainSet();
        assertEquals(14400.0, grid.getX().getStep(), 1e-6, "x step");
        assertEquals(14400.0, grid.getY().getStep(), 1e-6, "y step");

        // the grid has data where the swath is
        float[] values = image.getFloats(false)[0];
        int finite = 0;
        for (float value : values) {
            if (!Float.isNaN(value)) {
                finite++;
            }
        }
        assertTrue(finite > 0, "no data on the grid");
    }

    @Test
    void swathIsReturnedAsReadWhenRegriddingIsOff() throws Exception {
        int scans = 20;
        int fileChannels = 8;
        InMemoryReader reader = crisReader("ES_RealLW", scans, fileChannels);
        // as HYDRA2's data sources make it: its viewers regrid the swath
        CrIS_SDR_SwathAdapter adapter =
            new CrIS_SDR_SwathAdapter(reader, swathMetadata("ES_RealLW"), reader, false);

        HashMap<String, double[]> subset = adapter.getDefaultSubset();
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {5, 5, 1});
        FlatField image = adapter.getData(subset);

        // the swath domain: 3 FOVs across and 3 down per FOR, the same as
        // the adapter reports for its lengths
        int[] lengths = ((GriddedSet) image.getDomainSet()).getLengths();
        assertEquals(adapter.getXTrackLength(), lengths[0], "cross-track length");
        assertEquals(adapter.getTrackLength(), lengths[1], "track length");
        CoordinateSystem cs = ((FunctionType) image.getType()).getDomain().getCoordinateSystem();
        assertFalse(cs instanceof MapProjection, "swath navigation, not a map grid: " + cs);
    }

    /** The smooth field {@link #regriddedValuesAreWhereTheFovsWere} stores: 10 x latitude + longitude. */
    private static double smoothField(double lat, double lon) {
        return 10.0 * lat + lon;
    }

    /**
     * Each grid cell with data should hold about the value observed at its
     * location. The FOVs hold a smooth field, so a cell's value can be
     * compared with the field at the cell's center; the regridding smooths
     * over 3 x 3 cells, so allow about one grid cell (14.4 km, 0.13 degree)
     * of error in each direction. A wrong FOV order lays each FOR's rows
     * out the wrong way round in the swath, which folds the swath's
     * geolocation and puts values up to two FOVs from where they belong.
     */
    @Test
    void regriddedValuesAreWhereTheFovsWere() throws Exception {
        int scans = 20;
        int fovCount = scans * FORS * FOVS;
        float[] lons = new float[fovCount];
        float[] lats = new float[fovCount];
        float[] radiances = new float[fovCount];
        for (int scan = 0; scan < scans; scan++) {
            for (int forIndex = 0; forIndex < FORS; forIndex++) {
                for (int fov = 0; fov < FOVS; fov++) {
                    int n = fovNumber(scan, forIndex, fov);
                    lons[n] = (float) lonOf(forIndex, fov);
                    lats[n] = (float) latOf(scan, fov);
                    radiances[n] = (float) smoothField(lats[n], lons[n]);
                }
            }
        }
        InMemoryReader reader = new InMemoryReader();
        reader.addArray("ES_RealLW", new String[] {"dim0", "dim1", "dim2", "dim3"},
            new int[] {scans, FORS, FOVS, 1}, radiances);
        reader.addArray(LON, new String[] {"dim0", "dim1", "dim2"}, new int[] {scans, FORS, FOVS}, lons);
        reader.addArray(LAT, new String[] {"dim0", "dim1", "dim2"}, new int[] {scans, FORS, FOVS}, lats);
        CrIS_SDR_SwathAdapter adapter = swathAdapter(reader, "ES_RealLW");

        HashMap<String, double[]> subset = adapter.getDefaultSubset();
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {0, 0, 1});
        FlatField image = adapter.getData(subset);

        CoordinateSystem cs = ((FunctionType) image.getType()).getDomain().getCoordinateSystem();
        float[][] gridXY = ((Linear2DSet) image.getDomainSet()).getSamples(true);
        // the map projection's reference is (longitude, latitude)
        float[][] gridLonLat = cs.toReference(gridXY);
        float[] values = image.getFloats(false)[0];

        // one 14.4 km grid cell is about 0.13 degree, which moves the field
        // by up to 10 x 0.13 + 0.13
        double allowedError = 11 * 0.13;
        int withData = 0;
        int misplaced = 0;
        double worstError = 0;
        for (int cell = 0; cell < values.length; cell++) {
            if (Float.isNaN(values[cell])) {
                continue;
            }
            withData++;
            double expected = smoothField(gridLonLat[1][cell], gridLonLat[0][cell]);
            double error = Math.abs(values[cell] - expected);
            worstError = Math.max(worstError, error);
            if (error > allowedError) {
                misplaced++;
            }
        }
        assertTrue(withData > 0, "no data on the grid");
        assertEquals(0, misplaced, "cells off by more than a grid cell (worst " + worstError + ")");
    }

    /**
     * How {@code SuomiNPPDataSource} reads a CrIS image for a data choice:
     * through the three bands' aggregation, with a channel index that counts
     * across all bands, keeping radiances as read. Each band holds the same
     * radiance everywhere, {@code 1000 x band + file channel}, so the
     * regridded image shows which band and channel were read.
     */
    @Test
    void aggregateChannelIsReadFromItsBand() throws Exception {
        int scans = 20;
        String[] names = {"ES_RealLW", "ES_RealMW", "ES_RealSW"};
        int[] fileChannels = {LW_FILE_CHANNELS, MW_FILE_CHANNELS, SW_FILE_CHANNELS};

        InMemoryReader reader = crisReader("unused", scans, 1);
        MultiSpectralData[] bands = new MultiSpectralData[names.length];
        for (int band = 0; band < names.length; band++) {
            float[] radiances = new float[scans * FORS * FOVS * fileChannels[band]];
            for (int k = 0; k < radiances.length; k++) {
                // channel varies fastest in storage
                int chan = k % fileChannels[band];
                radiances[k] = 1000f * band + chan;
            }
            reader.addArray(names[band], new String[] {"dim0", "dim1", "dim2", "dim3"},
                new int[] {scans, FORS, FOVS, fileChannels[band]}, radiances);
            CrIS_SDR_Spectrum spectrum = new CrIS_SDR_Spectrum(reader, spectrumMetadata(names[band]));
            bands[band] = new CrIS_SDR_MultiSpectralData(swathAdapter(reader, names[band]), spectrum);
        }
        MultiSpectralAggr aggr = new MultiSpectralAggr(bands);

        // MW's 11th real channel: after LW's 713 real channels
        int lwChannels = LW_FILE_CHANNELS - 2 * GUARD_CHANNELS;
        int aggregateIndex = lwChannels + 10;
        assertEquals(1210f + 10 * 1.25f, aggr.getWavenumberFromChannelIndex(aggregateIndex));

        HashMap<String, double[]> subset = bands[0].getDefaultSubset();
        FlatField image = aggr.getImage(aggregateIndex, subset, "Radiance");

        float expected = 1000f * 1 + (10 + GUARD_CHANNELS);
        int withData = 0;
        for (float value : image.getFloats(false)[0]) {
            if (!Float.isNaN(value)) {
                withData++;
                assertEquals(expected, value, 1e-3);
            }
        }
        assertTrue(withData > 0, "no data on the grid");
    }

    /**
     * A spectrum asked for by swath coordinates (pixel and line, 3 of each
     * per FOR) is the spectrum of the FOV shown there.
     */
    @Test
    void spectrumAtSwathCoordinatesIsTheFovThere() throws Exception {
        int scans = 2;
        InMemoryReader reader = crisReader("ES_RealLW", scans, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");

        int[][] pixelLines = {{0, 0}, {40, 4}, {89, 5}};
        for (int[] pixelLine : pixelLines) {
            int pixel = pixelLine[0];
            int line = pixelLine[1];
            HashMap<String, double[]> subset = new HashMap<>();
            subset.put(SpectrumAdapter.x_dim_name, new double[] {pixel, pixel, 1});
            subset.put(SpectrumAdapter.y_dim_name, new double[] {line, line, 1});
            float[] values = data.getSpectrum(subset).getFloats(false)[0];

            int fov = -1;
            for (int k = 0; k < FOVS; k++) {
                int[] place = CrIS_SDR_Utility.ifov_order[k];
                if (place[0] == line % 3 && place[1] == pixel % 3) {
                    fov = k;
                }
            }
            String where = "pixel " + pixel + " line " + line;
            assertEquals(valueAt(line / 3, pixel / 3, fov, GUARD_CHANNELS), values[0], where);
        }
    }

    @Test
    void spectrumOfMoreThanOneFovIsRefused() throws Exception {
        InMemoryReader reader = crisReader("ES_RealLW", 2, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");

        HashMap<String, double[]> subset = new HashMap<>();
        subset.put(SpectrumAdapter.x_dim_name, new double[] {0, 5, 1});
        subset.put(SpectrumAdapter.y_dim_name, new double[] {0, 0, 1});
        assertThrows(Exception.class, () -> data.getSpectrum(subset));
    }

    @Test
    void subsetEndingInsideItsFirstForKeepsThatFor() {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put("Track", new double[] {0, 1, 1});
        subset.put("XTrack", new double[] {4, 4, 1});
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {5, 5, 1});

        Map<?, ?> adjusted = CrIS_SDR_SwathAdapter.atLeastOneFor(subset);

        // lines 0 to 2 are scan 0's FOR row; pixel 4 is in FOR 1 (pixels 3 to 5)
        assertArrayEquals(new double[] {0, 2, 1}, (double[]) adjusted.get("Track"));
        assertArrayEquals(new double[] {4, 5, 1}, (double[]) adjusted.get("XTrack"));
        assertArrayEquals(new double[] {5, 5, 1}, (double[]) adjusted.get(SpectrumAdapter.channelIndex_name));
        // the caller's subset is left alone
        assertArrayEquals(new double[] {0, 1, 1}, subset.get("Track"));
    }

    @Test
    void subsetCoveringWholeForsIsKept() {
        HashMap<String, double[]> subset = new HashMap<>();
        subset.put("Track", new double[] {3, 11, 1});
        subset.put("XTrack", new double[] {0, 89, 1});

        Map<?, ?> adjusted = CrIS_SDR_SwathAdapter.atLeastOneFor(subset);

        assertArrayEquals(new double[] {3, 11, 1}, (double[]) adjusted.get("Track"));
        assertArrayEquals(new double[] {0, 89, 1}, (double[]) adjusted.get("XTrack"));
    }

    @Test
    void imageOfASubsetEndingInsideItsFirstFor() throws Exception {
        int scans = 20;
        InMemoryReader reader = crisReader("ES_RealLW", scans, 8);
        CrIS_SDR_SwathAdapter adapter = swathAdapter(reader, "ES_RealLW");

        HashMap<String, double[]> subset = adapter.getDefaultSubset();
        subset.put("Track", new double[] {0, 1, 1});
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {5, 5, 1});

        // before [3158]'s fix this read a negative count of scans and threw
        assertNotNull(adapter.getData(subset));
    }

    /**
     * {@code SuomiNPPDataSource} takes the CrIS channel from the wavenumber a
     * bundle saved, when there is one, rather than its channel index, which
     * counted the guard channels before [3158].
     */
    @Test
    void savedWavenumberChoosesTheChannel() throws Exception {
        InMemoryReader reader = crisReader("ES_RealLW", 1, LW_FILE_CHANNELS);
        CrIS_SDR_MultiSpectralData data = crisData(reader, "ES_RealLW");
        HashMap<String, double[]> subset = data.getDefaultSubset();
        // an index saved before [3158] for 902.25 cm-1: (902.25 - 649.75) / 0.625
        subset.put(SpectrumAdapter.channelIndex_name, new double[] {404, 404, 1});

        HashMap<String, Object> props = new HashMap<>();
        props.put(edu.wisc.ssec.mcidasv.Constants.PROP_CHAN, 902.25f);
        int fromWavenumber = SuomiNPPDataSource.crisChannelIndex(data, props, subset);
        // (902.25 - 650) / 0.625 = 403.6, nearest channel 404 is 902.5 cm-1
        assertEquals(data.getChannelIndexFromWavenumber(902.25f), fromWavenumber);
        assertEquals(902.5f, data.getWavenumberFromChannelIndex(fromWavenumber), 1e-3);

        int withoutWavenumber = SuomiNPPDataSource.crisChannelIndex(data, null, subset);
        assertEquals(404, withoutWavenumber);
    }
}

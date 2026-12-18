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

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
// McIDAS-V [3158] start: McV's imports
//import java.util.TreeSet;
import java.util.Map;
import java.util.Set;

import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import edu.wisc.ssec.mcidasv.data.QualityFlag;
// McIDAS-V [3158] end

import ucar.ma2.Array;
import ucar.ma2.DataType;
// McIDAS-V [3158] start: McV's imports
import ucar.ma2.Index;
import ucar.ma2.IndexIterator;
// McIDAS-V [3158] end
import ucar.ma2.Range;

import ucar.nc2.Attribute;
import ucar.nc2.Dimension;
import ucar.nc2.NetcdfFile;
import ucar.nc2.Structure;
import ucar.nc2.Variable;

// McIDAS-V [3158] start: McV's class comment
/**
 * Provides a view and operations on a set of contiguous data granules as if they
 * were a single granule.
 *
 * This file needs to implement the same signatures NetCDFFile does,
 * but for aggregations of consecutive granules.
 *
 * @author tommyj
 *
 */
// McIDAS-V [3158] end
public class GranuleAggregation implements MultiDimensionReader {

    // McIDAS-V [3158]: McV's logging
    private static final Logger logger = LoggerFactory.getLogger(GranuleAggregation.class);

    // this structure holds the NcML readers that get passed in
    ArrayList<NetcdfFile> nclist = new ArrayList<NetcdfFile>();

    // this holds the MultiDimensionReaders, here NetCDFFile
    // McIDAS-V [3158]: a List, as McV's data sources pass
    List<NetCDFFile> ncdfal = null;

    // need an ArrayList for each variable hashmap structure
    ArrayList<HashMap<String, Variable>> varMapList = new ArrayList<HashMap<String, Variable>>();
    ArrayList<HashMap<String, String[]>> varDimNamesList = new ArrayList<HashMap<String, String[]>>();
    HashMap<String, String[]> varDimNames = new HashMap<String, String[]>();
    ArrayList<HashMap<String, int[]>> varDimLengthsList = new ArrayList<HashMap<String, int[]>>();
    // McIDAS-V [3158]: McV's readers give the array type as a netcdf-java DataType
    ArrayList<HashMap<String, DataType>> varDataTypeList = new ArrayList<HashMap<String, DataType>>();

    HashMap<String, HashMap<Integer, Integer>> varGranInTrackLengths = new HashMap<String, HashMap<Integer, Integer>>();
    HashMap<String, Integer> varToAggrInTrackLength = new HashMap<String, Integer>();
    HashMap<Integer, Integer> varToAggrInTrackIndex;
    HashMap<String, int[]> varAggrDimLengths = new HashMap<String, int[]>();

    // McIDAS-V [3158] start: McV's fill-scan cutting, quality flags and LUT variables

    // this object is used to handle granules like VIIRS Imagery EDRs, where scan
    // gaps of varying sizes and locations in the granule must be removed.  If
    // present, an initial read with these "cut" ranges will be done before subsetting
    Map<Integer, List<Range>> granCutRanges = new HashMap<>();
    Map<Integer, Integer> granCutScans = new HashMap<>();

    // except quality flags - only need one hashmap per aggregation
    // it maps the broken out variable name back to the original packed variable name
    Map<String, QualityFlag> qfMap = null;

    // For those variables which are assembled from other variables based on LUTs
    Map<String, float[]> lutMap = null;
    // McIDAS-V [3158] end

    // variable can have bulk array processor set by the application
    HashMap<String, RangeProcessor> varToRangeProcessor = new HashMap<String, RangeProcessor>();

    private int granuleCount = -1;
    private String inTrackDimensionName = null;
    // McIDAS-V [3158] start: McV's geolocation and cross-track dimension
    // names, product list and VIIRS switch. HYDRA2's constructors leave the
    // product list null, which reads every variable as HYDRA2 does, and
    // isVIIRS false (McV's started true, but its constructors always set it).
    //private TreeSet<String> products;
    //private String origName = null;
    private String inTrackGeoDimensionName = null;
    private String crossTrackDimensionName = null;
    private Set<String> products;
    private String origName = "";
    private boolean isVIIRS = false;

    public GranuleAggregation(List<NetCDFFile> ncdfal, Set<String> products,
                              String inTrackDimensionName, String inTrackGeoDimensionName,
                              String crossTrackDimensionName, boolean isVIIRS) throws Exception {
        if (ncdfal == null) throw new Exception("No data: empty Suomi NPP aggregation object");
        this.inTrackDimensionName = inTrackDimensionName;
        this.crossTrackDimensionName = crossTrackDimensionName;
        this.inTrackGeoDimensionName = inTrackGeoDimensionName;
        this.ncdfal = ncdfal;
        this.products = products;
        this.isVIIRS = isVIIRS;
        init(ncdfal);
    }

    public GranuleAggregation(List<NetCDFFile> ncdfal, Set<String> products,
                              String inTrackDimensionName, String inTrackGeoDimensionName,
                              String crossTrackDimensionName) throws Exception {
        this(ncdfal, products, inTrackDimensionName, inTrackGeoDimensionName, crossTrackDimensionName, false);
    }

    public GranuleAggregation(List<NetCDFFile> ncdfal, Set<String> products,
                              String inTrackDimensionName, String crossTrackDimensionName) throws Exception {
        this(ncdfal, products, inTrackDimensionName, inTrackDimensionName, crossTrackDimensionName, false);
    }

    public GranuleAggregation(List<NetCDFFile> ncdfal, Set<String> products,
                              String inTrackDimensionName, String crossTrackDimensionName, boolean isEDR) throws Exception {
        this(ncdfal, products, inTrackDimensionName, inTrackDimensionName, crossTrackDimensionName, isEDR);
    }
    // McIDAS-V [3158] end

    public GranuleAggregation(ArrayList<NetCDFFile> ncdfal, String inTrackDimensionName) throws Exception {
        if (ncdfal == null) throw new Exception("No data: empty Suomi NPP aggregation object");
        this.inTrackDimensionName = inTrackDimensionName;
        // McIDAS-V [3158]: McV's getInTrackIndex looks for some geolocation
        // variables' in-track dimension under this name
        this.inTrackGeoDimensionName = inTrackDimensionName;
        this.ncdfal = ncdfal;
        init(ncdfal);
    }

    public GranuleAggregation(ArrayList<NetCDFFile> ncdfal, HashMap<Integer, Integer> varToInTrackIndex) throws Exception {
        if (ncdfal == null) throw new Exception("No data: empty Suomi NPP aggregation object");
        this.varToAggrInTrackIndex = varToInTrackIndex;
        this.ncdfal = ncdfal;
        init(ncdfal);
    }

    // McIDAS-V [3158] start: DataType, see the fields; quality flag and LUT
    // names give the type, dimension names and lengths of the variable they
    // read
    public DataType getArrayType(String array_name) {
        array_name = mapNameIfQualityFlag(array_name);
        array_name = mapNameIfLUTVar(array_name);
        return varDataTypeList.get(0).get(array_name);
    }

    public String[] getDimensionNames(String array_name) {
        array_name = mapNameIfQualityFlag(array_name);
        array_name = mapNameIfLUTVar(array_name);
        return varDimNames.get(array_name);
    }

    public int[] getDimensionLengths(String array_name) {
        array_name = mapNameIfQualityFlag(array_name);
        array_name = mapNameIfLUTVar(array_name);
        return varAggrDimLengths.get(array_name);
    }

    private String mapNameIfQualityFlag(String array_name) {
        // only applies if name is from a packed quality flag
        // we pull data from the "mapped" variable name, a packed byte
        if (qfMap != null) {
            if (qfMap.containsKey(array_name)) {
                origName = array_name;
                QualityFlag qf = qfMap.get(array_name);
                String mappedName = qf.getPackedName();
                logger.debug("Key: " + array_name + " mapped to: " + mappedName);
                return mappedName;
            }
        }
        return array_name;
    }

    private String mapNameIfLUTVar(String array_name) {
        // only applies if name is from a LUT pseudo variable
        // we pull data from a "mapped" variable name, and apply a LUT to that variable

        if (lutMap != null) {
            if (lutMap.containsKey(array_name)) {
                origName = array_name;
                String mappedName = array_name.substring(0, array_name.length() - 3);
                logger.debug("Key: " + array_name + " mapped to: " + mappedName);
                return mappedName;
            }
        }
        return array_name;
    }
    // McIDAS-V [3158] end

    public float[] getFloatArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
        return (float[]) readArray(array_name, start, count, stride, null);
    }

    // McIDAS-V [3158] start: readArray always returns float[] (McV's output),
    // so casting it, as HYDRA2's getters do, threw for every other type.
    // These read the variable in its own type instead, as HYDRA2's
    // aggregation does when there is no range processor (SwathNavigation asks
    // for int and double geolocation this way).
    //public int[] getIntArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
    //    return (int[]) readArray(array_name, start, count, stride, null);
    //}
    public int[] getIntArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
        int[] values = (int[]) readArrayAsStored(array_name, start, count, stride, Integer.TYPE);
        return values;
    }

    public double[] getDoubleArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
        double[] values = (double[]) readArrayAsStored(array_name, start, count, stride, Double.TYPE);
        return values;
    }

    public short[] getShortArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
        short[] values = (short[]) readArrayAsStored(array_name, start, count, stride, Short.TYPE);
        return values;
    }

    public byte[] getByteArray(String array_name, int[] start, int[] count, int[] stride) throws Exception {
        byte[] values = (byte[]) readArrayAsStored(array_name, start, count, stride, Byte.TYPE);
        return values;
    }

    /**
     * Reads {@code array_name} from every granule in the request and returns
     * the values in the variable's own Java type, unprocessed: an
     * {@code int[]} for {@code Integer.TYPE} and so on. Unsigned data come
     * back in their signed Java type (an unsigned short as {@code short[]}).
     * A range processor registered for the variable is not applied: callers
     * such as SwathNavigation scale the values themselves, and another
     * adapter on the same variable may have registered one.
     *
     * @param elementType Java type the caller expects, such as {@code Integer.TYPE}.
     * @return Array of {@code elementType}, granules concatenated in track order.
     * @throws IllegalArgumentException if the variable isn't stored as
     *         {@code elementType}.
     */
    private Object readArrayAsStored(String array_name, int[] start, int[] count, int[] stride, Class<?> elementType) throws Exception {
        Class<?> storedType = getArrayType(array_name).getPrimitiveClassType();
        if (storedType != elementType) {
            throw new IllegalArgumentException(array_name + " is stored as " + storedType + ", not " + elementType);
        }
        Object values = readArray(array_name, start, count, stride, null, true);
        return values;
    }
    // McIDAS-V [3158] end

    public Object getArray(String array_name, int[] start, int[] count, int[] stride, Object obj) throws Exception {
        return readArray(array_name, start, count, stride, obj);
    }

    public HDFArray getGlobalAttribute(String attr_name) throws Exception {
        throw new Exception("GranuleAggregation.getGlobalAttributes: Unimplemented");
    }

    public HDFArray getArrayAttribute(String array_name, String attr_name) throws Exception {
        Variable var = varMapList.get(0).get(array_name);
        if (var == null) return null;

        Attribute attr = var.findAttribute(attr_name);
        if (attr == null) return null;

        Array attrVals = attr.getValues();
        DataType dataType = attr.getDataType();
        Object array = attrVals.copyTo1DJavaArray();

        HDFArray harray = null;

        if (dataType.getPrimitiveClassType() == Float.TYPE) {
            harray = HDFArray.make((float[]) array);
        } else if (dataType.getPrimitiveClassType() == Double.TYPE) {
            harray = HDFArray.make((double[]) array);
        } else if (dataType == DataType.STRING) {
            harray = HDFArray.make((String[]) array);
        } else if (dataType.getPrimitiveClassType() == Short.TYPE) {
            harray = HDFArray.make((short[]) array);
        } else if (dataType.getPrimitiveClassType() == Integer.TYPE) {
            harray = HDFArray.make((int[]) array);
        }
        return harray;
    }

    public Number getAttributeValue(String path, String attrName) throws Exception {
        return null;
    }

    public void close() throws Exception {
        // close each NetCDF file
        for (NetcdfFile n : nclist) {
            n.close();
        }
    }

    // McIDAS-V [3158]: a List, see the fields
    private void init(List<NetCDFFile> ncdfal) throws Exception {

        // make a NetCDFFile object from the NcML for each granule
        for (NetCDFFile n : ncdfal) {
            NetcdfFile ncfile = n.getNetCDFFile();
            nclist.add(ncfile);
        }

        granuleCount = nclist.size();

        // McIDAS-V [3158] start: McV looks at every granule, not only the
        // first (some MODIS granules have slightly different lengths), and
        // finds the VIIRS fill scans to cut. HYDRA2's:
        //NetcdfFile ncfile = nclist.get(0); //All files have to have same structure
        //Iterator<Variable> varIter = ncfile.getVariables().iterator();
        //while (varIter.hasNext()) {
        //    Variable var = varIter.next();
        //    varAggrDimLengths.put(var.getFullName(), new int[var.getRank()]);
        //    varGranInTrackLengths.put(var.getFullName(), new HashMap<Integer, Integer>());
        //}
        NetcdfFile ncfile = null;
        for (int ncIdx = 0; ncIdx < nclist.size(); ncIdx++) {

            // good place to initialize the cut Range ArrayList for each granule
            Integer granuleIndex = Integer.valueOf(ncIdx);
            List<Range> al = new ArrayList<>();

            int cutScanCount = 0;

            ncfile = nclist.get(ncIdx);

            Iterator<Variable> varIter = ncfile.getVariables().iterator();
            while (varIter.hasNext()) {
                Variable var = varIter.next();
                logger.trace("Variable " + var.getShortName() + ", Rank: " + var.getRank());
                varAggrDimLengths.put(var.getFullName(), new int[var.getRank()]);
                varGranInTrackLengths.put(var.getFullName(), new HashMap<Integer, Integer>());

                // Here, let's try to check the data for EDR fill lines
                // and if found, try to handle it by simply adjusting the dimensions
                // for this granule.  Sound like a plan?  We'll see...

                // TJJ May 2016
                // "simply adjusting the dimensions" he says
                // Anyway, we now do this check for EDRs and SDRs, it can manifest for both

                if (isVIIRS) {

                    // look through lat grid, look for missing scans
                    String varName = var.getShortName();
                    if (varName.endsWith("Latitude")) {
                        // iterate through the scan lines, looking for fill lines
                        // NOTE: we only need to check the first column! so set
                        // up an appropriate Range to cut the read down significantly
                        int[] shape = var.getShape();
                        List<Range> alr = new ArrayList<>();
                        alr.add(new Range(0, shape[0] - 1, 1));
                        alr.add(new Range(0, 1, 1));
                        Array a = var.read(alr);
                        int granLength = shape[0];
                        int scanLength = shape[1];
                        Index index = a.getIndex();
                        float fVal = 0.0f;

                        int rangeOffset = 0;
                        boolean prvScanWasCut = false;
                        boolean needClosingRange = false;
                        boolean hadCutRanges = false;
                        boolean someMissing = false;

                        for (int i = 0; i < shape[0]; i++) {

                            someMissing = false;
                            fVal = a.getFloat(index.set(i, 0));
                            if (fVal < -90.0f) {
                                someMissing = true;
                            }

                            if (someMissing) {
                                hadCutRanges = true;
                                cutScanCount++;
                                logger.trace("Found a cut scan " + i + ", last val: " + fVal);
                                if ((prvScanWasCut) || (i == 0)) {
                                    if (i == 0) {
                                        rangeOffset = 0;
                                    } else {
                                        rangeOffset = i + 1;
                                    }
                                } else {
                                    try {
                                        // We are using 2D ranges
                                        logger.trace("Adding Range: " + rangeOffset
                                            + ", " + (i - 1) + ", 1");
                                        al.add(new Range(rangeOffset, i - 1, 1));
                                        logger.trace("Adding Range: " + 0 + ", "
                                            + (scanLength - 1) + ", 1");
                                        al.add(new Range(0, scanLength - 1, 1));
                                    } catch (Exception e) {
                                        logger.trace("problem creating range", e);
                                    }
                                    rangeOffset = i;
                                }
                                prvScanWasCut = true;
                            } else {
                                prvScanWasCut = false;
                            }

                            // check to see if closing Range needed, good data at end
                            if ((! prvScanWasCut) && (i == (granLength - 1))) {
                                if (hadCutRanges) {
                                    needClosingRange = true;
                                }
                            }
                        }

                        if (needClosingRange) {
                            // We are using 2D ranges
                            logger.trace("Adding closing cut range: " + rangeOffset + ", " + (shape[0] - 1) + ", 1");
                            al.add(new Range(rangeOffset, shape[0] - 1, 1));
                            al.add(new Range(0, scanLength - 1, 1));
                        }

                        // if only one contiguous range, process as a normal clean granule
                        if (! hadCutRanges) {
                            al.clear();
                        }

                        logger.debug("Total scans cut this granule: " + cutScanCount);

                    }
                }
            }
            granCutScans.put(granuleIndex, Integer.valueOf(cutScanCount));
            granCutRanges.put(granuleIndex, al);
        }
        // McIDAS-V [3158] end


        for (int ncIdx = 0; ncIdx < nclist.size(); ncIdx++) {

            ncfile = nclist.get(ncIdx);

            HashMap<String, Variable> varMap = new HashMap<String, Variable>();
            HashMap<String, int[]> varDimLengths = new HashMap<String, int[]>();
            // McIDAS-V [3158]: DataType, see the fields
            HashMap<String, DataType> varDataType = new HashMap<String, DataType>();

            // McIDAS-V [3158]: declared here, see the first pass above
            Iterator<Variable> varIter = ncfile.getVariables().iterator();
            int varInTrackIndex = -1;
            while (varIter.hasNext()) {
                Variable var = (Variable) varIter.next();

                // McIDAS-V [3158] start: McV's product filter, when a
                // product list was given
                if (products != null) {
                    boolean foundProduct = false;
                    for (String s : products) {
                        if (s.contains(var.getFullName())) {
                            logger.trace("Valid product: " + var.getFullName());
                            foundProduct = true;
                            break;
                        }
                    }

                    if (! foundProduct) {
                        logger.trace("Skipping variable: " + var.getFullName());
                        continue;
                    }
                }
                // McIDAS-V [3158] end

                if (var instanceof Structure) {
                    // simply skip these, applicable only to IASI far as I know
                    continue;
                }

                int rank = var.getRank();

                // bypass any less-than-2D variables for now...
                if (rank < 2) {
                    continue;
                }

                String varName = var.getFullName();
                varMap.put(varName, var);
                Iterator<Dimension> dimIter = var.getDimensions().iterator();
                String[] dimNames = new String[rank];
                int[] dimLengths = new int[rank];
                int cnt = 0;
                // McIDAS-V [3158]: McV's filter for variables not on the swath dimensions
                boolean notDisplayable = false;
                varInTrackIndex = getInTrackIndex(var);

                while (dimIter.hasNext()) {
                    Dimension dim = dimIter.next();
                    String s = dim.getShortName();
                    dimNames[cnt] = s;
                    dimLengths[cnt] = dim.getLength();

                    if ((s != null) && (!s.isEmpty())) {
                        // McIDAS-V [3158] start: McV's filter, when a product
                        // list was given: the first dimension must be the
                        // in-track one, a band, or (for geolocation) any
                        if ((products != null) &&
                                (! s.equals(inTrackDimensionName)) &&
                                ((! s.startsWith("Band")) && (cnt == 0)) &&
                                (! varName.endsWith("Latitude")) &&
                                (! varName.endsWith("latitude")) &&
                                (! varName.endsWith("Latitude_TC")) &&
                                (! varName.endsWith("Longitude")) &&
                                (! varName.endsWith("longitude")) &&
                                (! varName.endsWith("Longitude_TC")) &&
                                (! s.equals(crossTrackDimensionName))) {
                            notDisplayable = true;
                            break;
                        }
                        // McIDAS-V [3158] end
                    } else {
                        String dimName = "dim" + cnt;
                        dimNames[cnt] = dimName;
                    }
                    cnt++;
                }

                // McIDAS-V [3158] start: skip variables not on the swath
                // dimensions, and take the cut fill scans off the in-track
                // length (only for a known in-track dimension: McV's did it
                // before checking, which threw for an unknown one)
                if (notDisplayable) continue;

                int cutScans = 0;
                if (! granCutScans.isEmpty() && granCutScans.containsKey(ncIdx)) {
                    cutScans = granCutScans.get(Integer.valueOf(ncIdx));
                } else {
                    granCutScans.put(Integer.valueOf(ncIdx), Integer.valueOf(0));
                }

                if (varInTrackIndex >= 0) {
                    dimLengths[varInTrackIndex] = dimLengths[varInTrackIndex] - cutScans;
                }
                // McIDAS-V [3158] end

                varDimNames.put(varName, dimNames);
                // McIDAS-V [3158]: DataType, see the fields
                varDataType.put(varName, var.getDataType());


                int[] aggrDimLengths = varAggrDimLengths.get(varName);
                for (int i = 0; i < rank; i++) {
                    if (i == varInTrackIndex) {
                        aggrDimLengths[i] += dimLengths[i];
                    } else {
                        aggrDimLengths[i] = dimLengths[i];
                    }
                }

                if (varInTrackIndex < 0) {
                    continue;
                }

                HashMap<Integer, Integer> granIdxToInTrackLen = varGranInTrackLengths.get(varName);
                granIdxToInTrackLen.put(ncIdx, Integer.valueOf(dimLengths[varInTrackIndex]));

                dimLengths[varInTrackIndex] = dimLengths[varInTrackIndex] * granuleCount;
                // McIDAS-V [3158]: DataType, see the fields
                varDataType.put(varName, var.getDataType());
            }

            // add the new hashmaps to our enclosing lists
            varMapList.add(varMap);
            varDimNamesList.add(varDimNames);
            varDataTypeList.add(varDataType);

            varDimLengthsList.add(varDimLengths);
        }
    }

    /**
     * Based on the names of the variable dimensions, determine the in-track index
     *
     * @param v the Variable
     * @return correct index (0 or greater), or -1 if error
     */

    private int getInTrackIndex(Variable v) {

        int index = -1;
        boolean is2D = false;
        boolean is3D = false;

        String inTrackName = inTrackDimensionName;

        // typical sanity check
        if (v == null) return index;

        // McIDAS-V [3158] start: McV's geolocation dimension name. VIIRS
        // geolocation outside All_Data (and NASA L1B's observation_data) is
        // on inTrackGeoDimensionName.
        if ((v.getFullName().endsWith("Latitude")) ||
                (v.getFullName().endsWith("Latitude_TC")) ||
                (v.getFullName().endsWith("Longitude")) ||
                (v.getFullName().endsWith("latitude")) ||
                (v.getFullName().endsWith("longitude")) ||
                (v.getFullName().endsWith("Longitude_TC"))) {
            if ((v.getFullName().startsWith("All_Data")) ||
                    (v.getFullName().startsWith("observation_data"))) {
                inTrackName = inTrackDimensionName;
            } else {
                inTrackName = inTrackGeoDimensionName;
            }
        }
        // McIDAS-V [3158] end

        // pull out the dimensions
        List<Dimension> dList = v.getDimensions();

        // right now, we only handle 2D and 3D variables.
        // TJJ XXX it does get trickier, and we will have to expand this
        // to deal with for example CrIS data...
        int numDimensions = dList.size();

        if (inTrackDimensionName == null) {
            Integer dims = Integer.valueOf(numDimensions);
            if (varToAggrInTrackIndex.containsKey(dims)) {
                int inTrackIndex = varToAggrInTrackIndex.get(dims);
                return inTrackIndex;
            } else {
                return 0;
            }
        }

        // the only 4D data right now is CrIS, return 0
        if (numDimensions == 4) return 0;

        if ((numDimensions == 2) || (numDimensions == 3)) {
            if (numDimensions == 2) is2D = true;
            if (numDimensions == 3) is3D = true;
        } else {
            return index;
        }

        // if the data is 2D, we use the SwathAdapter class,
        // if 3D, we use the SpectrumAdapter class
        for (int i = 0; i < numDimensions; i++) {
            if (is2D) {
                // XXX TJJ - if empty name, in-track index is 0
                if ((dList.get(i).getShortName() == null) || (dList.get(i).getShortName().isEmpty())) {
                    return 0;
                }
                if (dList.get(i).getShortName().equals(inTrackName)) {
                    index = i;
                    break;
                }
            }
            if (is3D) {
                // XXX TJJ - if empty name, in-track index is 0
                if ((dList.get(i).getShortName() == null) || (dList.get(i).getShortName().isEmpty())) {
                    return 0;
                }
                if (dList.get(i).getShortName().equals(inTrackName)) {
                    index = i;
                    break;
                }
            }
        }

        // hopefully we found the right one
        return index;
    }

    private Object readArray(String array_name, int[] start, int[] count, int[] stride, Object obj) throws Exception {
        return readArray(array_name, start, count, stride, obj, false);
    }

    // McIDAS-V [3158]: asStored returns the values in the variable's own type,
    // without range processing, for readArrayAsStored
    private synchronized Object readArray(String array_name, int[] start, int[] count, int[] stride, Object obj, boolean asStored) throws Exception {

        // McIDAS-V [3158] start: quality flag and LUT names read the variable
        // they map to; mapName keeps the name asked for, for processArray
        String mapName = array_name;
        array_name = mapNameIfQualityFlag(array_name);
        array_name = mapNameIfLUTVar(array_name);
        // McIDAS-V [3158] end

        // how many dimensions are we dealing with
        int dimensionCount = start.length;

        // pull out a representative variable so we can determine which index is in-track
        Variable vTmp = varMapList.get(0).get(array_name);
        int vInTrackIndex = getInTrackIndex(vTmp);

        int loGranuleId = 0;
        int hiGranuleId = 0;

        HashMap<Integer, Integer> granIdxToInTrackLen = varGranInTrackLengths.get(array_name);
        int numGrans = granIdxToInTrackLen.size();

        int[] vGranuleLengths = new int[numGrans];
        for (int k = 0; k < numGrans; k++) {
            vGranuleLengths[k] = granIdxToInTrackLen.get(k);
        }

        // calculate variable read ranges for individual granules in this aggregation
        Granule aggrGran = new Granule();
        for (int k = 0; k < vGranuleLengths.length; k++) {
            aggrGran.add(new Granule(vGranuleLengths[k]));
        }
        // McIDAS-V [3158] start: read only the lines that exist. A caller can
        // ask for more when VIIRS fill scans were cut after it counted the
        // lines (3072 asked for, 3056 left); HYDRA2's Granule then runs past
        // the last granule.
        //ArrayList<SegmentRange> ranges = aggrGran.getGranulesRanges(start[vInTrackIndex], count[vInTrackIndex], stride[vInTrackIndex]);
        int inTrackCount = count[vInTrackIndex];
        int linesThatFit = (aggrGran.trackLen - 1 - start[vInTrackIndex]) / stride[vInTrackIndex] + 1;
        if (inTrackCount > linesThatFit) {
            logger.debug("readArray: " + inTrackCount + " lines asked for, " + linesThatFit + " exist");
            inTrackCount = linesThatFit;
        }
        ArrayList<SegmentRange> ranges = aggrGran.getGranulesRanges(start[vInTrackIndex], inTrackCount, stride[vInTrackIndex]);
        // McIDAS-V [3158] end
        int granuleSpan = ranges.size();
        loGranuleId = ranges.get(0).granIdx;
        hiGranuleId = ranges.get(granuleSpan - 1).granIdx;

        Range[][] rangeSet = new Range[granuleSpan][dimensionCount];

        for (int i = 0; i < granuleSpan; i++) {
            for (int j = 0; j < dimensionCount; j++) {
                if (j != vInTrackIndex) {
                    rangeSet[i][j] = new Range(start[j], start[j] + (count[j] - 1) * stride[j], stride[j]);
                } else {
                    SegmentRange segRng = ranges.get(i);
                    Range rng = segRng.range;
                    rangeSet[i][j] = segRng.range;
                }
            }
        }


        int totalLength = 0;
        int rangeListCount = 0;
        ArrayList<Array> arrayList = new ArrayList<Array>();
        // McIDAS-V [3158]: the granule each array was read from, for its range
        // processor (a stride longer than a granule can skip granules, see
        // Granule.getGranulesSpanned)
        List<Integer> arrayGranules = new ArrayList<>();
        for (int j = 0; j < granuleSpan; j++) {
            int granIdx = ranges.get(j).granIdx;
            Variable var = varMapList.get(granIdx).get(array_name);

            if (var instanceof Structure) {
                // what to do here?
            } else {
                ArrayList<Range> rangeList = new ArrayList<Range>();
                for (int dimensionIdx = 0; dimensionIdx < dimensionCount; dimensionIdx++) {
                    rangeList.add(dimensionIdx, rangeSet[rangeListCount][dimensionIdx]);
                }
                rangeListCount++;

                // McIDAS-V [3158] start: McV's fill-scan cutting. The granule
                // lengths above already leave the cut scans out, so rangeList
                // indexes the granule with them removed. HYDRA2's:
                //Array subarray = var.read(rangeList);
                Array subarray;

                // If there were chunks of fill data to remove...
                List<Range> al = granCutRanges.get(Integer.valueOf(granIdx));
                if (! al.isEmpty()) {
                    List<Variable> varChunks = new ArrayList<>();
                    for (int rangeCount = 0; rangeCount < al.size(); rangeCount += 2) {
                        List<Range> rl = new ArrayList<>();
                        rl.add(al.get(rangeCount));
                        rl.add(al.get(rangeCount + 1));
                        varChunks.add(var.section(rl));
                    }

                    int[] newShape = var.getShape();
                    int cutScans = granCutScans.get(granIdx);
                    newShape[0] = newShape[0] - cutScans;
                    logger.trace("New Shape: " + newShape[0] + ", " + newShape[1]);
                    Array single = Array.factory(var.getDataType(), newShape);

                    // now read variable chunk data into single contiguous array
                    int idx = 0;
                    for (Variable v : varChunks) {
                        Array data = v.read();
                        IndexIterator ii = data.getIndexIterator();
                        while (ii.hasNext()) {
                            // McIDAS-V [3158]: through double, which holds
                            // every int, float and double value exactly
                            // (float rounded ints over 2^24)
                            //single.setFloat(idx, ii.getFloatNext());
                            single.setDouble(idx, ii.getDoubleNext());
                            idx++;
                        }
                    }

                    // finally, apply subset ranges
                    subarray = single.section(rangeList);
                    logger.debug("Size of final data array: " + subarray.getSize());
                } else {
                    subarray = var.read(rangeList);
                }
                // McIDAS-V [3158] end
                totalLength += subarray.getSize();
                arrayList.add(subarray);
                arrayGranules.add(granIdx); // McIDAS-V [3158]
            }
        }


        // last, concatenate the individual NetCDF arrays pulled out

        // McIDAS-V [3158] start: McV's output, always float[]: unsigned short
        // and byte data are widened to int[] for McV's range processing
        // (unsigned shorts, quality flags, LUTs); other types keep their own
        // type when there is a range processor, and are converted to float
        // when there isn't. HYDRA2 keeps the variable's type when there is no
        // range processor. The subset (obj) goes to the range processor, as
        // in HYDRA2; see processArray.
        DataType arrayType = getArrayType(array_name);
        RangeProcessor rngProcessor = varToRangeProcessor.get(array_name);

        // TJJ May 2016
        // I'm starting to think there may be a bug in the Java NetCDF section/subarray
        // code - I have chased this quite a bit with no solution, the total length
        // sectioned out sometimes exceeds the total requested. It's almost as if a
        // previous section length is retained. Anyway, as a hack for now I will just
        // truncate if this occurs. We also need to watch for overflow in the arraycopy
        // calls below

        if (count.length < 3) {
            if (totalLength > (count[0] * count[1])) {
                totalLength = count[0] * count[1];
            }
        }

        // McIDAS-V [3158] start: for readArrayAsStored, copy each granule's
        // values into one array of their own type
        if (asStored) {
            Class<?> elementType = arrayList.get(0).getElementType();
            Object storedArray = java.lang.reflect.Array.newInstance(elementType, totalLength);
            int storedPos = 0;
            int storedRemaining = totalLength;
            for (Array a : arrayList) {
                Object granuleValues = a.copyTo1DJavaArray();
                // the hack above may have cut totalLength short
                int copyLength = (int) Math.min(a.getSize(), storedRemaining);
                System.arraycopy(granuleValues, 0, storedArray, storedPos, copyLength);
                storedPos += copyLength;
                storedRemaining -= copyLength;
            }
            return storedArray;
        }
        // McIDAS-V [3158] end

        float[] finalArray = new float[totalLength];

        int destPos = 0;

        int remaining = totalLength;
        for (int k = 0; k < arrayList.size(); k++) {
            Array a = arrayList.get(k);
            int granIdx = arrayGranules.get(k);
            Object newPrim = null;
            if (a.getDataType() == DataType.USHORT) {
                int[] intArr = new int[totalLength];
                short[] ushorts = (short[]) a.copyTo1DJavaArray();
                for (int i = 0; i < ushorts.length; i++) {
                    short tmp = ushorts[i];
                    if (tmp < 0) {
                        intArr[i] = Short.toUnsignedInt(tmp);
                    } else {
                        intArr[i] = tmp;
                    }
                }
                newPrim = intArr;
            } else if (a.getDataType() == DataType.UBYTE) {
                arrayType = DataType.UBYTE;
                int[] intArr = new int[totalLength];
                byte[] ubytes = (byte[]) a.copyTo1DJavaArray();
                for (int i = 0; i < ubytes.length; i++) {
                    byte tmp = ubytes[i];
                    if (tmp < 0) {
                        intArr[i] = Byte.toUnsignedInt(tmp);
                    } else {
                        intArr[i] = tmp;
                    }
                }
                newPrim = intArr;
            } else if (rngProcessor != null) {
                // short[], byte[], int[], float[] or double[], for the range
                // processor's method for that type (converted to float first,
                // processArray's casts failed for all but float)
                newPrim = a.copyTo1DJavaArray();
            } else {
                newPrim = a.get1DJavaArray(DataType.FLOAT);
            }

            Object primArray = processArray(
                mapName, arrayType, granIdx, newPrim, rngProcessor, obj
            );

            if (primArray != null) {
                // the range processors return float[], except for double
                // data; widened unsigned data without a processor is int[]
                float[] floats = toFloats(primArray);
                if (a.getSize() > remaining) {
                    System.arraycopy(floats, 0, finalArray, destPos, remaining);
                } else {
                    System.arraycopy(floats, 0, finalArray, destPos, (int) a.getSize());
                }
                destPos += a.getSize();
                remaining -= (int) a.getSize();
            }
        }

        return finalArray;
        // McIDAS-V [3158] end
    }

    // McIDAS-V [3158] start: McV's quality flag and LUT setters, and its typed
    // getVarMap
    public void setQfMap(Map<String, QualityFlag> qfMap) {
        this.qfMap = qfMap;
    }

    public void setLUTMap(Map<String, float[]> lutMap) {
        this.lutMap = lutMap;
    }

    public Map<String, Variable> getVarMap() {
        return varMapList.get(0);
    }
    // McIDAS-V [3158] end

    public boolean hasArray(String name) {
        if (varMapList.get(0).get(name) == null) {
            return false;
        } else {
            return true;
        }
    }

    // McIDAS-V [3158]: a List, see the fields
    public List<NetCDFFile> getReaders() {
        return this.ncdfal;
    }

    // McIDAS-V [3158] start: McV's range processing (unsigned shorts, quality
    // flags, LUTs), dispatched on the values' Java type as HYDRA2's is, with
    // the subset (obj) passed on as HYDRA2 does. Unsigned short and byte
    // data arrive widened to int[] (see readArray); arrayType tells them apart.
    //private Object processArray(Class arrayType, int granIdx, Object values, RangeProcessor rngProcessor, Object obj) {
    /* pass individual granule pieces just read from dataset through the RangeProcessor */
    private Object processArray(String mapName, DataType arrayType, int granIdx, Object values, RangeProcessor rngProcessor, Object obj) {

        if (rngProcessor == null) {
            return values;
        }

        AggregationRangeProcessor aggRangeProc = (AggregationRangeProcessor) rngProcessor;
        aggRangeProc.setWhichRangeProcessor(granIdx);

        HashMap subset = (HashMap) obj;
        boolean isLUT = (lutMap != null) && lutMap.containsKey(mapName);
        // the name asked for, not origName: origName stays set after a
        // quality flag is read, so other arrays would be decoded as that flag
        boolean isQualityFlag = (qfMap != null) && qfMap.containsKey(mapName);

        Object outArray = null;

        if (values instanceof short[]) {
            if (isLUT) {
                outArray = rngProcessor.processRangeApplyLUT((short[]) values, lutMap.get(mapName));
            } else {
                outArray = rngProcessor.processRange((short[]) values, subset);
            }
        } else if (values instanceof byte[]) {
            if (isQualityFlag) {
                // quality flags are bit fields: widen as unsigned, as for UBYTE
                byte[] bytes = (byte[]) values;
                int[] ints = new int[bytes.length];
                for (int i = 0; i < bytes.length; i++) {
                    ints[i] = Byte.toUnsignedInt(bytes[i]);
                }
                outArray = rngProcessor.processRangeQualityFlag(ints, subset, qfMap.get(mapName));
            } else {
                outArray = rngProcessor.processRange((byte[]) values, subset);
            }
        } else if (values instanceof int[]) {
            int[] ints = (int[]) values;
            if (arrayType == DataType.USHORT) {
                if (isLUT) {
                    outArray = aggRangeProc.processRangeUshortsApplyLUT(ints, lutMap.get(mapName));
                } else {
                    outArray = aggRangeProc.processRangeUshort(ints, subset);
                }
            } else if (isQualityFlag) {
                outArray = rngProcessor.processRangeQualityFlag(ints, subset, qfMap.get(mapName));
            } else {
                // int data, or unsigned bytes already widened
                outArray = rngProcessor.processRange(ints, subset);
            }
        } else if (values instanceof float[]) {
            outArray = rngProcessor.processRange((float[]) values, subset);
        } else if (values instanceof double[]) {
            outArray = rngProcessor.processRange((double[]) values, subset);
        }

        return outArray;
    }

    /**
     * {@code values} (a float[], int[] or double[]) as float[], for McV's
     * output, which is always float[].
     */
    private static float[] toFloats(Object values) {
        float[] floats;
        if (values instanceof int[]) {
            int[] ints = (int[]) values;
            floats = new float[ints.length];
            for (int i = 0; i < ints.length; i++) {
                floats[i] = ints[i];
            }
        } else if (values instanceof double[]) {
            double[] doubles = (double[]) values;
            floats = new float[doubles.length];
            for (int i = 0; i < doubles.length; i++) {
                floats[i] = (float) doubles[i];
            }
        } else {
            floats = (float[]) values;
        }
        return floats;
    }
    // McIDAS-V [3158] end

    /* Application can supply a RangeProcessor for a variable 'arrayName'.
     *  This effectively applies rangeProcessor to individual granule segments *prior* to assembling the
     *  aggregated array. This is necessary, for example, when individual granules may have difference calibration
     *  parameter values.
     */
    public void addPreProcessor(String arrayName, RangeProcessor rangeProcessor) {
        varToRangeProcessor.put(arrayName, rangeProcessor);
    }

    public RangeProcessor getPreProcessor(String arrayName) {
        return varToRangeProcessor.get(arrayName);
    }

}

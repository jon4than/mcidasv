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

// McIDAS-V [3158]: no imports from HYDRA2's data model (edu.wisc.ssec.hydra.data): the contexts are keyed on Object,
// so McV's previews (IDV DataSource and DataCategory) and HYDRA2's (its DataSource and DataGroup) share this class
// without the reader layer depending on HYDRA2's UI packages.

import java.util.HashMap;
import java.util.Iterator;
import java.util.Set;

public class HydraContext {

    // McIDAS-V [3158] start: keys are Object (see the imports)
    private static HashMap<Object, HydraContext> dataSourceToContextMap = new HashMap<Object, HydraContext>();
    private static HashMap<Object, HydraContext> dataChoiceToContextMap = new HashMap<Object, HydraContext>();
    private static HashMap<Object, HydraContext> dataCategoryToContextMap = new HashMap<Object, HydraContext>();

    private static HashMap<Object, HashMap<Object, HydraContext>> contextMap = new HashMap<Object, HashMap<Object, HydraContext>>();

    /**
     * Shared by every preview while a VIIRS formula is being built (see {@code RGBCompositeControl}), so one region
     * applies to all of its channels.
     */
    private static HydraContext sharedContext = null;
    // McIDAS-V [3158] end

    private MultiDimensionSubset subset = null;
    private Object selectBox = null;

    Object dataSource = null; // McIDAS-V [3158]: Object, see the imports

    private static HydraContext lastManual = null;

    // McIDAS-V [3158]: Object parameters, see the imports
    public static HydraContext getHydraContext(Object source, Object dataCategory) {
        if (dataCategory == null) {
            return getHydraContext(source);
        }
        if (contextMap.containsKey(source)) {
            if ((contextMap.get(source)).containsKey(dataCategory)) {
                return contextMap.get(source).get(dataCategory);
            } else {
                HashMap catMap = contextMap.get(source);
                HydraContext hydraContext = new HydraContext();
                hydraContext.dataSource = source;
                catMap.put(dataCategory, hydraContext);
                return hydraContext;
            }
        } else {
            HydraContext hydraContext = new HydraContext();
            hydraContext.dataSource = source;
            HashMap catMap = new HashMap();
            catMap.put(dataCategory, hydraContext);
            contextMap.put(source, catMap);
            return hydraContext;
        }
    }

    // McIDAS-V [3158]: Object parameter, see the imports
    public static HydraContext getHydraContext(Object source) {
        if (dataSourceToContextMap.isEmpty()) {
            HydraContext hydraContext = new HydraContext();
            hydraContext.dataSource = source;
            dataSourceToContextMap.put(source, hydraContext);
            return hydraContext;
        }

        if (dataSourceToContextMap.containsKey(source)) {
            return dataSourceToContextMap.get(source);
        } else {
            HydraContext hydraContext = new HydraContext();
            hydraContext.dataSource = source;
            dataSourceToContextMap.put(source, hydraContext);
            return hydraContext;
        }
    }

    // McIDAS-V [3158]: Object parameter, see the imports
    public static void removeContext(Object source) {
        contextMap.remove(source);
        dataSourceToContextMap.remove(source);
    }

    // McIDAS-V [3158] start: McV's shared context, used by PreviewSelection while a VIIRS formula is being built
    public static HydraContext getHydraContext() {
        if (sharedContext == null) {
            sharedContext = new HydraContext();
        }
        return sharedContext;
    }
    // McIDAS-V [3158] end

    public HydraContext() {
    }


    public synchronized void setMultiDimensionSubset(MultiDimensionSubset subset) {
        this.subset = subset;
    }

    public void setSelectBox(Object box) {
        selectBox = box;
    }

    public Object getSelectBox() {
        return selectBox;
    }

    // McIDAS-V [3158]: returns Object, see the imports; HYDRA2's callers only compare it with ==
    public Object getDataSource() {
        return dataSource;
    }

    public static HydraContext getLastManual() {
        return lastManual;
    }

    public static void setLastManual(HydraContext context) {
        lastManual = context;
    }

    public synchronized MultiDimensionSubset getMultiDimensionSubset() {
        return subset;
    }


}

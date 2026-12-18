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

import static org.junit.jupiter.api.Assertions.assertNotSame;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

import java.util.LinkedHashMap;
import java.util.Map;

import org.junit.jupiter.api.Test;

import ucar.unidata.data.DataCategory;
import ucar.unidata.data.DataSourceImpl;

/**
 * Characterization tests for {@link HydraContext}: the region selection shared by the previews of one data source
 * (and data category), so a region drawn in one applies to the others.
 *
 * <p>The context maps are static, so each test makes its own data sources and categories (with names no other test
 * uses) instead of relying on a clean state.</p>
 */
class HydraContextTest {

    /** A data source that only this call returns: the IDV compares data sources by name and properties. */
    private static DataSourceImpl newSource(String name) {
        DataSourceImpl source = new DataSourceImpl();
        source.setName("HydraContextTest " + name);
        return source;
    }

    private static MultiDimensionSubset subset() {
        Map<String, double[]> map = new LinkedHashMap<>();
        map.put("Track", new double[] {0, 99, 1});
        map.put("XTrack", new double[] {0, 49, 1});
        return new MultiDimensionSubset(map);
    }

    @Test
    void sameSourceAndCategoryGiveTheSameContext() {
        DataSourceImpl source = newSource("same");
        DataCategory category = new DataCategory("HydraContextTest-same", false);

        HydraContext first = HydraContext.getHydraContext(source, category);
        HydraContext second = HydraContext.getHydraContext(source, category);

        assertSame(first, second);
    }

    @Test
    void categoriesWithTheSameNameShareAContext() {
        DataSourceImpl source = newSource("category name");

        HydraContext first = HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-name", false));
        HydraContext second = HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-name", false));

        assertSame(first, second);
    }

    @Test
    void otherCategoryOfTheSameSourceGetsItsOwnContext() {
        DataSourceImpl source = newSource("two categories");

        HydraContext first = HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-a", false));
        HydraContext second = HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-b", false));

        assertNotSame(first, second);
    }

    @Test
    void otherSourceGetsItsOwnContext() {
        DataCategory category = new DataCategory("HydraContextTest-shared", false);

        HydraContext first = HydraContext.getHydraContext(newSource("one"), category);
        HydraContext second = HydraContext.getHydraContext(newSource("two"), category);

        assertNotSame(first, second);
    }

    @Test
    void nullCategoryFallsBackToOneContextPerSource() {
        DataSourceImpl source = newSource("null category");

        HydraContext withNull = HydraContext.getHydraContext(source, null);
        HydraContext sourceOnly = HydraContext.getHydraContext(source);

        assertSame(sourceOnly, withNull);
    }

    @Test
    void perSourceContextIsNotTheCategoryContext() {
        DataSourceImpl source = newSource("source and category");

        HydraContext sourceOnly = HydraContext.getHydraContext(source);
        HydraContext withCategory =
            HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-own", false));

        assertNotSame(sourceOnly, withCategory);
    }

    /** {@code PreviewSelection} uses this one while a VIIRS formula is built, so one region applies to every channel. */
    @Test
    void sharedContextIsTheSameEveryCall() {
        assertSame(HydraContext.getHydraContext(), HydraContext.getHydraContext());
    }

    /** HYDRA2's previews key the contexts on its own data source and data group types. */
    @Test
    void anyObjectsServeAsSourceAndCategory() {
        Object source = new Object();
        Object group = new Object();

        HydraContext first = HydraContext.getHydraContext(source, group);
        HydraContext second = HydraContext.getHydraContext(source, group);
        HydraContext otherGroup = HydraContext.getHydraContext(source, new Object());

        assertSame(first, second);
        assertNotSame(first, otherGroup);
    }

    @Test
    void contextKnowsItsDataSource() {
        DataSourceImpl source = newSource("knows");

        HydraContext withCategory =
            HydraContext.getHydraContext(source, new DataCategory("HydraContextTest-knows", false));
        HydraContext sourceOnly = HydraContext.getHydraContext(source);

        assertSame(source, withCategory.getDataSource());
        assertSame(source, sourceOnly.getDataSource());
    }

    @Test
    void sharedContextHasNoDataSource() {
        assertNull(HydraContext.getHydraContext().getDataSource());
    }

    @Test
    void removedSourceGetsNewContexts() {
        DataSourceImpl source = newSource("removed");
        DataCategory category = new DataCategory("HydraContextTest-removed", false);
        HydraContext before = HydraContext.getHydraContext(source, category);
        HydraContext beforeSourceOnly = HydraContext.getHydraContext(source);

        HydraContext.removeContext(source);

        assertNotSame(before, HydraContext.getHydraContext(source, category));
        assertNotSame(beforeSourceOnly, HydraContext.getHydraContext(source));
    }

    @Test
    void lastManualContextIsKept() {
        HydraContext context = HydraContext.getHydraContext(newSource("manual"));
        try {
            HydraContext.setLastManual(context);
            assertSame(context, HydraContext.getLastManual());
        } finally {
            HydraContext.setLastManual(null);
        }
    }

    @Test
    void newContextHasNoSelection() {
        HydraContext context = HydraContext.getHydraContext(newSource("empty"));

        assertNull(context.getMultiDimensionSubset());
        assertNull(context.getSelectBox());
    }

    @Test
    void subsetAndSelectBoxAreKept() {
        HydraContext context = HydraContext.getHydraContext(newSource("kept"));
        MultiDimensionSubset subset = subset();
        Object box = new Object();

        context.setMultiDimensionSubset(subset);
        context.setSelectBox(box);

        assertSame(subset, context.getMultiDimensionSubset());
        assertSame(box, context.getSelectBox());
    }
}

package com.github.micycle1.wevo4j;

import java.util.*;
import java.util.stream.IntStream;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.index.strtree.STRtree;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;

final class MwvdArrangement {

	private final GeometryFactory gf;
	private final Geometry domain;
	private final ArrayList<Region> regions = new ArrayList<>();
	private final STRtree index = new STRtree();

	private static final class Region {

		final int priority;
		final int siteId;
		final Geometry geometry;
		final Envelope envelope;

		Region(int priority, int siteId, Geometry geometry) {
			this.priority = priority;
			this.siteId = siteId;
			this.geometry = geometry;
			this.envelope = geometry.getEnvelopeInternal();
		}
	}

	MwvdArrangement(GeometryFactory gf, Geometry domain) {
		this.gf = gf;
		this.domain = domain;
	}

	void add(int priority, int siteId, Geometry geometry) {
		if (geometry.isEmpty() || geometry.getDimension() != 2) {
			return;
		}

		Region region = new Region(priority, siteId, geometry);

		regions.add(region);
		index.insert(region.envelope, region);
	}

	Geometry[] finish(int defaultSiteId, int siteCount) {
		Geometry[] result = new Geometry[siteCount];

		if (regions.isEmpty()) {
			result[defaultSiteId] = domain.copy();
			return result;
		}

		/*
		 * Build explicitly before beginning concurrent queries. No further
		 * modifications are made to the index.
		 */
		index.build();

		/*
		 * The heaviest site is the background region.
		 *
		 * It need not be inserted into the spatial index because it can never occlude
		 * another site.
		 */
		Region background = new Region(Integer.MAX_VALUE, defaultSiteId, domain);
		int n = regions.size();

		IntStream.range(0, n + 1).parallel().forEach(i -> {
			Region region = i == n ? background : regions.get(i);

			result[region.siteId] = buildCell(region);
		});

		return result;
	}

	private Geometry buildCell(Region target) {
		List<?> candidates = index.query(target.envelope);
		ArrayList<Region> blockers = new ArrayList<>();
		PreparedGeometry prepared = null;

		for (Object candidate : candidates) {
			Region other = (Region) candidate;

			// Only earlier regions can obscure this region.
			if (other.priority >= target.priority) {
				continue;
			}

			// Envelope contact of zero area cannot affect the polygonal result.
			if (!overlapsArea(target.envelope, other.envelope)) {
				continue;
			}

			/*
			 * Every base region has already been clipped to the domain. No further
			 * intersection test is necessary for the background.
			 */
			if (target.geometry != domain) {
				if (prepared == null) {
					prepared = PreparedGeometryFactory.prepare(target.geometry);
				}

				if (!prepared.intersects(other.geometry)) {
					continue;
				}
			}

			blockers.add(other);
		}

		if (blockers.isEmpty()) {
			return target.geometry.copy();
		}

		if (blockers.size() == 1) {
			return subtract(target.geometry, blockers.get(0).geometry);
		}

		// Stable ordering of overlay inputs.
		blockers.sort(Comparator.comparingInt(r -> r.priority));

		Geometry mask = buildMask(blockers);

		return subtract(target.geometry, mask);
	}

	/**
	 * Construct the occlusion mask.
	 *
	 * Disjoint blockers can be passed directly to Difference as a MultiPolygon.
	 * They do not need to be unioned.
	 */
	private Geometry buildMask(List<Region> blockers) {
		ArrayList<Geometry> geometries = new ArrayList<>(blockers.size());

		for (Region blocker : blockers) {
			geometries.add(blocker.geometry);
		}

		Geometry collection = gf.buildGeometry(geometries);

		if (areEnvelopeDisjoint(blockers)) {
			return collection;
		}

		/*
		 * Polygonal unary union uses cascaded union internally.
		 *
		 * Unlike the previous implementation, this operates only on the local occluders
		 * of a single cell.
		 */
		return OverlayNGRobust.union(collection);
	}

	/**
	 * Sweep along X to detect potentially overlapping envelopes.
	 *
	 * This is conservative: a false positive merely causes a union operation rather
	 * than changing the geometry.
	 */
	private static boolean areEnvelopeDisjoint(List<Region> regions) {
		int n = regions.size();
		Region[] sorted = regions.toArray(Region[]::new);

		Arrays.sort(sorted, Comparator.comparingDouble(r -> r.envelope.getMinX()));

		for (int i = 0; i < n; i++) {
			Envelope a = sorted[i].envelope;

			for (int j = i + 1; j < n; j++) {
				Envelope b = sorted[j].envelope;

				if (b.getMinX() > a.getMaxX()) {
					break;
				}

				if (a.intersects(b)) {
					return false;
				}
			}
		}

		return true;
	}

	private static boolean overlapsArea(Envelope a, Envelope b) {
		return a.getMinX() < b.getMaxX() && a.getMaxX() > b.getMinX() && a.getMinY() < b.getMaxY() && a.getMaxY() > b.getMinY();
	}

	private static Geometry subtract(Geometry target, Geometry mask) {
		return OverlayNGRobust.overlay(target, mask, OverlayNG.DIFFERENCE);
	}
}
package com.github.micycle1.wevo4j;

import java.util.*;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.prep.PreparedGeometry;
import org.locationtech.jts.geom.prep.PreparedGeometryFactory;
import org.locationtech.jts.index.hprtree.HPRtree;
import org.locationtech.jts.operation.overlayng.CoverageUnion;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;
import org.locationtech.jts.operation.polygonize.Polygonizer;

/**
 * Constructs the MWVD from a globally noded arrangement of convex
 * dominance-region boundaries.
 *
 * Every output cell is assembled from faces of the same planar subdivision.
 * Consequently, neighbouring cells inherit identical shared boundary segments.
 */
final class MwvdArrangement {

	private final GeometryFactory gf;
	private final Geometry domain;

	private final List<Region> regions = new ArrayList<>();
	private final HPRtree index = new HPRtree();

	private static final class Region {

		final int priority;
		final int siteId;
		final Geometry geometry;
		final Envelope envelope;
		final PreparedGeometry prepared;

		Region(int priority, int siteId, Geometry geometry) {
			this.priority = priority;
			this.siteId = siteId;
			this.geometry = geometry;
			this.envelope = geometry.getEnvelopeInternal();
			this.prepared = PreparedGeometryFactory.prepare(geometry);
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

		index.build();

		/*
		 * Construct a single planar subdivision containing every dominance-region
		 * boundary.
		 */
		Geometry linework = buildNodedLinework();

		Polygonizer polygonizer = new Polygonizer(false);
		polygonizer.add(linework);

		Collection<?> faces = polygonizer.getPolygons();

		/*
		 * Dangles and cut edges do not bound polygonal faces.
		 *
		 * They may arise from collapsed or nearly coincident segments during robust
		 * noding. Polygonizer already excludes them from the extracted faces.
		 *
		 * Validate the resulting coverage rather than rejecting these intermediate
		 * artefacts.
		 */
		if (!polygonizer.getInvalidRingLines().isEmpty()) {
			throw new IllegalStateException("Invalid rings in MWVD arrangement: " + polygonizer.getInvalidRingLines().size());
		}

		if (faces.isEmpty()) {
			throw new IllegalStateException("MWVD arrangement contains no polygonal faces");
		}

		/*
		 * Group atomic faces by their winning site.
		 */
		List<List<Geometry>> bySite = new ArrayList<>(siteCount);

		for (int i = 0; i < siteCount; i++) {
			bySite.add(null);
		}

		PreparedGeometry preparedDomain = PreparedGeometryFactory.prepare(domain);

		for (Object object : faces) {
			Polygon face = (Polygon) object;

			if (face.isEmpty()) {
				continue;
			}

			Point point = face.getInteriorPoint();

			/*
			 * All base regions have already been clipped to the domain. Retain the test
			 * nevertheless, so the domain remains the authoritative clipping geometry.
			 */
			if (!preparedDomain.covers(point)) {
				continue;
			}

			int siteId = findOwner(point, defaultSiteId);

			List<Geometry> owned = bySite.get(siteId);

			if (owned == null) {
				owned = new ArrayList<>();
				bySite.set(siteId, owned);
			}

			owned.add(face);
		}

		/*
		 * Dissolve internal edges between faces belonging to the same site.
		 *
		 * CoverageUnion removes shared edges without introducing independently computed
		 * intersection coordinates.
		 */
		for (int i = 0; i < siteCount; i++) {
			List<Geometry> owned = bySite.get(i);

			if (owned == null || owned.isEmpty()) {
				continue;
			}

			if (owned.size() == 1) {
				result[i] = owned.get(0);
			} else {
				Geometry coverage = gf.buildGeometry(owned);

				result[i] = CoverageUnion.union(coverage);
			}
		}

		return result;
	}

	/**
	 * Nodes all dominance-region boundaries together.
	 *
	 * Unary union of linework both inserts intersection nodes and dissolves
	 * duplicate coincident segments.
	 */
	private Geometry buildNodedLinework() {
		ArrayList<Geometry> boundaries = new ArrayList<>(regions.size() + 1);

		/*
		 * Including the domain boundary ensures that the background region is
		 * represented by bounded polygonal faces.
		 */
		boundaries.add(domain.getBoundary());

		for (Region region : regions) {
			boundaries.add(region.geometry.getBoundary());
		}

		Geometry linework = gf.buildGeometry(boundaries);

		return OverlayNGRobust.union(linework);
	}

	/**
	 * A face belongs to the earliest dominance region covering its interior. If
	 * none covers it, it belongs to the background site.
	 *
	 * Since all dominance boundaries participate in the planar subdivision,
	 * membership is constant throughout the interior of each atomic face, subject
	 * to floating-point precision.
	 */
	private int findOwner(Point point, int defaultSiteId) {
		List<?> candidates = index.query(point.getEnvelopeInternal());

		int bestPriority = Integer.MAX_VALUE;
		int bestSiteId = defaultSiteId;

		for (Object candidate : candidates) {
			Region region = (Region) candidate;

			if (region.priority >= bestPriority) {
				continue;
			}

			if (region.prepared.covers(point)) {
				bestPriority = region.priority;
				bestSiteId = region.siteId;
			}
		}

		return bestSiteId;
	}
}
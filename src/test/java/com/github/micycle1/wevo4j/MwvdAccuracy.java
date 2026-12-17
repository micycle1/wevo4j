package com.github.micycle1.wevo4j;

import java.util.*;

import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;

public final class MwvdAccuracy {

	private MwvdAccuracy() {
	}

	public record Report(int sites, int emptyCells, int invalidCells, int missingGenerators, int vertices, double uncoveredArea, double overlappingArea,
			double outsideArea, double maxBoundaryViolation, int worstSite, int worstCompetitor, Coordinate worstPoint) {

		@Override
		public String toString() {
			return """
					MWVD accuracy
					---------------------------------------
					Sites:                  %d
					Empty cells:            %d
					Invalid cells:          %d
					Missing generators:     %d
					Vertices:               %d
					Uncovered area:         %.12g
					Overlapping area:       %.12g
					Outside area:           %.12g
					Max boundary violation: %.12g
					Worst site:             %d
					Worst competitor:       %d
					Worst point:            %s
					""".formatted(sites, emptyCells, invalidCells, missingGenerators, vertices, uncoveredArea, overlappingArea, outsideArea,
					maxBoundaryViolation, worstSite, worstCompetitor, worstPoint);
		}
	}

	/**
	 * Evaluate MwvdEngine output.
	 *
	 * Geometry userData must contain the original site ID.
	 */
	public static Report evaluate(List<Coordinate> sites, GeometryCollection diagram, Envelope bounds) {
		Geometry[] cells = new Geometry[sites.size()];

		for (int i = 0; i < diagram.getNumGeometries(); i++) {
			Geometry g = diagram.getGeometryN(i);
			int id = (Integer) g.getUserData();

			cells[id] = g;
		}

		return evaluate(sites, cells, bounds);
	}

	/**
	 * Evaluate cells indexed by their original generating site.
	 */
	public static Report evaluate(List<Coordinate> sites, Geometry[] cells, Envelope bounds) {
		if (sites.size() != cells.length) {
			throw new IllegalArgumentException("Expected one cell per site");
		}

		GeometryFactory gf = new GeometryFactory();
		Geometry domain = gf.toGeometry(bounds);
		ArrayList<Geometry> nonempty = new ArrayList<>();
		int empty = 0;
		int invalid = 0;
		int missing = 0;
		int vertices = 0;
		double sumArea = 0.0;
		Worst worst = new Worst();

		for (int i = 0; i < cells.length; i++) {
			Geometry cell = cells[i];
			Coordinate site = sites.get(i);

			if (cell == null || cell.isEmpty()) {
				empty++;

				if (bounds.contains(site)) {
					missing++;
				}

				continue;
			}

			if (!cell.isValid()) {
				invalid++;
			}

			if (bounds.contains(site) && !cell.covers(gf.createPoint(site))) {
				missing++;
			}

			vertices += cell.getNumPoints();

			nonempty.add(cell);

			sumArea += cell.getArea();

			checkBoundary(cell, i, sites, worst);
		}

		double uncovered = Double.NaN;
		double overlap = Double.NaN;
		double outside = Double.NaN;

		if (invalid == 0) {
			Geometry union = nonempty.isEmpty() ? gf.createPolygon() : OverlayNGRobust.union(gf.buildGeometry(nonempty));
			Geometry gaps = OverlayNGRobust.overlay(domain, union, OverlayNG.DIFFERENCE);
			Geometry excess = OverlayNGRobust.overlay(union, domain, OverlayNG.DIFFERENCE);

			uncovered = gaps.getArea();

			overlap = Math.max(0.0, sumArea - union.getArea());

			outside = excess.getArea();
		}

		return new Report(sites.size(), empty, invalid, missing, vertices, uncovered, overlap, outside, worst.distance, worst.owner, worst.competitor,
				worst.point);
	}

	private static final class Worst {

		double distance = 0.0;
		int owner = -1;
		int competitor = -1;
		Coordinate point;

		void accept(double d, int i, int j, double x, double y) {
			if (d > distance) {
				distance = d;
				owner = i;
				competitor = j;
				point = new Coordinate(x, y);
			}
		}
	}

	private static void checkBoundary(Geometry geometry, int owner, List<Coordinate> sites, Worst worst) {
		if (geometry instanceof Polygon polygon) {
			checkRing(polygon.getExteriorRing(), owner, sites, worst);

			for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
				checkRing(polygon.getInteriorRingN(i), owner, sites, worst);
			}

			return;
		}

		if (geometry instanceof GeometryCollection collection) {
			for (int i = 0; i < collection.getNumGeometries(); i++) {
				checkBoundary(collection.getGeometryN(i), owner, sites, worst);
			}
		}
	}

	private static void checkRing(LineString ring, int owner, List<Coordinate> sites, Worst worst) {
		CoordinateSequence cs = ring.getCoordinateSequence();
		Coordinate a = sites.get(owner);

		for (int j = 0; j < sites.size(); j++) {
			if (j == owner) {
				continue;
			}

			Coordinate b = sites.get(j);

			if (a.equals2D(b)) {
				continue;
			}

			Bisector bisector = new Bisector(a, b);

			for (int k = 0; k + 1 < cs.size(); k++) {
				double ax = cs.getX(k);
				double ay = cs.getY(k);
				double bx = cs.getX(k + 1);
				double by = cs.getY(k + 1);
				double d = bisector.signedDistance(ax, ay);

				worst.accept(d, owner, j, ax, ay);

				/*
				 * When the owner is heavier, its dominance is outside the Apollonius disk.
				 *
				 * Maximum intrusion into the disk can occur in the interior of a polygon
				 * segment.
				 */
				if (bisector.delta > 0.0) {
					double t = bisector.closestParameter(ax, ay, bx, by);

					if (t > 0.0 && t < 1.0) {
						double x = Math.fma(t, bx - ax, ax);
						double y = Math.fma(t, by - ay, ay);

						d = bisector.signedDistance(x, y);

						worst.accept(d, owner, j, x, y);
					}
				}
			}
		}
	}

	/**
	 * Implicit bisector without explicit circle construction.
	 */
	private static final class Bisector {

		final double ax;
		final double ay;
		final double bx;
		final double by;
		final double wa;
		final double wb;
		final double wa2;
		final double wb2;
		final double delta;
		final double constant;

		Bisector(Coordinate a, Coordinate b) {
			ax = a.x;
			ay = a.y;

			bx = b.x;
			by = b.y;

			double weightA = Double.isFinite(a.getZ()) ? a.getZ() : 1.0;
			double weightB = Double.isFinite(b.getZ()) ? b.getZ() : 1.0;

			// Normalize weights before squaring.
			double scale = Math.max(weightA, weightB);

			wa = weightA / scale;
			wb = weightB / scale;

			wa2 = wa * wa;
			wb2 = wb * wb;

			delta = ((weightA - weightB) / scale) * (wa + wb);

			constant = wa * wb * Math.hypot(bx - ax, by - ay);
		}

		/**
		 * Positive: point is outside the owner's dominance. Negative: point is inside
		 * the owner's dominance.
		 *
		 * Units are Euclidean coordinate units, not weighted distances or squared
		 * distances.
		 */
		double signedDistance(double x, double y) {
			double dax = x - ax;
			double day = y - ay;
			double dbx = x - bx;
			double dby = y - by;
			double da = wb * Math.hypot(dax, day);
			double db = wa * Math.hypot(dbx, dby);
			double numerator = (da - db) * (da + db);
			double gx = Math.fma(-delta, dax, wa2 * (bx - ax));
			double gy = Math.fma(-delta, day, wa2 * (by - ay));
			double denominator = Math.hypot(gx, gy) + constant;

			return numerator / denominator;
		}

		/**
		 * Parameter of the point on segment AB closest to the implicit Apollonius
		 * circle center.
		 *
		 * No explicit center is constructed.
		 */
		double closestParameter(double x0, double y0, double x1, double y1) {
			double vx = x1 - x0;
			double vy = y1 - y0;
			double length2 = Math.fma(vx, vx, vy * vy);

			if (length2 == 0.0) {
				return 0.0;
			}

			double gx = Math.fma(-delta, x0 - ax, wa2 * (bx - ax));
			double gy = Math.fma(-delta, y0 - ay, wa2 * (by - ay));

			return Math.fma(gx, vx, gy * vy) / (delta * length2);
		}
	}
}
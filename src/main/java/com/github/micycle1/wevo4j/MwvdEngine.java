package com.github.micycle1.wevo4j;

import java.util.*;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.GeometryFactory;

/**
 * Computes the multiplicatively weighted Voronoi diagram (MWVD) of a set of
 * positively weighted points in the Euclidean plane.
 *
 * <p>
 * Unlike an ordinary Voronoi diagram, in which each point belongs to its
 * nearest generating site, a multiplicatively weighted Voronoi diagram assigns
 * each point {@code p} to the site {@code s} that minimises:
 *
 * <pre>
 * d(p, s) = ||p - s|| / w(s)
 * </pre>
 *
 * where {@code w(s)} is the positive weight associated with {@code s}. Larger
 * weights give sites greater spatial influence.
 *
 * <p>
 * The bisector between two differently weighted sites is an Apollonius circle,
 * whereas equally weighted sites have a straight perpendicular bisector. As a
 * consequence, cells may be non-convex, disconnected, or contain holes.
 *
 * <h2>Algorithm</h2>
 *
 * The implementation exploits an ordered convex decomposition of the diagram.
 * Sites are processed in order of increasing weight. For each site, an
 * intermediate dominance region is constructed by considering only sites of
 * greater weight, or equally weighted sites appearing later in the ordering.
 *
 * <p>
 * Each such dominance constraint is either a disk or a half-plane containing
 * the generating site. Their intersection is therefore convex, even though the
 * corresponding final Voronoi cell need not be.
 *
 * <p>
 * Convex dominance regions are constructed by analytically intersecting rays
 * originating at the generating site with implicit quadratic constraints.
 * Adaptive subdivision, guided by supporting tangents, approximates curved
 * boundaries to the requested chord tolerance. The final cells are obtained by
 * subtracting the union of earlier dominance regions from each intermediate
 * region. A spatial index restricts these operations to potentially overlapping
 * regions.
 *
 * <p>
 * This formulation avoids kinetic wavefront simulation, event scheduling and
 * the explicit construction of potentially ill-conditioned Apollonius circles.
 *
 * <h2>Input and output</h2>
 *
 * Input sites are supplied as {@link Coordinate Coordinates}, with the
 * {@code x} and {@code y} ordinates specifying position and the {@code z}
 * ordinate specifying weight. A missing or non-finite {@code z} ordinate
 * defaults to {@code 1.0}. Explicit weights must be strictly positive.
 *
 * <p>
 * The result is a {@link GeometryCollection} containing one polygonal geometry
 * per input site, in descending order of weight. Each geometry's user data
 * contains the zero-based index of its generating site in the original input
 * list. A cell may be a polygon, a multipolygon, or an empty polygon.
 *
 * <p>
 * Coincident sites are resolved in favour of the greatest weight, with ties
 * broken by the lowest original input index. Other coincident sites receive
 * empty cells.
 *
 * <h2>Precision</h2>
 *
 * Computation uses double-precision floating-point arithmetic. Curved
 * boundaries are approximated by line segments, with the chord tolerance
 * expressed in input coordinate units. Smaller tolerances generally produce
 * more accurate boundaries at the expense of additional vertices and more
 * expensive polygonal overlay operations.
 *
 * <p>
 * The chord tolerance controls boundary approximation rather than
 * floating-point equality or topological decisions. It does not guarantee
 * preservation of features smaller than the approximation tolerance.
 *
 * @see #computeRegions(List)
 * @see <a href="https://github.com/cgalab/wevo">Wevo</a>
 */
public final class MwvdEngine {

	private final GeometryFactory gf;
	private final Envelope clip;
	private final double chordTol;

	public MwvdEngine(GeometryFactory gf, Envelope clip, double chordTol) {
		if (!(chordTol > 0.0) || !Double.isFinite(chordTol)) {
			throw new IllegalArgumentException("chordTol must be finite and positive");
		}

		this.gf = Objects.requireNonNull(gf);
		this.clip = clip == null ? null : new Envelope(clip);
		this.chordTol = chordTol;
	}

	public GeometryCollection computeRegions(List<Coordinate> input) {
		Objects.requireNonNull(input);

		if (input.isEmpty()) {
			return gf.createGeometryCollection();
		}

		List<MwvdModel.Site> all = buildSites(input);
		Envelope box = clip == null ? autoClip(all) : new Envelope(clip);

		validateBox(box);

		// Preserve the original public output ordering.
		all.sort(Comparator.reverseOrder());

		/*
		 * At coincident positions only the largest weight can win a region of positive
		 * area.
		 *
		 * Equal coincident weights are resolved by input ID.
		 */
		List<MwvdModel.Site> sites = uniqueSites(all);

		// Ascending weight is essential to the convex decomposition.
		sites.sort(Comparator.naturalOrder());

		Geometry domain = gf.toGeometry(box);
		Geometry[] byId;

		if (sites.size() == 1) {
			byId = new Geometry[input.size()];
			byId[sites.get(0).id] = domain;
		} else {
			MwvdConvexBuilder builder = new MwvdConvexBuilder(gf, box, chordTol, sites);
			MwvdArrangement arrangement = new MwvdArrangement(gf, domain);

			/*
			 * The highest-priority remaining site needs no constraints: its base region is
			 * the entire domain.
			 */
			for (int i = 0; i < sites.size() - 1; i++) {
				MwvdModel.Site s = sites.get(i);
				Geometry base = builder.build(i);

				if (!base.isEmpty()) {
					arrangement.add(i, s.id, base);
				}
			}

			MwvdModel.Site last = sites.get(sites.size() - 1);

			byId = arrangement.finish(last.id, input.size());
		}

		Geometry[] result = new Geometry[all.size()];

		for (int i = 0; i < all.size(); i++) {
			MwvdModel.Site site = all.get(i);
			Geometry cell = byId[site.id];

			if (cell == null || cell.isEmpty()) {
				cell = gf.createPolygon();
			}

			cell.setUserData(site.id);
			result[i] = cell;
		}

		return gf.createGeometryCollection(result);
	}

	private static List<MwvdModel.Site> buildSites(List<Coordinate> input) {
		List<MwvdModel.Site> sites = new ArrayList<>(input.size());

		for (int i = 0; i < input.size(); i++) {
			Coordinate c = Objects.requireNonNull(input.get(i));

			if (!Double.isFinite(c.x) || !Double.isFinite(c.y)) {
				throw new IllegalArgumentException("Non-finite site coordinate at index " + i);
			}

			double w = Double.isFinite(c.getZ()) ? c.getZ() : 1.0;

			sites.add(new MwvdModel.Site(i, c, w));
		}

		return sites;
	}

	private static List<MwvdModel.Site> uniqueSites(List<MwvdModel.Site> input) {
		List<MwvdModel.Site> sorted = new ArrayList<>(input);

		sorted.sort(Comparator.comparingDouble((MwvdModel.Site s) -> s.w).reversed().thenComparingInt(s -> s.id));

		Set<Coordinate> seen = new TreeSet<>();
		List<MwvdModel.Site> unique = new ArrayList<>(sorted.size());

		for (MwvdModel.Site s : sorted) {
			if (seen.add(s.p)) {
				unique.add(s);
			}
		}

		return unique;
	}

	private static Envelope autoClip(List<MwvdModel.Site> sites) {
		Envelope box = new Envelope();

		for (MwvdModel.Site s : sites) {
			box.expandToInclude(s.p);
		}

		double span = Math.max(box.getWidth(), box.getHeight());

		if (span == 0.0) {
			span = 1.0;
		}

		box.expandBy(8.0 * span);

		return box;
	}

	private static void validateBox(Envelope box) {
		if (box.isNull() || !(box.getWidth() > 0.0) || !(box.getHeight() > 0.0) || !Double.isFinite(box.getMinX()) || !Double.isFinite(box.getMinY())
				|| !Double.isFinite(box.getMaxX()) || !Double.isFinite(box.getMaxY()) || !Double.isFinite(box.getWidth())
				|| !Double.isFinite(box.getHeight())) {
			throw new IllegalArgumentException("Clip envelope must have finite, positive dimensions");
		}
	}
}
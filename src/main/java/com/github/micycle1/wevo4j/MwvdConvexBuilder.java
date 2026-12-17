package com.github.micycle1.wevo4j;

import java.util.*;

import org.locationtech.jts.algorithm.CGAlgorithmsDD;
import org.locationtech.jts.algorithm.Distance;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;

final class MwvdConvexBuilder {

	private final GeometryFactory gf;
	private final Envelope box;
	private final double chordTol;
	private final ArrayList<Constraint> constraints = new ArrayList<>();
	private final ArrayList<Coordinate> boundary = new ArrayList<>();
	private final double[] distances;
	private final double[] near;
	private double originX;
	private double originY;

	/** Maximum number of sites held by a leaf of the spatial tree. */
	private static final int LEAF_SIZE = 16;

	/**
	 * Relative allowance applied to the pruning bounds: lower bounds are shrunk and
	 * upper bounds expanded by it, to absorb rounding in their evaluation. This is
	 * a practical margin for normal floating-point values, not directed interval
	 * arithmetic. It affects only which candidates are rejected, never the
	 * resulting geometry: keeping a redundant candidate costs time, while rejecting
	 * a necessary one would change the diagram.
	 */
	private static final double BOUND_EPS = 1e-12;
	private static final double BOUND_SLACK = 1.0 - BOUND_EPS;
	private static final double BOUND_EXPANSION = 1.0 + BOUND_EPS;

	/**
	 * Absolute allowance, in units of the bounding-square half-width, by which the
	 * outer polygon's edges are pushed outwards to absorb rounding in its vertices.
	 */
	private static final double POLYGON_DELTA = 1e-12;

	/** Maximum extra tangent cuts of P per bounded bisector. */
	private static final int MAX_DISK_CUTS = 4;

	/**
	 * Largest Apollonius disk radius, in units of the square's half-width, that is
	 * used for extra tangent cuts. Beyond it the tangent offset n.C + R cancels
	 * badly; the disk is then close to its nearest tangent half-plane anyway.
	 */
	private static final double MAX_DISK_RADIUS = 100.0;

	private final List<Site> sites;
	private final double[] xs;
	private final double[] ys;
	private final double[] ws;
	/** Site indices, permuted into spatial tree order. */
	private final int[] order;
	private final Node root;
	private final int[] candidates;
	private int candidateCount;
	/*
	 * Outer polygon P, containing the convex region: the bounding square cut by
	 * the supporting half-plane at the nearest point of each collected bisector.
	 * Each such half-plane contains its bisector's feasible set, so P contains the
	 * region. Coordinates are local to the generating site and divided by the
	 * square's half-width (scale = 1 / limit), keeping them within about [-1, 1].
	 */
	private double[] px = new double[16];
	private double[] py = new double[16];
	/** Distance of each vertex of P from the generating site. */
	private double[] pr = new double[16];
	private double[] qx = new double[16];
	private double[] qy = new double[16];
	private int polygonSize;
	/** False if P degenerated numerically; it is then no longer used to prune. */
	private boolean polygonValid;
	private double scale;
	private double limit;
	/**
	 * Reference mode for differential testing: every later site becomes a
	 * constraint, with no spatial search or radius pruning.
	 */
	private final boolean exhaustive;
	/** Conservative upper bound on the radius of the current convex region. */
	private double upper;

	/**
	 * Weighted input site. Natural order is ascending weight, ties broken by id.
	 */
	static final class Site implements Comparable<Site> {

		final int id;
		final Coordinate p;
		final double w;

		Site(int id, Coordinate p, double w) {
			if (!(w > 0.0) || !Double.isFinite(w)) {
				throw new IllegalArgumentException("Weight must be finite and positive");
			}

			this.id = id;
			this.p = new Coordinate(p.x, p.y);
			this.w = w;
		}

		@Override
		public int compareTo(Site other) {
			int c = Double.compare(w, other.w);

			return c != 0 ? c : Integer.compare(id, other.id);
		}
	}

	/**
	 * Node of an immutable kd-style tree over all sites. Since sites are sorted by
	 * ascending weight, the largest index in a node also carries its largest
	 * weight.
	 */
	private record Node(double minX, double minY, double maxX, double maxY, int maxIndex, int from, int to, Node left, Node right) {

		boolean leaf() {
			return left == null;
		}
	}

	/**
	 * @param sites all sites of the diagram, sorted by ascending weight; they must
	 *              not change during the lifetime of the builder
	 */
	MwvdConvexBuilder(GeometryFactory gf, Envelope box, double chordTol, List<Site> sites) {
		this(gf, box, chordTol, sites, false);
	}

	MwvdConvexBuilder(GeometryFactory gf, Envelope box, double chordTol, List<Site> sites, boolean exhaustive) {
		this.exhaustive = exhaustive;
		this.gf = gf;
		this.box = new Envelope(box);
		this.chordTol = chordTol;
		this.sites = List.copyOf(sites);

		int n = sites.size();

		distances = new double[n];
		near = new double[n];
		candidates = new int[n];
		order = new int[n];
		xs = new double[n];
		ys = new double[n];
		ws = new double[n];

		for (int i = 0; i < n; i++) {
			Site s = this.sites.get(i);

			order[i] = i;
			xs[i] = s.p.x;
			ys[i] = s.p.y;
			ws[i] = s.w;
		}

		root = n == 0 ? null : buildTree(0, n);
	}

	/**
	 * Build the convex base region of sites[index].
	 */
	Geometry build(int index) {
		Site site = sites.get(index);

		originX = site.p.x;
		originY = site.p.y;

		constraints.clear();
		boundary.clear();

		double extent = Math.max(Math.max(Math.abs(box.getMinX() - originX), Math.abs(box.getMaxX() - originX)),
				Math.max(Math.abs(box.getMinY() - originY), Math.abs(box.getMaxY() - originY)));

		double limit = 2.0 * extent;

		if (!(limit > 0.0) || !Double.isFinite(limit)) {
			throw new ArithmeticException("Coordinate range too large; rescale the input");
		}

		addBoundingSquare(limit);

		buildConstraints(index, limit);

		Hit east = ray(1.0, 0.0);
		Hit north = ray(0.0, 1.0);
		Hit west = ray(-1.0, 0.0);
		Hit south = ray(0.0, -1.0);

		append(east);
		refine(east, north);

		append(north);
		refine(north, west);

		append(west);
		refine(west, south);

		append(south);
		refine(south, east);

		return createClippedPolygon();
	}

	/**
	 * Construct a convex polygon from cyclically ordered samples.
	 *
	 * Removes collinear vertices and small clockwise turns caused by floating-point
	 * rounding.
	 *
	 * Linear time, since each point is pushed and removed at most once.
	 */
	private Geometry createConvexPolygon() {
		int n = boundary.size();

		if (n < 3) {
			throw new ArithmeticException("Base region below coordinate resolution");
		}

		Coordinate[] hull = new Coordinate[n + 1];
		int size = 0;

		for (int i = 0; i < n; i++) {
			Coordinate p = boundary.get(i);

			while (size >= 2 && CGAlgorithmsDD.orientationIndex(hull[size - 2], hull[size - 1], p) <= 0) {
				size--;
			}

			hull[size++] = p;
		}

		// Resolve turns crossing the circular seam.
		int first = 0;
		boolean changed;

		do {
			changed = false;

			while (size - first >= 3 && CGAlgorithmsDD.orientationIndex(hull[size - 2], hull[size - 1], hull[first]) <= 0) {
				size--;
				changed = true;
			}

			while (size - first >= 3 && CGAlgorithmsDD.orientationIndex(hull[size - 1], hull[first], hull[first + 1]) <= 0) {
				first++;
				changed = true;
			}
		} while (changed && size - first >= 3);

		int count = size - first;

		if (count < 3) {
			throw new ArithmeticException("Convex region collapsed during construction");
		}

		Coordinate[] ring = new Coordinate[count + 1];

		System.arraycopy(hull, first, ring, 0, count);

		ring[count] = new Coordinate(ring[0]);

		return gf.createPolygon(ring);
	}

	private void addBoundingSquare(double limit) {
		constraints.add(Constraint.halfPlane(1.0, 0.0, limit));
		constraints.add(Constraint.halfPlane(-1.0, 0.0, limit));
		constraints.add(Constraint.halfPlane(0.0, 1.0, limit));
		constraints.add(Constraint.halfPlane(0.0, -1.0, limit));
	}

	private Node buildTree(int from, int to) {
		double minX = Double.POSITIVE_INFINITY;
		double minY = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY;
		double maxY = Double.NEGATIVE_INFINITY;
		int maxIndex = -1;

		for (int k = from; k < to; k++) {
			int j = order[k];

			minX = Math.min(minX, xs[j]);
			minY = Math.min(minY, ys[j]);
			maxX = Math.max(maxX, xs[j]);
			maxY = Math.max(maxY, ys[j]);
			maxIndex = Math.max(maxIndex, j);
		}

		if (to - from <= LEAF_SIZE) {
			return new Node(minX, minY, maxX, maxY, maxIndex, from, to, null, null);
		}

		// Median split along the longest dimension.
		double[] key = maxX - minX >= maxY - minY ? xs : ys;
		int mid = (from + to) >>> 1;

		select(key, from, to - 1, mid);

		Node left = buildTree(from, mid);
		Node right = buildTree(mid, to);

		return new Node(minX, minY, maxX, maxY, maxIndex, from, to, left, right);
	}

	/**
	 * Partially order order[lo..hi] so that position k holds the element of rank k
	 * by key, with smaller keys before it and larger keys after it. Median-of-three
	 * pivots; linear time for typical inputs, though not guaranteed.
	 */
	private void select(double[] key, int lo, int hi, int k) {
		while (hi > lo) {
			double pivot = median(key[order[lo]], key[order[(lo + hi) >>> 1]], key[order[hi]]);
			int i = lo;
			int j = hi;

			while (i <= j) {
				while (key[order[i]] < pivot) {
					i++;
				}

				while (key[order[j]] > pivot) {
					j--;
				}

				if (i <= j) {
					int t = order[i];
					order[i] = order[j];
					order[j] = t;
					i++;
					j--;
				}
			}

			if (k <= j) {
				hi = j;
			} else if (k >= i) {
				lo = i;
			} else {
				return;
			}
		}
	}

	private static double median(double a, double b, double c) {
		if (a < b) {
			return b < c ? b : Math.max(a, c);
		}

		return a < c ? a : Math.max(b, c);
	}

	/**
	 * Collect every later site whose bisector may cut the convex region, using a
	 * branch-and-bound traversal that tightens {@link #upper} as it goes.
	 */
	private void buildConstraints(int index, double limit) {
		candidateCount = 0;
		upper = 2.0 * limit;
		this.limit = limit;
		scale = 1.0 / limit;
		initPolygon();

		if (index + 1 >= sites.size()) {
			return;
		}

		if (exhaustive) {
			for (int j = index + 1; j < sites.size(); j++) {
				evaluate(index, j, false);
			}
		} else {
			search(root, index);
		}

		// Drop candidates made redundant by bounds tightened after they were found.
		int count = 0;

		for (int k = 0; k < candidateCount; k++) {
			int j = candidates[k];

			if (exhaustive || (near[j] <= upper && !siteClear(index, j))) {
				candidates[count++] = j;
			}
		}

		candidateCount = count;

		// Restore weight order, keeping ray tie-breaking deterministic.
		Arrays.sort(candidates, 0, count);

		Site a = sites.get(index);

		for (int k = 0; k < count; k++) {
			int j = candidates[k];

			constraints.add(Constraint.bisector(a, sites.get(j), distances[j]));
		}
	}

	private void search(Node node, int index) {
		if (node.leaf()) {
			visitLeaf(node, index);
			return;
		}

		double dl = lowerBound(node.left, index);
		double dr = lowerBound(node.right, index);

		/*
		 * Visit the more promising child first: its constraints may tighten upper enough
		 * to discard the other child. upper is re-read after each recursion.
		 */
		Node first = dl <= dr ? node.left : node.right;
		Node second = dl <= dr ? node.right : node.left;
		double d1 = Math.min(dl, dr);
		double d2 = Math.max(dl, dr);

		if (d1 <= upper && !nodeClear(first, index)) {
			search(first, index);
		}

		if (d2 <= upper && !nodeClear(second, index)) {
			search(second, index);
		}
	}

	/**
	 * Lower bound on the nearest bisector distance h = d*r/(1+r) over all sites of
	 * the node after index, with d bounded below by the distance to the node
	 * envelope and r = w_i/w_j bounded below using the node's maximum weight.
	 */
	private double lowerBound(Node node, int index) {
		if (node.maxIndex <= index) {
			return Double.POSITIVE_INFINITY;
		}

		double dx = Math.max(0.0, Math.max(node.minX - originX, originX - node.maxX));
		double dy = Math.max(0.0, Math.max(node.minY - originY, originY - node.maxY));

		if (dx == 0.0 && dy == 0.0) {
			return 0.0;
		}

		double r = ws[index] / ws[node.maxIndex];

		return conservativeLower(Math.hypot(dx, dy) * (r / (1.0 + r)));
	}

	private static double conservativeLower(double value) {
		// A relative allowance is ineffective for subnormal values.
		return value < Double.MIN_NORMAL ? 0.0 : BOUND_SLACK * value;
	}

	private void visitLeaf(Node node, int index) {
		for (int k = node.from; k < node.to; k++) {
			int j = order[k];

			if (j > index) {
				evaluate(index, j, true);
			}
		}
	}

	/**
	 * Evaluate the bisector of sites index and j, recording it as a candidate and
	 * tightening the bounds. With prune set, a bisector that cannot cut the outer
	 * polygon, or the enclosing disk, is skipped.
	 */
	private void evaluate(int index, int j, boolean prune) {
		double ax = xs[index];
		double ay = ys[index];
		double aw = ws[index];
		double bw = ws[j];
		double dx = xs[j] - ax;
		double dy = ys[j] - ay;
		double d = Math.hypot(dx, dy);
		double r = aw / bw;

		if (!(d > 0.0) || !Double.isFinite(d) || !(r > 0.0)) {
			throw new ArithmeticException("Unrepresentable site distance or weight ratio");
		}

		double c = d * r;

		if (!(c > 0.0)) {
			throw new ArithmeticException("Weight ratio is below floating-point range");
		}

		// Distance to the nearest point of this bisector.
		double h = c / (1.0 + r);

		// The bisector lies wholly outside the current enclosing disk or polygon.
		if (prune && (h > upper || siteClear(index, j))) {
			return;
		}

		distances[j] = d;
		near[j] = h;
		candidates[candidateCount++] = j;

		// Distance to the farthest point of the Apollonius disk, if bounded.
		if (aw < bw) {
			double difference = (bw - aw) / bw;

			upper = Math.min(upper, BOUND_EXPANSION * (c / difference));
		}

		if (!polygonValid) {
			return;
		}

		// Supporting half-plane at the bisector's nearest point: u.x <= h.
		boolean changed = clipPolygon(dx / d, dy / d, h * scale + POLYGON_DELTA);

		if (aw < bw) {
			changed |= cutByDisk(dx * scale, dy * scale, d * scale, r, ((bw - aw) / bw) * (1.0 + r));
		}

		if (changed) {
			double radius = 0.0;

			for (int k = 0; k < polygonSize; k++) {
				radius = Math.max(radius, pr[k]);
			}

			upper = Math.min(upper, BOUND_EXPANSION * ((radius + POLYGON_DELTA) * limit));
		}
	}

	/**
	 * Cutting planes for the Apollonius disk {x : |x| <= r |x - b|} of a heavier
	 * site b (scaled local coordinates; k = 1 - r^2): while a vertex v of P lies
	 * outside the disk, clip P by the disk's tangent facing v. The disk lies in that
	 * half-plane, so P still contains the convex region.
	 *
	 * The nearest tangent alone leaves P far too large when weights are close and
	 * the disk is large but still cuts the region well away from the site.
	 */
	private boolean cutByDisk(double bx, double by, double d, double r, double k) {
		// Centre C = -r^2 b / k, radius R = r d / k.
		double radius = r * d / k;

		if (!(radius <= MAX_DISK_RADIUS)) {
			return false;
		}

		double cx = -(r * r / k) * bx;
		double cy = -(r * r / k) * by;
		boolean changed = false;

		for (int cut = 0; cut < MAX_DISK_CUTS && polygonValid; cut++) {
			int worst = -1;
			double worstExcess = POLYGON_DELTA;

			for (int v = 0; v < polygonSize; v++) {
				double ex = px[v] - cx;
				double ey = py[v] - cy;
				// Scaled coordinates are small, so no overflow without hypot.
				double excess = Math.sqrt(Math.fma(ex, ex, ey * ey)) - radius;

				if (excess > worstExcess) {
					worstExcess = excess;
					worst = v;
				}
			}

			if (worst < 0) {
				break;
			}

			double ex = px[worst] - cx;
			double ey = py[worst] - cy;
			double length = Math.sqrt(Math.fma(ex, ex, ey * ey));
			double nx = ex / length;
			double ny = ey / length;

			if (!clipPolygon(nx, ny, Math.fma(nx, cx, ny * cy) + radius + POLYGON_DELTA)) {
				break;
			}

			changed = true;
		}

		return changed;
	}

	private void initPolygon() {
		px[0] = 1.0;
		py[0] = -1.0;
		px[1] = 1.0;
		py[1] = 1.0;
		px[2] = -1.0;
		py[2] = 1.0;
		px[3] = -1.0;
		py[3] = -1.0;
		polygonSize = 4;
		polygonValid = true;

		for (int k = 0; k < 4; k++) {
			pr[k] = Math.sqrt(2.0);
		}
	}

	/**
	 * Clip P by the half-plane nx*x + ny*y <= c (Sutherland-Hodgman). New vertices
	 * are interpolated along existing edges, so their error stays within a few ulps
	 * of the polygon's own coordinates.
	 *
	 * @return whether P changed
	 */
	private boolean clipPolygon(double nx, double ny, double c) {
		int n = polygonSize;
		boolean outside = false;

		for (int k = 0; k < n; k++) {
			if (Math.fma(nx, px[k], ny * py[k]) > c) {
				outside = true;
				break;
			}
		}

		if (!outside) {
			return false;
		}

		if (qx.length < n + 1) {
			qx = new double[2 * n + 2];
			qy = new double[2 * n + 2];
		}

		int m = 0;
		double prevX = px[n - 1];
		double prevY = py[n - 1];
		double prevS = Math.fma(nx, prevX, ny * prevY) - c;

		for (int k = 0; k < n; k++) {
			double curX = px[k];
			double curY = py[k];
			double curS = Math.fma(nx, curX, ny * curY) - c;

			if ((prevS <= 0.0) != (curS <= 0.0)) {
				double t = prevS / (prevS - curS);

				qx[m] = Math.fma(t, curX - prevX, prevX);
				qy[m] = Math.fma(t, curY - prevY, prevY);
				m++;
			}

			if (curS <= 0.0) {
				qx[m] = curX;
				qy[m] = curY;
				m++;
			}

			prevX = curX;
			prevY = curY;
			prevS = curS;
		}

		if (m < 3) {
			// Only possible through rounding: the generating site lies strictly inside.
			polygonValid = false;
			return false;
		}

		double[] tx = px;
		double[] ty = py;

		px = qx;
		py = qy;
		qx = tx;
		qy = ty;

		if (pr.length < px.length) {
			pr = new double[px.length];
		}

		for (int k = 0; k < m; k++) {
			pr[k] = Math.sqrt(Math.fma(px[k], px[k], py[k] * py[k]));
		}

		polygonSize = m;

		return true;
	}

	/**
	 * Whether every vertex v of P satisfies |v - b| >= rho * |v| (in scaled local
	 * coordinates, with an allowance), where b ranges over the box [minX, maxX] x
	 * [minY, maxY] and rho bounds w_j / w_i above.
	 *
	 * The feasible set of a bisector, {x : w_j |x| <= w_i |x - b|}, is a disk or
	 * half-plane, so convex: if it holds every vertex of P it holds P, and hence
	 * the convex region, and the bisector cannot cut it.
	 */
	private boolean polygonClear(double minX, double minY, double maxX, double maxY, double rho) {
		if (!polygonValid || !(rho < Double.POSITIVE_INFINITY)) {
			return false;
		}

		for (int k = 0; k < polygonSize; k++) {
			double vx = px[k];
			double vy = py[k];
			double dx = Math.max(0.0, Math.max(minX - vx, vx - maxX));
			double dy = Math.max(0.0, Math.max(minY - vy, vy - maxY));
			double rhs = Math.fma(rho * BOUND_EXPANSION, pr[k], POLYGON_DELTA);

			if (Math.fma(dx, dx, dy * dy) < rhs * rhs) {
				return false;
			}
		}

		return true;
	}

	private boolean siteClear(int index, int j) {
		double bx = (xs[j] - originX) * scale;
		double by = (ys[j] - originY) * scale;

		return polygonClear(bx, by, bx, by, ws[j] / ws[index]);
	}

	/**
	 * Whether no site of the node can cut P. Rounding of the scaled envelope is
	 * monotone, so it still bounds the sites' scaled positions as evaluate()
	 * computes them.
	 */
	private boolean nodeClear(Node node, int index) {
		return polygonClear((node.minX - originX) * scale, (node.minY - originY) * scale, (node.maxX - originX) * scale,
				(node.maxY - originY) * scale, ws[node.maxIndex] / ws[index]);
	}

	private Geometry createClippedPolygon() {
		if (boundary.size() < 3) {
			throw new ArithmeticException("Base region below coordinate resolution");
		}

		double minX = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY;
		double minY = Double.POSITIVE_INFINITY;
		double maxY = Double.NEGATIVE_INFINITY;

		for (Coordinate p : boundary) {
			minX = Math.min(minX, p.x);
			maxX = Math.max(maxX, p.x);
			minY = Math.min(minY, p.y);
			maxY = Math.max(maxY, p.y);
		}

		if (maxX <= box.getMinX() || minX >= box.getMaxX() || maxY <= box.getMinY() || minY >= box.getMaxY()) {
			return gf.createPolygon();
		}

		if (minX >= box.getMinX() && maxX <= box.getMaxX() && minY >= box.getMinY() && maxY <= box.getMaxY()) {
			return createConvexPolygon();
		}

		ArrayList<Coordinate> a = new ArrayList<>(boundary);
		ArrayList<Coordinate> b = new ArrayList<>(boundary.size() + 4);

		if (minX < box.getMinX()) {
			clipSide(a, b, 0, box.getMinX());

			ArrayList<Coordinate> tmp = a;
			a = b;
			b = tmp;
		}

		if (maxX > box.getMaxX()) {
			clipSide(a, b, 1, box.getMaxX());

			ArrayList<Coordinate> tmp = a;
			a = b;
			b = tmp;
		}

		if (minY < box.getMinY()) {
			clipSide(a, b, 2, box.getMinY());

			ArrayList<Coordinate> tmp = a;
			a = b;
			b = tmp;
		}

		if (maxY > box.getMaxY()) {
			clipSide(a, b, 3, box.getMaxY());

			ArrayList<Coordinate> tmp = a;
			a = b;
			b = tmp;
		}

		if (a.size() < 3) {
			return gf.createPolygon();
		}

		boundary.clear();
		boundary.addAll(a);

		/*
		 * Clipping may leave a zero-area line or point when the original polygon merely
		 * touched the rectangle.
		 */
		if (!hasArea(boundary)) {
			return gf.createPolygon();
		}

		return createConvexPolygon();
	}

	private static boolean hasArea(List<Coordinate> points) {
		if (points.size() < 3) {
			return false;
		}

		Coordinate a = points.get(0);
		int i = 1;

		while (i < points.size() && a.equals2D(points.get(i))) {
			i++;
		}

		if (i == points.size()) {
			return false;
		}

		Coordinate b = points.get(i++);

		for (; i < points.size(); i++) {
			if (CGAlgorithmsDD.orientationIndex(a, b, points.get(i)) != 0) {
				return true;
			}
		}

		return false;
	}

	/**
	 * Sutherland-Hodgman clipping against one axis-aligned half-plane.
	 *
	 * 0: x >= value 1: x <= value 2: y >= value 3: y <= value
	 */
	private static void clipSide(List<Coordinate> input, ArrayList<Coordinate> output, int side, double value) {
		output.clear();

		if (input.isEmpty()) {
			return;
		}

		Coordinate previous = input.get(input.size() - 1);
		boolean previousInside = inside(previous, side, value);

		for (Coordinate current : input) {
			boolean currentInside = inside(current, side, value);

			if (previousInside != currentInside) {
				Coordinate crossing = crossing(previous, current, side, value);

				appendUnique(output, crossing);
			}

			if (currentInside) {
				appendUnique(output, current);
			}

			previous = current;
			previousInside = currentInside;
		}

		if (output.size() > 1 && output.get(0).equals2D(output.get(output.size() - 1))) {
			output.remove(output.size() - 1);
		}
	}

	private static boolean inside(Coordinate p, int side, double value) {
		return switch (side) {
			case 0 -> p.x >= value;
			case 1 -> p.x <= value;
			case 2 -> p.y >= value;
			case 3 -> p.y <= value;
			default -> throw new IllegalArgumentException("Invalid side");
		};
	}

	private static Coordinate crossing(Coordinate a, Coordinate b, int side, double value) {
		if (side < 2) {
			if (a.x == value) {
				return a;
			}

			if (b.x == value) {
				return b;
			}

			double t = (value - a.x) / (b.x - a.x);
			double y = Math.fma(t, b.y - a.y, a.y);

			y = Math.max(Math.min(a.y, b.y), Math.min(Math.max(a.y, b.y), y));

			return new Coordinate(value, y);
		}

		if (a.y == value) {
			return a;
		}

		if (b.y == value) {
			return b;
		}

		double t = (value - a.y) / (b.y - a.y);
		double x = Math.fma(t, b.x - a.x, a.x);

		x = Math.max(Math.min(a.x, b.x), Math.min(Math.max(a.x, b.x), x));

		return new Coordinate(x, value);
	}

	private static void appendUnique(ArrayList<Coordinate> points, Coordinate p) {
		int n = points.size();

		if (n == 0 || !points.get(n - 1).equals2D(p)) {
			points.add(p);
		}
	}

	/**
	 * Unified implicit representation:
	 *
	 * k * |x|^2 + 2*c*(nx*x + ny*y) - c*c <= 0
	 *
	 * All coordinates are local to the generating site.
	 *
	 * k > 0 : disk k = 0 : half-plane n.x <= c/2
	 */
	private record Constraint(double nx, double ny, double c, double k) {

		static Constraint halfPlane(double nx, double ny, double distance) {
			return new Constraint(nx, ny, 2.0 * distance, 0.0);
		}

		static Constraint bisector(Site a, Site b, double d) {
			double dx = b.p.x - a.p.x;
			double dy = b.p.y - a.p.y;
			double ux = dx / d;
			double uy = dy / d;

			if (a.w == b.w) {
				// Perpendicular bisector through the midpoint.
				return halfPlane(ux, uy, 0.5 * d);
			}

			double r = a.w / b.w;

			// Stable evaluation of 1 - r^2.
			double k = ((b.w - a.w) / b.w) * (1.0 + r);

			return new Constraint(r * ux, r * uy, r * d, k);
		}

		boolean linear() {
			return k == 0.0;
		}
	}

	private record Hit(Coordinate p, double ux, double uy, double nx, double ny, double support, Constraint constraint) {
	}

	/**
	 * Intersect a ray from the generating site with the convex intersection of all
	 * constraints.
	 */
	private Hit ray(double x, double y) {
		double length = Math.hypot(x, y);

		if (!(length > 0.0) || !Double.isFinite(length)) {
			throw new ArithmeticException("Invalid ray direction");
		}

		double ux = x / length;
		double uy = y / length;
		double best = Double.POSITIVE_INFINITY;
		double bestNx = 0.0;
		double bestNy = 0.0;
		double bestSupport = 0.0;
		Constraint winner = null;

		for (Constraint cut : constraints) {
			double b = Math.fma(cut.nx, ux, cut.ny * uy);
			double t;
			double nx;
			double ny;
			double support;

			if (cut.linear()) {
				if (b <= 0.0) {
					continue;
				}

				/*
				 * 2*c*b*t - c^2 = 0
				 *
				 * t = c / (2*b)
				 */
				support = 0.5 * cut.c;
				t = support / b;

				if (t >= best) {
					continue;
				}

				nx = cut.nx;
				ny = cut.ny;
			} else {
				// k*t^2 + 2*c*b*t - c^2 = 0
				double root = Math.sqrt(Math.fma(b, b, cut.k));
				double alpha;

				if (b >= 0.0) {
					double denominator = root + b;

					t = cut.c / denominator;
					alpha = cut.k / denominator;
				} else {
					alpha = root - b;
					t = cut.c * (alpha / cut.k);
				}

				if (t >= best) {
					continue;
				}

				nx = Math.fma(alpha, ux, cut.nx);
				ny = Math.fma(alpha, uy, cut.ny);

				support = t * root;
			}

			best = t;
			bestNx = nx;
			bestNy = ny;
			bestSupport = support;

			winner = cut;
		}

		if (winner == null || !(best > 0.0) || !Double.isFinite(best) || !(bestSupport > 0.0) || !Double.isFinite(bestSupport)) {
			throw new ArithmeticException("Cannot represent convex boundary intersection");
		}

		return new Hit(new Coordinate(best * ux, best * uy), ux, uy, bestNx, bestNy, bestSupport, winner);
	}

	/**
	 * Adaptive subdivision using supporting half-planes.
	 *
	 * The true convex boundary lies outside chord AB but inside the supporting
	 * tangents at A and B.
	 *
	 * If their intersection T is sufficiently close to AB, the entire intervening
	 * boundary is sufficiently close.
	 *
	 * Otherwise cast a ray towards T and subdivide.
	 */
	private void refine(Hit a, Hit b) {
		// Same supporting line implies the complete chord is an exact boundary segment.
		if (a.constraint == b.constraint && a.constraint.linear()) {
			return;
		}

		double dx = b.p.x - a.p.x;
		double dy = b.p.y - a.p.y;

		if (dx == 0.0 && dy == 0.0) {
			return;
		}

		double da;
		double db;

		if (a.constraint == b.constraint) {
			/*
			 * Same circular constraint.
			 *
			 * The support deficit is proportional to the squared chord length. This avoids
			 * cancellation when the circle is almost a straight line.
			 */
			double length2 = Math.fma(dx, dx, dy * dy);
			double deficit = 0.5 * a.constraint.k * (length2 / a.constraint.c);

			da = deficit / a.support;
			db = deficit / b.support;
		} else {
			/*
			 * Normalized deficits of each endpoint relative to the other endpoint's
			 * supporting plane.
			 */
			da = -Math.fma(a.nx, dx, a.ny * dy) / a.support;
			db = Math.fma(b.nx, dx, b.ny * dy) / b.support;
		}

		/*
		 * A zero deficit means that the other endpoint is already on this supporting
		 * line.
		 */
		if (!(da > 0.0) || !(db > 0.0)) {
			return;
		}

		/*
		 * Construct the direction of the tangent intersection using positive
		 * barycentric coordinates.
		 *
		 * This avoids explicitly dividing by a potentially tiny determinant between
		 * almost parallel tangents.
		 */
		double scale = Math.max(da, db);
		double aa = da / scale;
		double bb = db / scale;
		double sum = aa + bb;
		double wa = aa / sum;
		double wb = bb / sum;

		/*
		 * M = wa*A + wb*B
		 *
		 * Both normalized supporting constraints have the same value at M.
		 */
		double mx = Math.fma(wa, a.p.x, wb * b.p.x);
		double my = Math.fma(wa, a.p.y, wb * b.p.y);
		double deficit = Math.min(da, db) / (1.0 + Math.min(da, db) / scale);
		double denominator = 1.0 - deficit;
		boolean withinTolerance = false;

		if (denominator > 0.0) {
			double tx = mx / denominator;
			double ty = my / denominator;

			if (Double.isFinite(tx) && Double.isFinite(ty)) {
				Coordinate tangentIntersection = new Coordinate(tx, ty);
				double error = Distance.pointToSegment(tangentIntersection, a.p, b.p);

				withinTolerance = error <= chordTol;
			}
		}

		// A smooth circular portion has now met the requested approximation tolerance.
		if (withinTolerance && a.constraint == b.constraint) {
			return;
		}

		Hit m = ray(mx, my);
		boolean tangentRay = true;

		/*
		 * In exceptionally skewed configurations the tangent direction can round onto
		 * an endpoint. Try the angular bisector instead, without introducing an
		 * epsilon.
		 */
		if (!strictlyBetween(a, m, b)) {
			m = ray(a.ux + b.ux, a.uy + b.uy);
			tangentRay = false;

			if (!strictlyBetween(a, m, b)) {
				// No representable interior direction remains.
				return;
			}
		}

		/*
		 * Preserve corners between different constraints, even when already within
		 * chordTol.
		 *
		 * If both constraints are linear and one of them wins the tangent-intersection
		 * ray, their corner has been found directly. This does not hold for the
		 * angular-bisector fallback, which need not point at the corner.
		 */
		boolean exactLinearCorner = tangentRay && a.constraint.linear() && b.constraint.linear() && (m.constraint == a.constraint || m.constraint == b.constraint)
				&& denominator > 0.0;

		if (withinTolerance || exactLinearCorner) {
			append(m);
			return;
		}

		refine(a, m);
		append(m);
		refine(m, b);
	}

	private static boolean strictlyBetween(Hit a, Hit m, Hit b) {
		return CGAlgorithmsDD.orientationIndex(0.0, 0.0, a.ux, a.uy, m.ux, m.uy) > 0 && CGAlgorithmsDD.orientationIndex(0.0, 0.0, m.ux, m.uy, b.ux, b.uy) > 0;
	}

	private void append(Hit hit) {
		double x = originX + hit.p.x;
		double y = originY + hit.p.y;
		Coordinate p = new Coordinate(x, y);

		if (!boundary.isEmpty() && boundary.get(boundary.size() - 1).equals2D(p)) {
			return;
		}

		boundary.add(p);
	}
}
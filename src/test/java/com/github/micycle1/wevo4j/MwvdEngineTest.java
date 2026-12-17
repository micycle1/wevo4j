package com.github.micycle1.wevo4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import com.github.micycle1.wevo4j.MwvdConvexBuilder.Site;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.overlayng.OverlayNG;
import org.locationtech.jts.operation.overlayng.OverlayNGRobust;

class MwvdEngineTest {

	private static final GeometryFactory GF = new GeometryFactory();
	private static final Envelope BOX = new Envelope(-100, 100, -100, 100);

	private static GeometryCollection compute(List<Coordinate> sites, double eps, double chordTol) {
		return new MwvdEngine(GF, BOX, chordTol).computeRegions(sites);
	}

	private static Geometry[] byId(GeometryCollection result) {
		Geometry[] cells = new Geometry[result.getNumGeometries()];

		for (int i = 0; i < result.getNumGeometries(); i++) {
			Geometry cell = result.getGeometryN(i);
			int id = (Integer) cell.getUserData();

			cells[id] = cell;
		}

		return cells;
	}

	private static void assertDiagram(List<Coordinate> sites, GeometryCollection result) {
		Geometry[] cells = byId(result);

		assertEquals(sites.size(), cells.length);

		double sum = 0.0;

		for (int i = 0; i < sites.size(); i++) {
			Geometry cell = cells[i];

			assertNotNull(cell, "Missing cell " + i);
			assertTrue(cell.isValid(), "Invalid cell " + i);

			Coordinate site = sites.get(i);

			assertFalse(cell.isEmpty(), "Empty cell " + i);

			assertTrue(cell.covers(GF.createPoint(site)), "Cell does not contain generating site " + i);

			sum += cell.getArea();
		}

		double expected = BOX.getWidth() * BOX.getHeight();

		assertEquals(expected, sum, expected * 1e-10);

		Geometry union = OverlayNGRobust.union(result);

		assertEquals(expected, union.getArea(), expected * 1e-10);
	}

	@Test
	void epsilonDoesNotChangeResult() {
		List<Coordinate> sites = List.of(new Coordinate(-20, -10, 1.0), new Coordinate(10, 15, 1.000000001), new Coordinate(35, 25, 3.0),
				new Coordinate(-45, 5, 0.25), new Coordinate(0, 0, 0.01));

		Geometry[] reference = byId(compute(sites, 1e-3, 1e-3));

		for (double eps : new double[] { 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-12 }) {
			GeometryCollection result = compute(sites, eps, 1e-3);

			assertDiagram(sites, result);

			Geometry[] actual = byId(result);

			for (int i = 0; i < reference.length; i++) {
				Geometry a = reference[i];
				Geometry b = actual[i];

				if (!a.equalsExact(b)) {
					Geometry difference = OverlayNGRobust.overlay(a, b, OverlayNG.SYMDIFFERENCE);

					fail("""
							Non-deterministic MWVD output
							Site: %d
							Epsilon: %g
							Topologically equal: %s
							Reference area: %.17g
							Actual area: %.17g
							Symmetric difference area: %.17g
							Reference points: %d
							Actual points: %d
							""".formatted(i, eps, a.equalsTopo(b), a.getArea(), b.getArea(), difference.getArea(), a.getNumPoints(), b.getNumPoints()));
				}
			}
		}
	}

	@Test
	void equalWeightSquare() {
		List<Coordinate> sites = List.of(new Coordinate(-10, -10, 1), new Coordinate(10, -10, 1), new Coordinate(10, 10, 1), new Coordinate(-10, 10, 1));
		GeometryCollection result = compute(sites, 1e-5, 1e-3);

		assertDiagram(sites, result);

		for (Geometry cell : byId(result)) {
			assertEquals(10000.0, cell.getArea(), 1e-7);
		}
	}

	@Test
	void nearlyEqualWeights() {
		List<Coordinate> sites = List.of(new Coordinate(-10, 0, 1.0), new Coordinate(10, 0, Math.nextUp(1.0)), new Coordinate(0, 10, 1.00000000001),
				new Coordinate(0, -10, 0.99999999999));

		assertDiagram(sites, compute(sites, 1e-5, 1e-4));
	}

	@Test
	void isolatedCircularCell() {
		List<Coordinate> sites = List.of(new Coordinate(0, 0, 1), new Coordinate(10, 0, 2));
		GeometryCollection result = compute(sites, 1e-5, 1e-4);

		assertDiagram(sites, result);

		Geometry[] cells = byId(result);
		double radius = 20.0 / 3.0;
		double expected = Math.PI * radius * radius;

		assertEquals(expected, cells[0].getArea(), 0.01);

		assertEquals(BOX.getArea() - expected, cells[1].getArea(), 0.01);

		assertTrue(cells[1] instanceof Polygon);

		assertEquals(1, ((Polygon) cells[1]).getNumInteriorRing());
	}

	@Test
	void verySmallCellsAreNotDiscarded() {
		List<Coordinate> sites = List.of(new Coordinate(0, 0, 1e-5), new Coordinate(10, 0, 1), new Coordinate(0, 10, 1), new Coordinate(-10, 0, 1),
				new Coordinate(0, -10, 1));

		GeometryCollection result = compute(sites, 1e-3, 1e-7);

		assertDiagram(sites, result);

		Geometry tiny = byId(result)[0];

		assertTrue(tiny.getArea() > 0.0);
		assertTrue(tiny.getArea() < 1e-6);
	}

	@Test
	void coincidentSites() {
		List<Coordinate> sites = List.of(new Coordinate(0, 0, 1), new Coordinate(0, 0, 2), new Coordinate(20, 0, 1));
		Geometry[] cells = byId(compute(sites, 1e-5, 1e-3));

		assertTrue(cells[0].isEmpty());
		assertFalse(cells[1].isEmpty());
		assertFalse(cells[2].isEmpty());
	}

	@Test
	void engineCanBeReused() {
		MwvdEngine engine = new MwvdEngine(GF, BOX, 1e-3);
		List<Coordinate> a = List.of(new Coordinate(-10, -10, 1), new Coordinate(10, 10, 2));
		List<Coordinate> b = List.of(new Coordinate(0, -10, 1), new Coordinate(0, 10, 2), new Coordinate(10, 0, 3));
		GeometryCollection first = engine.computeRegions(a);

		engine.computeRegions(b);

		GeometryCollection second = engine.computeRegions(a);

		assertTrue(first.equalsExact(second));
	}

	@Test
	void randomDiagrams() {
		for (int seed = 0; seed < 25; seed++) {
			Random random = new Random(seed);
			List<Coordinate> sites = new ArrayList<>();

			for (int i = 0; i < 50; i++) {
				double x = random.nextDouble() * 160.0 - 80.0;
				double y = random.nextDouble() * 160.0 - 80.0;
				double weight = Math.exp(random.nextDouble() * 6.0 - 3.0);

				sites.add(new Coordinate(x, y, weight));
			}

			GeometryCollection result = compute(sites, 1e-5, 1e-3);

			assertDiagram(sites, result);
		}
	}

	@Test
	void equalWeightBisectorIsAtMidpoint() {
		List<Site> sites = List.of(new Site(0, new Coordinate(-10, 0), 1.0), new Site(1, new Coordinate(10, 0), 1.0));
		MwvdConvexBuilder builder = new MwvdConvexBuilder(GF, BOX, 1e-4, sites);
		Geometry base = builder.build(0);

		assertTrue(base.isValid());

		assertEquals(-100.0, base.getEnvelopeInternal().getMinX(), 1e-10);

		assertEquals(0.0, base.getEnvelopeInternal().getMaxX(), 1e-10);

		assertEquals(20000.0, base.getArea(), 1e-7);

		assertTrue(base.covers(GF.createPoint(new Coordinate(-10, 0))));

		assertFalse(base.covers(GF.createPoint(new Coordinate(10, 0))));
	}

	@Test
	void equalWeightConvexQuadrant() {
		List<Site> sites = List.of(new Site(0, new Coordinate(-10, -10), 1.0), new Site(1, new Coordinate(10, -10), 1.0),
				new Site(2, new Coordinate(10, 10), 1.0), new Site(3, new Coordinate(-10, 10), 1.0));

		MwvdConvexBuilder builder = new MwvdConvexBuilder(GF, BOX, 1e-4, sites);
		Geometry base = builder.build(0);

		assertTrue(base.isValid());

		assertEquals(10000.0, base.getArea(), 1e-7);

		assertEquals(0.0, base.getEnvelopeInternal().getMaxX(), 1e-10);

		assertEquals(0.0, base.getEnvelopeInternal().getMaxY(), 1e-10);
	}

	@Test
	void almostEqualWeightsConvergeToHalfPlane() {
		for (double delta : new double[] { 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 0.0 }) {
			List<Site> sites = List.of(new Site(0, new Coordinate(-10, 0), 1.0), new Site(1, new Coordinate(10, 0), 1.0 + delta));
			MwvdConvexBuilder builder = new MwvdConvexBuilder(GF, BOX, 1e-5, sites);
			Geometry base = builder.build(0);

			// Nearest bisector point, in world coordinates.
			double expectedX = -10.0 + 20.0 / (2.0 + delta);

			assertEquals(expectedX, base.getEnvelopeInternal().getMaxX(), 1e-10, "delta = " + delta);

			assertTrue(base.isValid());
		}
	}

	/**
	 * Sites for differential testing, sorted by ascending weight as the builder
	 * requires. Positions lie within BOX and are distinct.
	 */
	static List<Site> differentialSites(String distribution, int n, long seed) {
		Random rnd = new Random(seed);
		List<Site> sites = new ArrayList<>(n);
		int side = (int) Math.ceil(Math.sqrt(n));

		for (int i = 0; i < n; i++) {
			double x = -90 + 180 * rnd.nextDouble();
			double y = -90 + 180 * rnd.nextDouble();
			double w = 1 + rnd.nextDouble();

			switch (distribution) {
				case "uniform" -> {
				}
				case "equal" -> w = 1.0;
				case "grid" -> {
					x = -90 + 180.0 * (i % side) / side;
					y = -90 + 180.0 * (i / side) / side;
					w = 1.0;
				}
				case "clustered" -> {
					x = -60 + 30 * (i % 5) + 3 * rnd.nextGaussian();
					y = -60 + 30 * ((i / 5) % 5) + 3 * rnd.nextGaussian();
				}
				case "logUniform" -> w = Math.exp(rnd.nextDouble() * Math.log(1e6));
				case "nearlyEqual" -> w = 1.0 + 1e-9 * rnd.nextDouble();
				case "collinear" -> y = 0.25 * x;
				case "correlated" -> w = 1.0 + (x + 100) * (y + 100) / 1e3;
				default -> throw new IllegalArgumentException(distribution);
			}

			sites.add(new Site(i, new Coordinate(x, y), w));
		}

		sites.sort(Comparator.naturalOrder());

		return sites;
	}

	/**
	 * The spatial search and radius pruning must reject only constraints that
	 * cannot affect a base region, so the pruned builder must reproduce the
	 * exhaustive reference exactly.
	 */
	@Test
	void prunedBuilderMatchesExhaustiveReference() {
		for (String distribution : List.of("uniform", "equal", "grid", "clustered", "logUniform", "nearlyEqual", "collinear", "correlated")) {
			List<Site> sites = differentialSites(distribution, 400, 7);
			MwvdConvexBuilder pruned = new MwvdConvexBuilder(GF, BOX, 1e-3, sites);
			MwvdConvexBuilder reference = new MwvdConvexBuilder(GF, BOX, 1e-3, sites, true);

			for (int i = 0; i < sites.size() - 1; i++) {
				Geometry expected = reference.build(i);
				Geometry actual = pruned.build(i);

				assertTrue(expected.equalsExact(actual), distribution + " site " + i);
			}
		}
	}
}

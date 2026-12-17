package com.github.micycle1.wevo4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.stream.IntStream;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.coverage.CoverageValidator;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.overlayng.CoverageUnion;

class MwvdCoverageTest {

	private final GeometryFactory gf = new GeometryFactory();

	@Test
	void randomWeightedCoverage() {
		Envelope clip = new Envelope(0, 1000, 0, 1000);

		MwvdEngine engine = new MwvdEngine(gf, clip, 0.01);

		for (int seed = 0; seed < 100; seed++) {
			Random random = new Random(seed);
			List<Coordinate> sites = new ArrayList<>();

			for (int i = 0; i < 100; i++) {
				sites.add(new Coordinate(random.nextDouble() * 1000, random.nextDouble() * 1000, 0.1 + random.nextDouble() * 10));
			}

			GeometryCollection diagram = engine.computeRegions(sites);

			assertCoverage(diagram, gf.toGeometry(clip), seed);
		}
	}

	@Test
	void equalWeightCoverage() {
		Envelope clip = new Envelope(0, 1000, 0, 1000);

		MwvdEngine engine = new MwvdEngine(gf, clip, 0.01);

		Random random = new Random(12345);

		List<Coordinate> sites = new ArrayList<>();

		for (int i = 0; i < 100; i++) {
			sites.add(new Coordinate(random.nextDouble() * 1000, random.nextDouble() * 1000, 1.0));
		}

		assertCoverage(engine.computeRegions(sites), gf.toGeometry(clip), 12345);
	}

	@Test
	void coincidentSitesCoverage() {
		Envelope clip = new Envelope(0, 100, 0, 100);

		MwvdEngine engine = new MwvdEngine(gf, clip, 0.001);

		List<Coordinate> sites = List.of(new Coordinate(20, 20, 1), new Coordinate(20, 20, 2), new Coordinate(20, 20, 2), new Coordinate(80, 80, 3),
				new Coordinate(50, 50, 0.5));

		GeometryCollection diagram = engine.computeRegions(sites);

		assertEquals(sites.size(), diagram.getNumGeometries());

		assertCoverage(diagram, gf.toGeometry(clip), 0);
	}

	private void assertCoverage(GeometryCollection diagram, Geometry domain, int seed) {

		Geometry[] cells = IntStream.range(0, diagram.getNumGeometries()).mapToObj(diagram::getGeometryN).filter(g -> !g.isEmpty()).toArray(Geometry[]::new);

		assertTrue(cells.length > 0);

		for (Geometry cell : cells) {
			assertTrue(cell instanceof Polygon || cell instanceof MultiPolygon, "Non-polygonal cell, seed=" + seed);

			assertTrue(cell.isValid(), "Invalid cell, seed=" + seed + ", site=" + cell.getUserData());
		}

		Geometry[] invalid = CoverageValidator.validate(cells);

		for (int i = 0; i < invalid.length; i++) {
			if (invalid[i] != null) {
				fail("Invalid coverage, seed=" + seed + ", site=" + cells[i].getUserData() + ", edges=" + invalid[i]);
			}
		}

		Geometry union = CoverageUnion.union(gf.buildGeometry(Arrays.asList(cells)));

		assertTrue(union.equalsTopo(domain), "Incomplete coverage, seed=" + seed);
	}
}
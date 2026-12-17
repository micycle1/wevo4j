package com.github.micycle1.wevo4j;

import org.locationtech.jts.geom.Coordinate;

public final class MwvdModel {

	private MwvdModel() {
	}

	public static final class Site implements Comparable<Site> {

		public final int id;
		public final Coordinate p;
		public final double w;

		public Site(int id, Coordinate p, double w) {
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
}
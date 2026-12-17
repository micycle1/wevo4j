[![](https://jitpack.io/v/micycle1/wevo4j.svg)](https://jitpack.io/#micycle1/wevo4j)

# wevo4j

Multiplicatively weighted Voronoi diagrams of point sets, originally based on [wevo](https://github.com/cgalab/wevo).

This project started off as a Java port of the original C++ implementation, but lacking the robust geometric predicates and exact arithmetic afforded by CGAL, the port proved susceptible to numerical instability.

The algorithm was subsequently reformulated to avoid wavefront simulation altogether. Rather than tracking the evolution of expanding weighted circles, **wevo4j exploits a convex decomposition of the multiplicatively weighted Voronoi diagram**, constructing intermediate dominance regions analytically before resolving their overlaps.

The resulting implementation uses double-precision arithmetic, requires no event queue or arbitrary geometric epsilon, and produces polygonal geometries using [JTS](https://github.com/locationtech/jts).

<p align="center">
  <img src="resources/example.png" alt="Multiplicatively weighted Voronoi diagram" width="500">
</p>

## Usage

Sites are supplied as JTS `Coordinate` objects, with the `z` ordinate representing the weight.

```java
import java.util.List;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.GeometryFactory;

import com.github.micycle1.wevo4j.MwvdEngine;

List<Coordinate> sites = List.of(
    new Coordinate(100, 100, 1.0),
    new Coordinate(300, 200, 2.5),
    new Coordinate(500, 400, 1.5),
    new Coordinate(200, 500, 0.8)
);

Envelope bounds = new Envelope(0, 600, 0, 600);

MwvdEngine engine = new MwvdEngine(
    new GeometryFactory(),
    bounds,
    0.01
);

GeometryCollection diagram = engine.computeRegions(sites);

for (int i = 0; i < diagram.getNumGeometries(); i++) {
    Geometry cell = diagram.getGeometryN(i);

    int siteIndex = (Integer) cell.getUserData();
    Coordinate site = sites.get(siteIndex);

    System.out.println("Site: " + site);
    System.out.println("Area: " + cell.getArea());
    System.out.println(cell);
}
```

## Precision

wevo4j uses double-precision floating-point arithmetic. It does not require arbitrary-precision arithmetic, symbolic algebra, or a user-specified numerical epsilon.

The mathematical formulation retains the true weighted bisectors until the intermediate convex boundaries are approximated by line segments.

The principal accuracy parameter is `chordTol`, expressed in the same units as the input coordinates.

| `chordTol` | Indicative use |
|---:|---|
| `1.0` | Coarse visualisations |
| `0.1` | General-purpose rendering |
| `0.01` | High-quality geometry |
| `0.001` | Fine geometric approximation |
| `0.0001` | Very fine geometric approximation |

These values are illustrative and depend on the scale of the input.

Smaller tolerances produce more vertices and generally increase the cost of polygonal overlay operations.

Unlike an epsilon used for floating-point comparisons, `chordTol` controls the geometric approximation of curved boundaries. It does not determine whether weights are considered equal or whether geometric events are detected.

The implementation is nevertheless not an exact geometric kernel. Features smaller than the approximation tolerance may be lost, and independent floating-point overlay operations do not guarantee identical vertex sequences along shared cell boundaries.

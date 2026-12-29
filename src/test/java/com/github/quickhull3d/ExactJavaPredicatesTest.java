package com.github.quickhull3d;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.math.BigDecimal;
import java.util.Random;

import org.junit.jupiter.api.Test;

public class ExactJavaPredicatesTest {

	@Test
	void pointAboveCCWPlaneHasNegativeOrientation() {
		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 0, 0);
		Vertex c = vertex(0, 1, 0);
		Vertex d = vertex(0, 0, 1);

		assertEquals(-1, orientationSign(a, b, c, d));
	}

	@Test
	void pointBelowCCWPlaneHasPositiveOrientation() {
		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 0, 0);
		Vertex c = vertex(0, 1, 0);
		Vertex d = vertex(0, 0, -1);

		assertEquals(1, orientationSign(a, b, c, d));
	}

	@Test
	void coplanarPointsHaveZeroOrientation() {
		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 0, 0);
		Vertex c = vertex(0, 1, 0);
		Vertex d = vertex(0.25, 0.75, 0);

		assertEquals(0, orientationSign(a, b, c, d));
	}

	@Test
	void tiltedCoplanarPointsHaveZeroOrientation() {
		Vertex a = vertex(10, 0, 0);
		Vertex b = vertex(0, 0, 0);
		Vertex c = vertex(0, 3, 4);
		Vertex d = vertex(1, 1.5, 2);

		assertEquals(0, orientationSign(a, b, c, d));
	}

	@Test
	void repeatedVerticesHaveZeroOrientation() {
		Vertex a = vertex(1, 2, 3);
		Vertex b = vertex(4, 5, 6);
		Vertex c = vertex(7, 8, 10);

		assertEquals(0, orientationSign(a, a, b, c));
		assertEquals(0, orientationSign(a, b, a, c));
		assertEquals(0, orientationSign(a, b, c, a));
		assertEquals(0, orientationSign(a, b, c, b));
		assertEquals(0, orientationSign(a, b, c, c));
	}

	@Test
	void collinearPlaneVerticesHaveZeroOrientation() {
		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 2, 3);
		Vertex c = vertex(2, 4, 6);
		Vertex d = vertex(5, -3, 7);

		assertEquals(0, orientationSign(a, b, c, d));
	}

	@Test
	void swappingTwoVerticesReversesOrientation() {
		Random random = new Random(42);

		for (int i = 0; i < 1000; i++) {
			Vertex a = randomVertex(random);
			Vertex b = randomVertex(random);
			Vertex c = randomVertex(random);
			Vertex d = randomVertex(random);

			int sign = orientationSign(a, b, c, d);

			assertEquals(-sign, orientationSign(b, a, c, d));
			assertEquals(-sign, orientationSign(a, c, b, d));
			assertEquals(-sign, orientationSign(a, b, d, c));
		}
	}

	@Test
	void swappingBothVertexPairsPreservesOrientation() {
		Random random = new Random(123);

		for (int i = 0; i < 1000; i++) {
			Vertex a = randomVertex(random);
			Vertex b = randomVertex(random);
			Vertex c = randomVertex(random);
			Vertex d = randomVertex(random);

			assertEquals(orientationSign(a, b, c, d), orientationSign(b, a, d, c));
		}
	}

	@Test
	void tinyPositiveAndNegativeOffsetsAreDistinguished() {
		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 0, 0);
		Vertex c = vertex(0, 1, 0);

		for (double dz : new double[] { 1e-10, 1e-20, 1e-50, 1e-100, 1e-200, 1e-300 }) {
			assertEquals(-1, orientationSign(a, b, c, vertex(0.25, 0.25, dz)));

			assertEquals(1, orientationSign(a, b, c, vertex(0.25, 0.25, -dz)));
		}
	}

	@Test
	void largeTranslationPreservesOrientation() {
		double t = 1e12;

		Vertex a = vertex(t, t, t);
		Vertex b = vertex(t + 1, t, t);
		Vertex c = vertex(t, t + 1, t);

		assertEquals(-1, orientationSign(a, b, c, vertex(t, t, t + 1)));

		assertEquals(1, orientationSign(a, b, c, vertex(t, t, t - 1)));

		assertEquals(0, orientationSign(a, b, c, vertex(t + 1, t + 1, t)));
	}

	@Test
	void randomOrientationsMatchExactArithmetic() {
		Random random = new Random(123456789L);

		for (int i = 0; i < 1000; i++) {
			Vertex a = randomVertex(random);
			Vertex b = randomVertex(random);
			Vertex c = randomVertex(random);
			Vertex d = randomVertex(random);

			assertExactOrientation(a, b, c, d);
		}
	}

	@Test
	void nearlyCoplanarOrientationsMatchExactArithmetic() {
		Random random = new Random(987654321L);

		for (int i = 0; i < 1000; i++) {
			Vertex a = randomVertex(random);
			Vertex b = randomVertex(random);
			Vertex c = randomVertex(random);

			double u = random.nextDouble();
			double v = random.nextDouble();

			// Compute a point approximately in the plane of abc.
			// Floating-point rounding determines its actual orientation.
			double x = a.x() + u * (b.x() - a.x()) + v * (c.x() - a.x());

			double y = a.y() + u * (b.y() - a.y()) + v * (c.y() - a.y());

			double z = a.z() + u * (b.z() - a.z()) + v * (c.z() - a.z());

			assertExactOrientation(a, b, c, vertex(x, y, z));

			// Perturb by a single representable double.
			assertExactOrientation(a, b, c, vertex(x, y, Math.nextUp(z)));

			assertExactOrientation(a, b, c, vertex(x, y, Math.nextDown(z)));
		}
	}

	@Test
	void exactlyCoplanarIntegerPlanesMatchExactArithmetic() {
		Random random = new Random(65537L);

		for (int i = 0; i < 1000; i++) {
			int ax = random.nextInt(1000) - 500;
			int ay = random.nextInt(1000) - 500;
			int offset = random.nextInt(1000) - 500;

			Vertex a = randomPlaneVertex(random, ax, ay, offset);
			Vertex b = randomPlaneVertex(random, ax, ay, offset);
			Vertex c = randomPlaneVertex(random, ax, ay, offset);
			Vertex d = randomPlaneVertex(random, ax, ay, offset);

			assertEquals(0, orientationSign(a, b, c, d));
		}
	}

	@Test
	void alternatingExactAndFastPathsRemainIndependent() {
		Random random = new Random(13579L);

		Vertex a = vertex(0, 0, 0);
		Vertex b = vertex(1, 0, 0);
		Vertex c = vertex(0, 1, 0);

		for (int i = 0; i < 500; i++) {
			assertEquals(0, orientationSign(a, b, c, vertex(0.5, 0.5, 0)));

			assertExactOrientation(randomVertex(random), randomVertex(random), randomVertex(random), randomVertex(random));

			assertEquals(-1, orientationSign(a, b, c, vertex(0.5, 0.5, 1)));
		}
	}

	private static void assertExactOrientation(Vertex a, Vertex b, Vertex c, Vertex d) {

		int expected = exactOrientationSign(a, b, c, d);
		int actual = orientationSign(a, b, c, d);

		assertEquals(expected, actual,
				() -> "Incorrect orientation for:\n" + "a = " + a.pnt + "\n" + "b = " + b.pnt + "\n" + "c = " + c.pnt + "\n" + "d = " + d.pnt);
	}

	/**
	 * All operations are exact BigDecimal operations without a finite MathContext.
	 *
	 * new BigDecimal(double) is intentional: it preserves the exact binary
	 * floating-point input value.
	 */
	private static int exactOrientationSign(Vertex a, Vertex b, Vertex c, Vertex d) {

		BigDecimal adx = decimal(a.x()).subtract(decimal(d.x()));
		BigDecimal ady = decimal(a.y()).subtract(decimal(d.y()));
		BigDecimal adz = decimal(a.z()).subtract(decimal(d.z()));

		BigDecimal bdx = decimal(b.x()).subtract(decimal(d.x()));
		BigDecimal bdy = decimal(b.y()).subtract(decimal(d.y()));
		BigDecimal bdz = decimal(b.z()).subtract(decimal(d.z()));

		BigDecimal cdx = decimal(c.x()).subtract(decimal(d.x()));
		BigDecimal cdy = decimal(c.y()).subtract(decimal(d.y()));
		BigDecimal cdz = decimal(c.z()).subtract(decimal(d.z()));

		BigDecimal first = adx.multiply(bdy.multiply(cdz).subtract(bdz.multiply(cdy)));

		BigDecimal second = ady.multiply(bdx.multiply(cdz).subtract(bdz.multiply(cdx)));

		BigDecimal third = adz.multiply(bdx.multiply(cdy).subtract(bdy.multiply(cdx)));

		return first.subtract(second).add(third).signum();
	}

	private static BigDecimal decimal(double value) {
		return new BigDecimal(value);
	}

	private static int orientationSign(Vertex a, Vertex b, Vertex c, Vertex d) {

		double determinant = ExactJavaPredicates.orient(a, b, c, d);

		assertTrue(Double.isFinite(determinant), "Non-finite orientation determinant");

		if (determinant > 0) {
			return 1;
		}

		if (determinant < 0) {
			return -1;
		}

		return 0;
	}

	private static Vertex randomPlaneVertex(Random random, int ax, int ay, int offset) {

		int x = random.nextInt(1000) - 500;
		int y = random.nextInt(1000) - 500;

		int z = ax * x + ay * y + offset;

		return vertex(x, y, z);
	}

	private static Vertex randomVertex(Random random) {
		return vertex(2 * random.nextDouble() - 1, 2 * random.nextDouble() - 1, 2 * random.nextDouble() - 1);
	}

	private static Vertex vertex(double x, double y, double z) {
		return new Vertex(x, y, z, -1);
	}
}
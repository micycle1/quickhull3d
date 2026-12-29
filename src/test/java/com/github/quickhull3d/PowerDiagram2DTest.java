package com.github.quickhull3d;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;

public class PowerDiagram2DTest {

	private static final double EPS = 1e-9;

	@Test
	public void computeCells_squareCornersMatchExpectedPolygons() {
		double[] x = { 0.0, 2.0, 2.0, 0.0 };
		double[] y = { 0.0, 0.0, 2.0, 2.0 };
		double[] w = { 0.0, 0.0, 0.0, 0.0 };
		PowerDiagram2D.Rect clip = new PowerDiagram2D.Rect(0.0, 0.0, 2.0, 2.0);

		List<PowerDiagram2D.Cell> cells = PowerDiagram2D.computeCells(x, y, w, clip);
		assertEquals(4, cells.size());

		Map<Integer, List<PowerDiagram2D.Pt>> expected = Map.of(
				0, List.of(new PowerDiagram2D.Pt(0.0, 0.0), new PowerDiagram2D.Pt(1.0, 0.0), new PowerDiagram2D.Pt(1.0, 1.0), new PowerDiagram2D.Pt(0.0, 1.0)),
				1, List.of(new PowerDiagram2D.Pt(1.0, 0.0), new PowerDiagram2D.Pt(2.0, 0.0), new PowerDiagram2D.Pt(2.0, 1.0), new PowerDiagram2D.Pt(1.0, 1.0)),
				2, List.of(new PowerDiagram2D.Pt(1.0, 1.0), new PowerDiagram2D.Pt(2.0, 1.0), new PowerDiagram2D.Pt(2.0, 2.0), new PowerDiagram2D.Pt(1.0, 2.0)),
				3, List.of(new PowerDiagram2D.Pt(0.0, 1.0), new PowerDiagram2D.Pt(1.0, 1.0), new PowerDiagram2D.Pt(1.0, 2.0), new PowerDiagram2D.Pt(0.0, 2.0)));

		for (PowerDiagram2D.Cell cell : cells) {
			assertPolygonMatches(cell.polygon(), expected.get(cell.siteIndex()), cell.siteIndex());
		}
	}

	@Test
	public void computeCells_heavierWeightExpandsCell() {
		double[] x = { 0.0, 2.0, 2.0, 0.0 };
		double[] y = { 0.0, 0.0, 2.0, 2.0 };
		double[] baseW = { 0.0, 0.0, 0.0, 0.0 };
		double[] heavierW = { 2.0, 0.0, 0.0, 0.0 };
		PowerDiagram2D.Rect clip = new PowerDiagram2D.Rect(0.0, 0.0, 2.0, 2.0);

		List<PowerDiagram2D.Cell> baseCells = PowerDiagram2D.computeCells(x, y, baseW, clip);
		List<PowerDiagram2D.Cell> heavierCells = PowerDiagram2D.computeCells(x, y, heavierW, clip);

		PowerDiagram2D.Cell baseCell = findCell(baseCells, 0);
		PowerDiagram2D.Cell heavierCell = findCell(heavierCells, 0);

		double baseArea = polygonArea(baseCell.polygon());
		double heavierArea = polygonArea(heavierCell.polygon());

		assertTrue(heavierArea > baseArea, "Heavier weight should grow the power cell for site 0");
	}

	@Test
	public void computeCells_unitGridGivesUnitSquares() {
		assertGridGivesEqualSquares(3, 1.0);
		assertGridGivesEqualSquares(10, 1.0);
	}

	@Test
	public void computeCells_gridWithInexactSpacingGivesEqualSquares() {
		// 0.1 is not exact in binary, so only some of the cocircular faces merge
		assertGridGivesEqualSquares(10, 0.1);
	}

	/**
	 * On a regular grid every 2x2 block of sites is cocircular, so the lower hull
	 * faces are quads rather than triangles. Every site must still get its own
	 * square cell.
	 */
	private static void assertGridGivesEqualSquares(int size, double spacing) {
		int n = size * size;
		double[] x = new double[n];
		double[] y = new double[n];
		double[] w = new double[n];
		for (int i = 0; i < n; i++) {
			x[i] = spacing * (i % size);
			y[i] = spacing * (i / size);
		}
		double min = -0.5 * spacing;
		double max = (size - 0.5) * spacing;

		List<PowerDiagram2D.Cell> cells = PowerDiagram2D.computeCells(x, y, w, new PowerDiagram2D.Rect(min, min, max, max));

		assertEquals(n, cells.size(), "Every grid site should have a cell");
		double h = 0.5 * spacing;
		for (PowerDiagram2D.Cell cell : cells) {
			int i = cell.siteIndex();
			assertEquals(spacing * spacing, polygonArea(cell.polygon()), EPS, "Site " + i + " has the wrong area");
			for (PowerDiagram2D.Pt p : cell.polygon()) {
				assertTrue(Math.abs(p.x() - x[i]) <= h + EPS && Math.abs(p.y() - y[i]) <= h + EPS,
						() -> "Site " + i + " has a vertex outside its square: " + p);
			}
		}
	}

	private static PowerDiagram2D.Cell findCell(List<PowerDiagram2D.Cell> cells, int siteIndex) {
		return cells.stream().filter(cell -> cell.siteIndex() == siteIndex).findFirst()
				.orElseThrow(() -> new AssertionError("Missing cell for site " + siteIndex));
	}

	private static double polygonArea(List<PowerDiagram2D.Pt> polygon) {
		double sum = 0.0;
		for (int i = 0; i < polygon.size(); i++) {
			PowerDiagram2D.Pt current = polygon.get(i);
			PowerDiagram2D.Pt next = polygon.get((i + 1) % polygon.size());
			sum += (current.x() * next.y()) - (next.x() * current.y());
		}
		return Math.abs(sum) * 0.5;
	}

	private static void assertPolygonMatches(List<PowerDiagram2D.Pt> actual, List<PowerDiagram2D.Pt> expected, int siteIndex) {
		assertEquals(expected.size(), actual.size(), "Site " + siteIndex + " returned unexpected vertex count");
		for (PowerDiagram2D.Pt expectedPt : expected) {
			assertTrue(actual.stream().anyMatch(actualPt -> closeEnough(actualPt, expectedPt)),
					() -> "Site " + siteIndex + " polygon is missing expected point " + expectedPt);
		}
	}

	private static boolean closeEnough(PowerDiagram2D.Pt a, PowerDiagram2D.Pt b) {
		double dx = a.x() - b.x();
		double dy = a.y() - b.y();
		return dx * dx + dy * dy < EPS * EPS;
	}
}

package com.github.quickhull3d;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;

import com.github.quickhull3d.PowerDiagram2D.Cell;
import com.github.quickhull3d.PowerDiagram2D.Pt;
import com.github.quickhull3d.PowerDiagram2D.Rect;
import com.github.quickhull3d.PowerDiagram2D.Site;

public class PowerDiagram2DTest {

    private static final double REL_EPS = 1e-10;

    private static final Rect UNIT = new Rect(0, 0, 1, 1);
    private static final Rect BOX = new Rect(0, 0, 2, 2);

    // ================================================================
    // Input validation
    // ================================================================

    @Nested
    class InputValidation {

        @Test
        void rejectsMismatchedXAndYLengths() {
            assertThrows(IllegalArgumentException.class, () ->
                PowerDiagram2D.computeCells(
                    new double[] { 0, 1 },
                    new double[] { 0 },
                    new double[] { 0, 0 },
                    UNIT
                )
            );
        }

        @Test
        void rejectsMismatchedWeightLength() {
            assertThrows(IllegalArgumentException.class, () ->
                PowerDiagram2D.computeCells(
                    new double[] { 0, 1 },
                    new double[] { 0, 1 },
                    new double[] { 0 },
                    UNIT
                )
            );
        }

        @Test
        void emptyInputReturnsNoCells() {
            assertTrue(PowerDiagram2D.computeCells(
                new double[0],
                new double[0],
                new double[0],
                UNIT
            ).isEmpty());
        }

        @Test
        void emptyInputWithAutomaticClipReturnsNoCells() {
            assertTrue(PowerDiagram2D.computeCells(
                new double[0],
                new double[0],
                new double[0],
                null
            ).isEmpty());
        }

        @Test
        void doesNotModifyInputArrays() {
            double[] x = { 0, 2, 0, 3, 1 };
            double[] y = { 0, 0, 2, 3, 1 };
            double[] w = { 0, 1, -1, 0, 0.5 };

            double[] originalX = x.clone();
            double[] originalY = y.clone();
            double[] originalW = w.clone();

            PowerDiagram2D.computeCells(x, y, w, BOX);

            assertTrue(Arrays.equals(originalX, x));
            assertTrue(Arrays.equals(originalY, y));
            assertTrue(Arrays.equals(originalW, w));
        }
    }

    // ================================================================
    // Small and degenerate configurations
    // ================================================================

    @Nested
    class DegenerateConfigurations {

        @Test
        void singleSiteOwnsEntireRectangle() {
            Rect clip = new Rect(-3, -2, 7, 5);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(1, 1)
            );

            assertEquals(Set.of(0), cells.keySet());
            assertRectangle(cells, 0, -3, -2, 7, 5);
        }

        @Test
        void singleSiteOutsideClipStillOwnsEntireRectangle() {
            Map<Integer, List<Pt>> cells = diagram(
                UNIT,
                site(100, -200, 42)
            );

            assertRectangle(cells, 0, 0, 0, 1, 1);
        }

        @Test
        void twoHorizontalSitesSplitRectangleVertically() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 1),
                site(2, 1)
            );

            assertEquals(Set.of(0, 1), cells.keySet());

            assertRectangle(cells, 0, 0, 0, 1, 2);
            assertRectangle(cells, 1, 1, 0, 2, 2);
        }

        @Test
        void twoVerticalSitesSplitRectangleHorizontally() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(1, 0),
                site(1, 2)
            );

            assertRectangle(cells, 0, 0, 0, 2, 1);
            assertRectangle(cells, 1, 0, 1, 2, 2);
        }

        @Test
        void twoDiagonalSitesProduceTriangles() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 2)
            );

            assertPolygon(cells, 0,
                pt(0, 0),
                pt(2, 0),
                pt(0, 2)
            );

            assertPolygon(cells, 1,
                pt(2, 0),
                pt(2, 2),
                pt(0, 2)
            );
        }

        @Test
        void threeSitesProduceExpectedDiagram() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 0),
                site(0, 2)
            );

            assertEquals(Set.of(0, 1, 2), cells.keySet());

            assertRectangle(cells, 0, 0, 0, 1, 1);

            assertPolygon(cells, 1,
                pt(1, 0),
                pt(2, 0),
                pt(2, 2),
                pt(1, 1)
            );

            assertPolygon(cells, 2,
                pt(0, 1),
                pt(1, 1),
                pt(2, 2),
                pt(0, 2)
            );
        }

        @Test
        void collinearSitesProduceParallelStrips() {
            Rect clip = new Rect(-1, -2, 7, 2);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(2, 0),
                site(4, 0),
                site(6, 0)
            );

            assertEquals(4, cells.size());

            assertRectangle(cells, 0, -1, -2, 1, 2);
            assertRectangle(cells, 1, 1, -2, 3, 2);
            assertRectangle(cells, 2, 3, -2, 5, 2);
            assertRectangle(cells, 3, 5, -2, 7, 2);
        }

        @Test
        void weightedCollinearSitesProduceUnequalStrips() {
            Rect clip = new Rect(-1, -2, 7, 2);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(2, 0, 2),
                site(4, 0),
                site(6, 0)
            );

            assertRectangle(cells, 0, -1, -2, 0.5, 2);
            assertRectangle(cells, 1, 0.5, -2, 3.5, 2);
            assertRectangle(cells, 2, 3.5, -2, 5, 2);
            assertRectangle(cells, 3, 5, -2, 7, 2);
        }

        @Test
        void fourCocircularSitesProduceFourSquares() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 0),
                site(2, 2),
                site(0, 2)
            );

            assertEquals(Set.of(0, 1, 2, 3), cells.keySet());

            assertRectangle(cells, 0, 0, 0, 1, 1);
            assertRectangle(cells, 1, 1, 0, 2, 1);
            assertRectangle(cells, 2, 1, 1, 2, 2);
            assertRectangle(cells, 3, 0, 1, 1, 2);
        }

        @Test
        void weightedSitesWithCoplanarLiftingRemainValid() {
            // w = x² + y², so every lifted point has z = 0.
            Rect clip = new Rect(-2, -2, 2, 2);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(-2, -1, 5),
                site( 2, -1, 5),
                site( 2,  1, 5),
                site(-2,  1, 5),
                site( 0,  0, 0)
            );

            // The center only ties at the origin and has zero area.
            assertEquals(Set.of(0, 1, 2, 3), cells.keySet());

            assertRectangle(cells, 0, -2, -2, 0, 0);
            assertRectangle(cells, 1, 0, -2, 2, 0);
            assertRectangle(cells, 2, 0, 0, 2, 2);
            assertRectangle(cells, 3, -2, 0, 0, 2);
        }
    }

    // ================================================================
    // Polygonal lower hull faces
    // ================================================================

    @Nested
    class PolygonalLowerHull {

        @Test
        void quadrilateralLowerFaceIsNotDiscarded() {
            // Four corners lift to z = -1.
            // The center lifts to z = 0.
            //
            // The lower hull consists of one quadrilateral.
            Rect clip = new Rect(-2, -2, 2, 2);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(-1, -1, 3),
                site( 1, -1, 3),
                site( 1,  1, 3),
                site(-1,  1, 3),
                site( 0,  0, 0)
            );

            assertEquals(Set.of(0, 1, 2, 3), cells.keySet());

            assertRectangle(cells, 0, -2, -2, 0, 0);
            assertRectangle(cells, 1, 0, -2, 2, 0);
            assertRectangle(cells, 2, 0, 0, 2, 2);
            assertRectangle(cells, 3, -2, 0, 0, 2);
        }

        @Test
        void mixedTriangularAndQuadrilateralFacesAreProcessed() {
            Rect clip = new Rect(-1, -1, 5, 3);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(4, 1)
            );

            assertEquals(Set.of(0, 1, 2, 3, 4), cells.keySet());
        }

        @Test
        void eightSidedLowerFaceIsNotDiscarded() {
            // All outer points lie exactly on x² + y² = 25.
            // The center is lifted above their common plane.
            Rect clip = new Rect(-10, -10, 10, 10);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site( 5,  0),
                site( 3,  4),
                site( 0,  5),
                site(-3,  4),
                site(-5,  0),
                site(-3, -4),
                site( 0, -5),
                site( 3, -4),
                site( 0,  0, -30)
            );

            assertEquals(8, cells.size());
            assertFalse(cells.containsKey(8));
        }
    }

    // ================================================================
    // Regular grids
    // ================================================================

    @Nested
    class RegularGrids {

        @Test
        void twoByTwoGrid() {
            assertGrid(2, 2, 1.0);
        }

        @Test
        void threeByThreeGrid() {
            assertGrid(3, 3, 1.0);
        }

        @Test
        void tenByTenGrid() {
            assertGrid(10, 10, 1.0);
        }

        @Test
        void rectangularGrid() {
            assertGrid(7, 13, 1.0);
        }

        @Test
        void gridWithInexactBinarySpacing() {
            assertGrid(10, 10, 0.1);
        }

        @Test
        void gridWithSmallSpacing() {
            assertGrid(5, 5, 1e-7);
        }

        @Test
        void gridWithLargeSpacing() {
            assertGrid(5, 5, 1e5);
        }

        @Test
        void gridWithNegativeCoordinates() {
            assertGrid(6, 6, 0.25, -10, -20);
        }

        @Test
        void gridWithLargeCoordinateOffset() {
            assertGrid(5, 5, 1.0, 1e9, -1e9);
        }
    }

    // ================================================================
    // Weights and hidden sites
    // ================================================================

    @Nested
    class Weights {

        @Test
        void positiveWeightMovesBisectorTowardOtherSite() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 1, 2),
                site(2, 1, 0)
            );

            // 4x <= 4 + 2, therefore x <= 1.5.
            assertRectangle(cells, 0, 0, 0, 1.5, 2);
            assertRectangle(cells, 1, 1.5, 0, 2, 2);
        }

        @Test
        void negativeWeightShrinksCell() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 1, -2),
                site(2, 1, 0)
            );

            assertRectangle(cells, 0, 0, 0, 0.5, 2);
            assertRectangle(cells, 1, 0.5, 0, 2, 2);
        }

        @Test
        void weightedSquareProducesExactPentagon() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                weightedSquare(0, 0, 1, 0)
            );

            assertEquals(4, cells.size());

            assertPolygon(cells, 0,
                pt(0, 0),
                pt(1.5, 0),
                pt(1.5, 1),
                pt(1, 1.5),
                pt(0, 1.5)
            );

            assertEquals(2.125, signedArea(cells.get(0)), REL_EPS);
        }

        @Test
        void increasingWeightMonotonicallyIncreasesCellArea() {
            double previousArea = 0;

            for (double weight : new double[] { -1, -0.5, 0, 0.5, 1, 2, 3 }) {
                Map<Integer, List<Pt>> cells = diagram(
                    BOX,
                    site(0, 0, weight),
                    site(2, 0),
                    site(2, 2),
                    site(0, 2)
                );

                double area = signedArea(requireCell(cells, 0));

                assertTrue(
                    area > previousArea,
                    "Cell did not grow at weight " + weight
                );

                previousArea = area;
            }
        }

        @Test
        void heavilyWeightedSiteCanOwnEntireClip() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0, 100),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(1, 1)
            );

            assertEquals(Set.of(0), cells.keySet());
            assertRectangle(cells, 0, 0, 0, 2, 2);
        }

        @Test
        void interiorSiteWithLargeNegativeWeightIsHidden() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(1, 1, -100)
            );

            assertEquals(Set.of(0, 1, 2, 3), cells.keySet());
            assertFalse(cells.containsKey(4));
        }

        @Test
        void interiorSiteWithZeroWeightProducesDiamond() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(1, 1)
            );

            assertEquals(5, cells.size());

            assertPolygon(cells, 4,
                pt(1, 0),
                pt(2, 1),
                pt(1, 2),
                pt(0, 1)
            );

            assertEquals(2.0, signedArea(cells.get(4)), REL_EPS);
        }

        @Test
        void siteWhoseCellCollapsesToSinglePointIsOmitted() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(1, 1, -2)
            );

            assertEquals(Set.of(0, 1, 2, 3), cells.keySet());
        }

        @Test
        void coincidentSitesKeepOnlyHigherWeight() {
            Map<Integer, List<Pt>> cells = diagram(
                BOX,
                site(0, 0, -5),
                site(0, 0, 1),
                site(2, 0),
                site(2, 2),
                site(0, 2),
                site(1, 1)
            );

            assertFalse(cells.containsKey(0));
            assertTrue(cells.containsKey(1));
        }
    }

    // ================================================================
    // Clipping
    // ================================================================

    @Nested
    class Clipping {

        @Test
        void sitesOutsideClipCanStillHaveCells() {
            Map<Integer, List<Pt>> cells = diagram(
                UNIT,
                site(-1, 0.5),
                site(2, 0.5)
            );

            assertRectangle(cells, 0, 0, 0, 0.5, 1);
            assertRectangle(cells, 1, 0.5, 0, 1, 1);
        }

        @Test
        void cellsCompletelyOutsideClipAreOmitted() {
            Rect clip = new Rect(0.1, 0.1, 0.4, 0.4);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(2, 0),
                site(0, 2),
                site(4, 4)
            );

            assertEquals(Set.of(0), cells.keySet());
            assertRectangle(cells, 0, 0.1, 0.1, 0.4, 0.4);
        }

        @Test
        void cellsTouchingOnlyBoundaryAreOmitted() {
            Map<Integer, List<Pt>> cells = diagram(
                UNIT,
                site(0, 0),
                site(2, 0),
                site(0, 2),
                site(4, 4)
            );

            // Sites 1 and 2 touch only the rectangle's boundary.
            assertEquals(Set.of(0), cells.keySet());
            assertRectangle(cells, 0, 0, 0, 1, 1);
        }

        @Test
        void clippingDoesNotCreateVerticesOutsideRectangle() {
            double d = 1e-3;

            // The entire rectangle is just to the right of
            // the bisector between sites 0 and 1.
            Rect clip = new Rect(
                0.5 * d + 2e-10,
                0,
                0.9 * d,
                0.25 * d
            );

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(d, 0),
                site(0, d),
                site(2 * d, 2 * d)
            );

            assertEquals(Set.of(1), cells.keySet());
        }

        @Test
        void nonSquareClipIsCompletelyCovered() {
            Rect clip = new Rect(-10, -0.1, 10, 0.1);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(-5, 0),
                site(0, 0),
                site(5, 0),
                site(0, 3)
            );

            assertEquals(Set.of(0, 1, 2), cells.keySet());

            assertRectangle(cells, 0, -10, -0.1, -2.5, 0.1);
            assertRectangle(cells, 1, -2.5, -0.1, 2.5, 0.1);
            assertRectangle(cells, 2, 2.5, -0.1, 10, 0.1);
        }

        @Test
        void automaticClipProducesValidCells() {
            Site[] sites = {
                site(-4, -2),
                site(3, -1),
                site(1, 5),
                site(0, 0),
                site(-2, 3)
            };

            List<Cell> cells = PowerDiagram2D.computeCells(
                Arrays.asList(sites), null
            );

            assertEquals(sites.length, cells.size());

            for (Cell cell : cells) {
                List<Pt> polygon = cell.polygon();
                Site site = sites[cell.siteIndex()];

                assertTrue(polygon.size() >= 3);
                assertTrue(signedArea(polygon) > 0);

                for (int i = 0; i < polygon.size(); i++) {
                    Pt a = polygon.get(i);
                    Pt b = polygon.get((i + 1) % polygon.size());

                    assertTrue(
                        cross(a, b, pt(site.x(), site.y())) >= -REL_EPS,
                        "Unweighted site should lie in its own cell"
                    );
                }
            }
        }
    }

    // ================================================================
    // Numerical robustness and invariance
    // ================================================================

    @Nested
    class NumericalRobustness {

        @Test
        void smallCoordinatesDoNotProduceOverlappingCells() {
            double d = 1e-7;

            Rect clip = new Rect(0, 0, 2 * d, 2 * d);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(0, 0),
                site(d, 0),
                site(0, d),
                site(2 * d, 2 * d)
            );

            assertEquals(4, cells.size());
        }

        @Test
        void weightedDiagramIsInvariantUnderLargeTranslation() {
            assertWeightedSquare(1e9, -1e9, 1, 0);
        }

        @Test
        void translatedDiagramMatchesOriginal() {
            Random random = new Random(42);
            int n = 60;
            double[] x = new double[n];
            double[] y = new double[n];
            double[] w = new double[n];
            for (int i = 0; i < n; i++) {
                // multiples of 2^-10, so that adding the offsets is exact
                x[i] = random.nextInt(1024) / 1024.0;
                y[i] = random.nextInt(1024) / 1024.0;
                w[i] = random.nextInt(8) / 1024.0;
            }
            List<Cell> expected = PowerDiagram2D.computeCells(
                x, y, w, new Rect(-1, -1, 2, 2));

            // each axis is offset on its own as well as both together
            double[][] offsets = {{1e3, 0}, {0, -1e6}, {1e9, 1}, {-1e9, 1e9}, {1e12, -1e12}};
            for (double[] offset : offsets) {
                double dx = offset[0];
                double dy = offset[1];
                double[] movedX = Arrays.stream(x).map(v -> v + dx).toArray();
                double[] movedY = Arrays.stream(y).map(v -> v + dy).toArray();
                Rect clip = new Rect(dx - 1, dy - 1, dx + 2, dy + 2);
                List<Cell> actual = PowerDiagram2D.computeCells(movedX, movedY, w, clip);

                // vertices can only be as accurate as the doubles that hold them
                double tolerance = 1e-9 + 4 * Math.max(Math.ulp(dx), Math.ulp(dy));
                assertEquals(expected.size(), actual.size());
                for (int i = 0; i < expected.size(); i++) {
                    assertEquals(expected.get(i).siteIndex(), actual.get(i).siteIndex());
                    assertVerticesMatch(expected.get(i).polygon(), actual.get(i).polygon(), dx, dy, tolerance);
                    for (Pt p : actual.get(i).polygon()) {
                        assertTrue(p.x() >= clip.xmin() && p.x() <= clip.xmax());
                        assertTrue(p.y() >= clip.ymin() && p.y() <= clip.ymax());
                    }
                }
            }
        }

        private void assertVerticesMatch(List<Pt> expected, List<Pt> actual,
                                         double dx, double dy, double tolerance) {
            for (Pt p : expected) {
                assertTrue(actual.stream().anyMatch(q -> Math.abs(q.x() - dx - p.x()) <= tolerance
                    && Math.abs(q.y() - dy - p.y()) <= tolerance), "No vertex near " + p);
            }
            for (Pt q : actual) {
                assertTrue(expected.stream().anyMatch(p -> Math.abs(q.x() - dx - p.x()) <= tolerance
                    && Math.abs(q.y() - dy - p.y()) <= tolerance), "Unexpected vertex " + q);
            }
        }

        @Test
        void sitesVeryCloseTogetherNearZeroStayDistinct() {
            // moving the origin to the middle of these would merge the first two
            List<Cell> cells = PowerDiagram2D.computeCells(
                new double[] {1e-20, 2e-20, 1}, new double[] {0, 0, 0}, new double[3],
                new Rect(-1, -1, 2, 1));
            assertEquals(3, cells.size());
        }

        @Test
        void weightedDiagramIsInvariantUnderSmallScaling() {
            assertWeightedSquare(0, 0, 1e-7, 0);
        }

        @Test
        void weightedDiagramIsInvariantUnderTinyScaling() {
            assertWeightedSquare(0, 0, 1e-12, 0);
            assertWeightedSquare(0, 0, 1e-15, 0);
        }

        @Test
        void weightedDiagramIsInvariantUnderLargeScaling() {
            assertWeightedSquare(0, 0, 1e6, 0);
        }

        @Test
        void addingCommonPositiveWeightDoesNotChangeDiagram() {
            assertWeightedSquare(0, 0, 1, 1e15);
        }

        @Test
        void addingCommonNegativeWeightDoesNotChangeDiagram() {
            assertWeightedSquare(0, 0, 1, -1e15);
        }

        @Test
        void nearlyCocircularSitesStillProduceValidPartition() {
            for (double delta : new double[] {
                1e-5, -1e-5,
                1e-9, -1e-9,
                1e-13, -1e-13
            }) {
                Map<Integer, List<Pt>> cells = diagram(
                    BOX,
                    site(0, 0),
                    site(2, 0),
                    site(2, 2 + delta),
                    site(0, 2),
                    site(1, 1, -10)
                );

                assertEquals(
                    Set.of(0, 1, 2, 3),
                    cells.keySet(),
                    "Unexpected active sites for delta=" + delta
                );
            }
        }

        @Test
        void nearlyCoincidentSitesRemainDistinct() {
            Rect clip = new Rect(-1, -1, 1, 1);

            Map<Integer, List<Pt>> cells = diagram(
                clip,
                site(-1e-6, 0),
                site( 1e-6, 0),
                site(0, 0.8),
                site(0, -0.8),
                site(0.7, 0.4)
            );

            assertEquals(5, cells.size());
        }
    }

    // ================================================================
    // Randomized and API consistency tests
    // ================================================================

    @Nested
    class GeneralConfigurations {

        @Test
        void randomUnweightedSitesAllHaveCells() {
            for (int seed = 0; seed < 20; seed++) {
                Site[] sites = randomSites(50, seed, false);

                Map<Integer, List<Pt>> cells = diagram(UNIT, sites);

                assertEquals(
                    sites.length,
                    cells.size(),
                    "Missing unweighted cell for seed=" + seed
                );
            }
        }

        @Test
        void randomWeightedSitesProduceValidPartitions() {
            for (int seed = 0; seed < 30; seed++) {
                Site[] sites = randomSites(50, seed, true);

                Map<Integer, List<Pt>> cells = diagram(UNIT, sites);

                assertFalse(
                    cells.isEmpty(),
                    "No cells for seed=" + seed
                );
            }
        }

        @Test
        void largerRandomDiagramProducesValidPartition() {
            Site[] sites = randomSites(300, 123456789L, false);

            Map<Integer, List<Pt>> cells = diagram(UNIT, sites);

            assertEquals(sites.length, cells.size());
        }

        @Test
        void inputPermutationDoesNotChangeGeometry() {
            Site[] original = randomSites(30, 42, true);

            Map<Integer, List<Pt>> expected = diagram(UNIT, original);

            Site[] reversed = new Site[original.length];

            for (int i = 0; i < original.length; i++) {
                reversed[i] = original[original.length - 1 - i];
            }

            Map<Integer, List<Pt>> actual = diagram(UNIT, reversed);

            assertEquals(expected.size(), actual.size());

            for (Map.Entry<Integer, List<Pt>> entry : expected.entrySet()) {
                int reversedIndex = original.length - 1 - entry.getKey();

                assertSamePolygon(
                    entry.getValue(),
                    requireCell(actual, reversedIndex),
                    REL_EPS
                );
            }
        }

        @Test
        void arrayAndListOverloadsProduceEquivalentResults() {
            Site[] sites = randomSites(30, 1234, true);

            double[] x = new double[sites.length];
            double[] y = new double[sites.length];
            double[] w = new double[sites.length];

            for (int i = 0; i < sites.length; i++) {
                x[i] = sites[i].x();
                y[i] = sites[i].y();
                w[i] = sites[i].w();
            }

            Map<Integer, List<Pt>> fromList = diagram(UNIT, sites);

            Map<Integer, List<Pt>> fromArrays = validateDiagram(
                UNIT,
                sites,
                PowerDiagram2D.computeCells(x, y, w, UNIT)
            );

            assertEquals(fromList.keySet(), fromArrays.keySet());

            for (int index : fromList.keySet()) {
                assertSamePolygon(
                    fromList.get(index),
                    fromArrays.get(index),
                    REL_EPS
                );
            }
        }
    }

    // ================================================================
    // Diagram construction and independent geometric validation
    // ================================================================

    private static Map<Integer, List<Pt>> diagram(
            Rect clip, Site... sites) {

        List<Cell> cells = PowerDiagram2D.computeCells(
            Arrays.asList(sites), clip
        );

        return validateDiagram(clip, sites, cells);
    }

    /**
     * Validates the result using the mathematical definition of
     * a power diagram, independently of the hull construction.
     *
     * For distinct power functions:
     *
     * 1. Every polygon must be convex and CCW.
     * 2. Every vertex must lie inside the clipping rectangle.
     * 3. Every vertex must satisfy every power inequality.
     * 4. The total area must equal the rectangle area.
     *
     * Power inequalities are affine in the query point, so testing
     * all polygon vertices is sufficient for a convex polygon.
     */
    private static Map<Integer, List<Pt>> validateDiagram(
            Rect clip,
            Site[] sites,
            List<Cell> cells) {

        assertNotNull(cells);

        Map<Integer, List<Pt>> result = new HashMap<>();

        double width = clip.xmax() - clip.xmin();
        double height = clip.ymax() - clip.ymin();
        double scale = Math.max(width, height);

        double eps = coordinateTolerance(clip);
        double totalArea = 0;

        for (Cell cell : cells) {
            assertNotNull(cell);

            int index = cell.siteIndex();

            assertTrue(
                index >= 0 && index < sites.length,
                "Invalid site index: " + index
            );

            List<Pt> polygon = cell.polygon();

            assertNotNull(polygon);

            assertNull(
                result.put(index, polygon),
                "Duplicate cell for site " + index
            );

            assertTrue(
                polygon.size() >= 3,
                "Site " + index + " has fewer than three vertices"
            );

            assertEquals(
                polygon.size(),
                new HashSet<>(polygon).size(),
                "Site " + index + " contains duplicate vertices"
            );

            double area = signedArea(polygon);

            assertTrue(
                Double.isFinite(area) && area > 0,
                "Site " + index + " has non-positive signed area: " + area
            );

            assertConvexCCW(polygon, index, eps * scale);

            for (Pt p : polygon) {
                assertFinite(p, index);
                assertInsideClip(p, clip, index, eps);
                assertPowerOwnership(p, sites, index, eps);
            }

            totalArea += area;
        }

        if (sites.length > 0) {
            assertFalse(cells.isEmpty(), "No cells returned");

            assertEquals(
                width * height,
                totalArea,
                8 * eps * scale,
                "Cells do not cover the clipping rectangle exactly"
            );
        }

        return result;
    }

    private static void assertFinite(Pt p, int index) {
        assertTrue(
            Double.isFinite(p.x()) && Double.isFinite(p.y()),
            () -> "Non-finite vertex for site " + index + ": " + p
        );
    }

    private static void assertInsideClip(
            Pt p, Rect clip, int index, double eps) {

        assertTrue(
            p.x() >= clip.xmin() - eps &&
            p.x() <= clip.xmax() + eps &&
            p.y() >= clip.ymin() - eps &&
            p.y() <= clip.ymax() + eps,
            () -> "Site " + index + " has vertex outside clip: " + p
        );
    }

    private static void assertConvexCCW(
            List<Pt> polygon, int index, double eps) {

        for (int i = 0; i < polygon.size(); i++) {
            Pt a = polygon.get(i);
            Pt b = polygon.get((i + 1) % polygon.size());

            // For a convex CCW polygon, all vertices must lie
            // on or to the left of every directed boundary edge.
            for (Pt p : polygon) {
                assertTrue(
                    cross(a, b, p) >= -eps,
                    () -> "Non-convex or clockwise polygon for site "
                        + index + ": " + polygon
                );
            }
        }
    }

    /**
     * Independent ownership oracle.
     *
     * Checks:
     *
     * |p - si|² - wi <= |p - sj|² - wj
     *
     * for every other site j, not merely the neighbors discovered
     * by QuickHull.
     *
     * Uses local coordinate differences instead of x² + y²
     * lifting to reduce cancellation at large coordinate offsets.
     */
    private static void assertPowerOwnership(
            Pt p, Site[] sites, int index, double eps) {

        Site owner = sites[index];

        double ownerDistance = distanceSquared(p, owner);

        for (int j = 0; j < sites.length; j++) {
            if (j == index) {
                continue;
            }

            Site other = sites[j];

            double otherDistance = distanceSquared(p, other);

            double weightDifference = owner.w() - other.w();

            double violation =
                (ownerDistance - otherDistance) - weightDifference;

            double separation = Math.hypot(
                owner.x() - other.x(),
                owner.y() - other.y()
            );

            double magnitude = Math.max(
                Math.max(ownerDistance, otherDistance),
                Math.abs(weightDifference)
            );

            double tolerance =
                2 * separation * eps +
                32 * Math.ulp(magnitude);

            int competitor = j;

            assertTrue(
                violation <= tolerance,
                () -> "Site " + index
                    + " incorrectly owns vertex " + p
                    + "; competitor=" + competitor
                    + ", violation=" + violation
                    + ", tolerance=" + tolerance
            );
        }
    }

    // ================================================================
    // Expected geometry assertions
    // ================================================================

    private static void assertRectangle(
            Map<Integer, List<Pt>> cells,
            int index,
            double xmin,
            double ymin,
            double xmax,
            double ymax) {

        assertPolygon(cells, index,
            pt(xmin, ymin),
            pt(xmax, ymin),
            pt(xmax, ymax),
            pt(xmin, ymax)
        );
    }

    private static void assertPolygon(
            Map<Integer, List<Pt>> cells,
            int index,
            Pt... expected) {

        List<Pt> actual = requireCell(cells, index);

        double magnitude = 0;
        double diameter = 0;

        for (Pt p : expected) {
            magnitude = Math.max(
                magnitude,
                Math.max(Math.abs(p.x()), Math.abs(p.y()))
            );

            diameter = Math.max(
                diameter,
                Math.hypot(
                    p.x() - expected[0].x(),
                    p.y() - expected[0].y()
                )
            );
        }

        double eps = REL_EPS * diameter + 8 * Math.ulp(magnitude);

        assertSamePolygon(Arrays.asList(expected), actual, eps);
    }

    /**
     * Compares polygons up to a cyclic rotation.
     *
     * Unlike unordered point matching, this also checks vertex order.
     * Reversed winding is deliberately not accepted.
     */
    private static void assertSamePolygon(
            List<Pt> expected,
            List<Pt> actual,
            double eps) {

        assertEquals(
            expected.size(),
            actual.size(),
            () -> "Unexpected vertex count. Expected "
                + expected + ", actual " + actual
        );

        int n = expected.size();

        for (int offset = 0; offset < n; offset++) {
            boolean matches = true;

            for (int i = 0; i < n; i++) {
                Pt a = expected.get(i);
                Pt b = actual.get((i + offset) % n);

                if (!closeEnough(a, b, eps)) {
                    matches = false;
                    break;
                }
            }

            if (matches) {
                return;
            }
        }

        throw new AssertionError(
            "Polygons differ.\nExpected: " + expected
                + "\nActual:   " + actual
                + "\nTolerance: " + eps
        );
    }

    private static List<Pt> requireCell(
            Map<Integer, List<Pt>> cells, int index) {

        List<Pt> polygon = cells.get(index);

        assertNotNull(
            polygon,
            "Missing cell for site " + index
        );

        return polygon;
    }

    // ================================================================
    // Grid helpers
    // ================================================================

    private static void assertGrid(
            int columns, int rows, double spacing) {

        assertGrid(columns, rows, spacing, 0, 0);
    }

    private static void assertGrid(
            int columns,
            int rows,
            double spacing,
            double originX,
            double originY) {

        int n = columns * rows;

        Site[] sites = new Site[n];

        for (int i = 0; i < n; i++) {
            sites[i] = site(
                originX + spacing * (i % columns),
                originY + spacing * (i / columns)
            );
        }

        double half = spacing * 0.5;

        Rect clip = new Rect(
            originX - half,
            originY - half,
            originX + (columns - 0.5) * spacing,
            originY + (rows - 0.5) * spacing
        );

        Map<Integer, List<Pt>> cells = diagram(clip, sites);

        assertEquals(n, cells.size(), "Missing grid cells");

        double eps = coordinateTolerance(clip);

        for (int i = 0; i < n; i++) {
            List<Pt> polygon = requireCell(cells, i);

            Site site = sites[i];

            assertEquals(
                spacing * spacing,
                signedArea(polygon),
                8 * eps * spacing,
                "Incorrect area for grid site " + i
            );

            // Allow additional collinear vertices caused by
            // floating-point triangulation of cocircular sites.
            for (Pt p : polygon) {
                assertTrue(
                    Math.abs(p.x() - site.x()) <= half + eps &&
                    Math.abs(p.y() - site.y()) <= half + eps,
                    "Grid site " + i
                        + " has vertex outside its square: " + p
                );
            }
        }
    }

    // ================================================================
    // Invariance helpers
    // ================================================================

    private static Site[] weightedSquare(
            double ox,
            double oy,
            double scale,
            double weightOffset) {

        // Under uniform coordinate scaling by s, the weights
        // must scale by s² to preserve the diagram.
        return new Site[] {
            site(ox, oy, weightOffset + 2 * scale * scale),
            site(ox + 2 * scale, oy, weightOffset),
            site(ox + 2 * scale, oy + 2 * scale, weightOffset),
            site(ox, oy + 2 * scale, weightOffset)
        };
    }

    private static void assertWeightedSquare(
            double ox,
            double oy,
            double scale,
            double weightOffset) {

        Rect clip = new Rect(
            ox,
            oy,
            ox + 2 * scale,
            oy + 2 * scale
        );

        Map<Integer, List<Pt>> cells = diagram(
            clip,
            weightedSquare(ox, oy, scale, weightOffset)
        );

        assertEquals(Set.of(0, 1, 2, 3), cells.keySet());

        assertPolygon(cells, 0,
            pt(ox, oy),
            pt(ox + 1.5 * scale, oy),
            pt(ox + 1.5 * scale, oy + scale),
            pt(ox + scale, oy + 1.5 * scale),
            pt(ox, oy + 1.5 * scale)
        );

        assertEquals(
            2.125 * scale * scale,
            signedArea(cells.get(0)),
            8 * coordinateTolerance(clip) * scale
        );
    }

    // ================================================================
    // Geometry utilities
    // ================================================================

    /**
     * Signed shoelace area calculated relative to the first vertex.
     *
     * Translation avoids catastrophic cancellation for polygons
     * with small dimensions but large absolute coordinates.
     */
    private static double signedArea(List<Pt> polygon) {
        Pt origin = polygon.get(0);

        double twiceArea = 0;

        for (int i = 1; i + 1 < polygon.size(); i++) {
            twiceArea += cross(
                origin,
                polygon.get(i),
                polygon.get(i + 1)
            );
        }

        return 0.5 * twiceArea;
    }

    private static double cross(Pt a, Pt b, Pt c) {
        double abx = b.x() - a.x();
        double aby = b.y() - a.y();

        double acx = c.x() - a.x();
        double acy = c.y() - a.y();

        return abx * acy - aby * acx;
    }

    private static double distanceSquared(Pt p, Site site) {
        double dx = p.x() - site.x();
        double dy = p.y() - site.y();

        return dx * dx + dy * dy;
    }

    private static boolean closeEnough(Pt a, Pt b, double eps) {
        return Math.abs(a.x() - b.x()) <= eps &&
               Math.abs(a.y() - b.y()) <= eps;
    }

    private static double coordinateTolerance(Rect clip) {
        double scale = Math.max(
            clip.xmax() - clip.xmin(),
            clip.ymax() - clip.ymin()
        );

        double magnitude = Math.max(
            Math.max(Math.abs(clip.xmin()), Math.abs(clip.xmax())),
            Math.max(Math.abs(clip.ymin()), Math.abs(clip.ymax()))
        );

        return REL_EPS * scale + 8 * Math.ulp(magnitude);
    }

    private static Site[] randomSites(
            int count, long seed, boolean weighted) {

        Random random = new Random(seed);

        Site[] sites = new Site[count];

        for (int i = 0; i < count; i++) {
            double x = random.nextDouble();
            double y = random.nextDouble();

            double w = weighted
                ? (random.nextDouble() - 0.5) * 0.15
                : 0;

            sites[i] = site(x, y, w);
        }

        return sites;
    }

    private static Site site(double x, double y) {
        return new Site(x, y, 0);
    }

    private static Site site(double x, double y, double weight) {
        return new Site(x, y, weight);
    }

    private static Pt pt(double x, double y) {
        return new Pt(x, y);
    }
}
"""Verify hand-derived expectations without importing production code."""

from collections import Counter
from itertools import combinations, product
from math import atan2, cos, degrees, dist, hypot, pi, radians, sin, sqrt
from unittest import TestCase

from tests.scientific_reference import fixtures as f


def mean(values):
    samples = tuple(values)
    return sum(samples) / len(samples)


class ScientificOracles(TestCase):
    def test_whole_leaflet_apl_360(self):
        for cell, counts, expected in zip(
            (f.ORTHORHOMBIC_CELL_A, f.SKEW_CELL_A, f.SKEW_CELL_A),
            f.APL_COUNTS, ((80, 100), (120, None), (None, 80)),
        ):
            (ax, ay, _), (bx, by, _), _ = cell
            projected_area = abs(ax * by - ay * bx)
            self.assertEqual(tuple(projected_area / n if n else None for n in counts),
                             expected)

    def test_replica_window_and_direct_block_contrast_356(self):
        low = max(rows[0][0] for rows in f.APL_REPLICAS.values())
        high = min(rows[-1][0] for rows in f.APL_REPLICAS.values())
        self.assertEqual((low, high), (0.5, 4.5))
        times = {}
        ratios = {}
        for replica, rows in f.APL_REPLICAS.items():
            retained = [(t, a, n) for t, a, n in rows if low <= t <= high]
            times[replica] = tuple(t for t, _, _ in retained)
            ratios[replica] = tuple(a / n if n else None for _, a, n in retained)
        self.assertEqual(times, {("A", 1): (1, 2, 3, 4), ("A", 2): (0.5, 2.5, 4.5),
                                 ("B", 1): (0.5, 1.5, 2.5, 3.5, 4.5)})
        points = {key: mean(v for v in values if v is not None)
                  for key, values in ratios.items()}
        self.assertEqual(points, {("A", 1): 60, ("A", 2): 90, ("B", 1): 100})
        point = points["B", 1] - mean((points["A", 1], points["A", 2]))
        self.assertEqual(point, 25)
        self.assertNotEqual(point, 100 - mean((40, 40, 80, 80, 60, 120)))

        def draw_mean(values, blocks):
            self.assertEqual(sum(map(len, blocks)), len(values))
            for block in blocks:
                self.assertEqual(block, tuple(range(block[0], block[0] + len(block))))
            sampled = [values[i] for block in blocks for i in block]
            return mean(value for value in sampled if value is not None)

        direct = []
        for occurrences, b_blocks in f.APL_DRAWS:
            a = mean(draw_mean(ratios["A", replica], blocks)
                     for replica, blocks in occurrences)
            b = draw_mean(ratios["B", 1], b_blocks)
            direct.append(b - a)
        self.assertEqual(direct, [48, 12, 10, 33])
        # Four sorted draws put the percentile ranks at 0.075 and 2.925.
        def four_draw_bounds(draws):
            first, second, third, fourth = sorted(draws)
            return (0.925 * first + 0.075 * second, 0.075 * third + 0.925 * fourth)

        bounds = four_draw_bounds(direct)
        reverse = four_draw_bounds(-value for value in direct)
        self.assertAlmostEqual(bounds[0], 10.15)
        self.assertAlmostEqual(bounds[1], 46.875)
        self.assertEqual((-point, *reverse), (-25, -bounds[1], -bounds[0]))

    def test_periodic_complete_nearest_and_vectors_352(self):
        # Explicit nearest-image enumeration is sufficient for this cell and
        # these wrapped coordinates.
        nearest = [
            min(dist(site, tuple(x + n * length for x, n, length in
                                 zip(partner, image, f.DISTANCE_BOX_A)))
                for site in target for partner in f.DISTANCE_PARTNERS_A
                for image in product((-1, 0, 1), repeat=3))
            if target else None
            for target in f.DISTANCE_TARGETS_A
        ]
        self.assertAlmostEqual(nearest[0], 0.5)
        self.assertEqual(nearest[1:], [5, None])
        self.assertGreater(nearest[1], f.INITIAL_SEARCH_RADIUS_A)
        # Minimum-image displacement from (9,0,0) to (1,3,4), z axis.
        start, end = f.GEOMETRY_ENDPOINTS_A
        dx, dy, dz = (min((b - a + n * length for n in (-1, 0, 1)), key=abs)
                      for a, b, length in zip(start, end, f.DISTANCE_BOX_A))
        self.assertAlmostEqual(hypot(dx, dy, dz), sqrt(29))
        self.assertEqual(dz, 4)
        self.assertAlmostEqual(hypot(dx, dy), sqrt(13))
        # u=(1,0,0), v=(0,1,0). Their cross product points along +z.
        for separation_z, expected in ((4, 90), (-4, -90), (0, None)):
            angle = degrees(atan2(1, 0))
            actual = angle * (separation_z / abs(separation_z)) if separation_z else None
            self.assertEqual(actual, expected)
        angles = (-179, 179)
        self.assertAlmostEqual(abs(degrees(atan2(sum(sin(radians(a)) for a in angles),
                                                  sum(cos(radians(a)) for a in angles)))), 180)
        self.assertEqual(tuple((delta + 180) % 360 - 180 for delta in (-358, 358)), (2, -2))

    def test_sasa_and_matched_burial_361(self):
        radius = f.SASA_RADIUS_A + f.SASA_PROBE_A
        isolated = 4 * pi * radius ** 2 / 100
        environment = []
        for x in f.SASA_OCCLUDER_X_A:
            d = min(abs(x - f.SASA_TARGET_X_A + n * f.SASA_BOX_A)
                    for n in (-1, 0, 1))
            cap_height = max(0, radius - d / 2)
            environment.append(isolated - 2 * pi * radius * cap_height / 100)
        self.assertAlmostEqual(isolated, 0.3844 * pi)
        self.assertAlmostEqual(environment[0], isolated)
        self.assertAlmostEqual(environment[1], 0.2883 * pi)
        isolated_rows = dict.fromkeys(f.SASA_SAMPLES, isolated)
        environment_rows = dict(reversed(tuple(zip(f.SASA_SAMPLES, environment))))
        self.assertEqual(isolated_rows.keys(), environment_rows.keys())
        burial = [isolated_rows[key] - environment_rows[key] for key in f.SASA_SAMPLES]
        self.assertAlmostEqual(burial[0], 0)
        self.assertAlmostEqual(burial[1], 0.0961 * pi)
        self.assertAlmostEqual(mean(burial), 0.04805 * pi)
        for incompatible_sample in (f.SASA_SHIFTED_SAMPLE, f.SASA_WRONG_TARGET_SAMPLE):
            self.assertNotEqual(isolated_rows.keys(),
                                {f.SASA_SAMPLES[0], incompatible_sample})
        self.assertNotEqual(f.SASA_PROBE_A, f.SASA_CHANGED_PROBE_A)

        molecule_areas = [sum(sum(areas) for areas in residues.values())
                          for residues in f.LIPID_ATOM_AREAS_A2.values()]
        self.assertEqual(molecule_areas, [60, 20])
        self.assertAlmostEqual(mean(molecule_areas) / 100, 0.4)
        self.assertEqual(set(f.SUGAR_EXPECTED_SITES) - f.SUGAR_OBSERVED_AREAS_A2.keys(),
                         {"O5"})

    def test_alignment_gyration_and_dssp_362(self):
        for topology in f.RMSD_REPLICAS:
            mobile = dict(topology)
            # Apply the known inverse rigid transform, with no fitter.
            fitted = {site: (y + 3, 5 - x, z - 4)
                      for site, (x, y, z) in mobile.items()}
            for site in f.FIT_SITES:
                self.assertEqual(fitted[site], f.REFERENCE_A[site])
            self.assertAlmostEqual(sqrt(mean(dist(fitted[site], f.REFERENCE_A[site]) ** 2
                                                  for site in f.RMSD_SITES)), sqrt(2))

        # Reconstruct the bonded sites in the image of the first site.
        first, second, third = f.GYRATION_POINTS_A
        points = (first, (second[0] + 10, *second[1:]), third)
        # Trace from pair distances, independent of the center-of-mass formula.
        for masses, expected_trace in ((f.GYRATION_MASSES, 1.5), ((1, 1, 1), 16 / 9)):
            pairs = combinations(zip(points, masses), 2)
            trace = sum(m * n * dist(a, b) ** 2 for (a, m), (b, n) in pairs) / sum(masses) ** 2
            self.assertAlmostEqual(sqrt(trace), sqrt(expected_trace))
        # Independently check the weighted tensor by weighted, centered products.
        total_mass = sum(f.GYRATION_MASSES)
        center = [sum(m * x for m, x in zip(f.GYRATION_MASSES, axis)) / total_mass
                  for axis in zip(*points)]
        self.assertEqual(center, [9.5, 0.5, 0])
        tensor = [[sum(m * (p[i] - center[i]) * (p[j] - center[j])
                       for m, p in zip(f.GYRATION_MASSES, points)) / total_mass
                   for j in range(3)] for i in range(3)]
        self.assertEqual(tensor, [[0.75, -0.25, 0], [-0.25, 0.75, 0], [0, 0, 0]])
        # The xy eigenvectors (1,1) and (1,-1) have eigenvalues .5 and 1.
        self.assertAlmostEqual(1 - 3 * (1 * 0.5) / 1.5 ** 2, 1 / 3)

        for residue, codes in f.DSSP_ASSIGNMENTS.items():
            states = Counter(code for code in codes if code is not None)
            expected = ({"H": 1, "G": 1, "T": 1} if residue[0] == "A"
                        else {"E": 1, "B": 1, "S": 1, "C": 1})
            self.assertEqual(states, expected)
            self.assertEqual(sum(states[s] for s in f.DSSP_HELIX) / states.total(),
                             2 / 3 if residue[0] == "A" else 0)

    def test_nonlinear_rmsf_per_draw_363(self):
        verified = []
        for draw in f.RMSF_DRAWS:
            by_residue = {}
            for (*residue, _site), x in f.RMSF_POSITIONS_A.items():
                positions = [x[i] for i in draw if x[i] is not None]
                # Population variance from pairwise squared distances.
                variance = sum((a - b) ** 2 for a, b in combinations(positions, 2))
                rmsf = sqrt(variance / len(positions) ** 2)
                by_residue.setdefault(tuple(residue), []).append(rmsf)
            verified.append([mean(sites) for sites in by_residue.values()])
        expected_a = ((1 + 4 * sqrt(2) / 3) / 2, 0, sqrt(3) / 4)
        for (a, b), expected in zip(verified, expected_a):
            self.assertAlmostEqual(a, expected)
            self.assertEqual(b, 0)

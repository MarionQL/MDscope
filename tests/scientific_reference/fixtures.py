"""Synthetic inputs in physical units, with no dependency on MDscope types."""

# #360. Leaflet membership is declared relative to a midplane at z=20 Å.
# Each pair (upper, lower) is a count of distinct eligible lipid molecules.
# Zero is a resolved empty cohort. None denotes unavailable anchor evidence.
ORTHORHOMBIC_CELL_A = ((100, 0, 0), (0, 80, 0), (0, 0, 40))
SKEW_CELL_A = ((100, 0, 0), (60, 60, 0), (0, 0, 40))
APL_COUNTS = ((100, 80), (50, 0), (None, 75))

# #356. Rows are (time ps, projected area Å², eligible count).
# The same replica label in different systems carries no pairing receipt.
APL_REPLICAS = {
    ("A", 1): ((0, 9000, 100), (1, 4000, 100), (2, 6000, 150),
               (3, 8000, 100), (4, 4000, 50), (5, 9000, 100)),
    ("A", 2): ((0.5, 6000, 100), (2.5, 6000, 0), (4.5, 6000, 50)),
    ("B", 1): ((0.5, 8000, 100), (1.5, 5000, 50), (2.5, 6000, 60),
               (3.5, 6000, 50), (4.5, 8000, 80)),
}
# Each occurrence lists its replica and contiguous blocks of local indices
# AFTER windowing. The final block is shortened where required.
APL_DRAWS = (
    (((1, ((0, 1), (0, 1))), (1, ((0, 1), (0, 1)))),
     ((0, 1), (0, 1), (0,))),
    (((1, ((2, 3), (2, 3))), (2, ((1, 2), (2,)))),
     ((2, 3), (2, 3), (3,))),
    (((2, ((0, 1), (0,))), (2, ((1, 2), (2,)))),
     ((1, 2), (1, 2), (4,))),
    (((1, ((0, 1), (2, 3))), (2, ((0, 1), (2,)))),
     ((3, 4), (3, 4), (4,))),
)

GEOMETRY_ENDPOINTS_A = ((9, 0, 0), (1, 3, 4))

# #352. Three targets, with site lists. Partners are ordered so that the
# wrapped nearest site is last. None denotes a missing target, not an origin.
DISTANCE_BOX_A = (10, 10, 10)
DISTANCE_TARGETS_A = (((9.7, 5, 5), (8, 9, 5)), ((0.2, 0, 5),), None)
DISTANCE_PARTNERS_A = ((4.2, 5, 5), (0.2, 5, 5))
INITIAL_SEARCH_RADIUS_A = 1

# #361. Carbon radii and probe in Å. The occluder moves from disjoint to
# a periodic image exactly one inflated radius from the target.
SASA_BOX_A = 20
SASA_RADIUS_A = 1.7
SASA_PROBE_A = 1.4
SASA_TARGET_X_A = 1
SASA_OCCLUDER_X_A = (11, 17.9)
SASA_TARGET = ("A", 8)
# (sample ordinal, physical time in ps, target residue). Environment rows
# are supplied in reverse order. The final alternatives each differ in
# one scientific key or setting relative to the compatible parents.
SASA_SAMPLES = ((3, 10, SASA_TARGET), (8, 20, SASA_TARGET))
SASA_SHIFTED_SAMPLE = (8, 21, SASA_TARGET)
SASA_WRONG_TARGET_SAMPLE = (8, 20, ("B", 8))
SASA_CHANGED_PROBE_A = 1.5
# Areas of selected atoms in Å², keyed by bonded molecule then residue.
LIPID_ATOM_AREAS_A2 = {"lipid-1": {7: (20, 30), 8: (10,)},
                      "lipid-2": {9: (20,)}}
SUGAR_EXPECTED_SITES = ("C1", "O5")
SUGAR_OBSERVED_AREAS_A2 = {"C1": 20}

# #362. Topology atom IDs are replica-local and differently ordered.
# (chain, residue label, site) supplies the declared cross-replica mapping.
FIT_SITES = (("A", 7, "N"), ("A", 7, "CA"), ("A", 7, "C"))
RMSD_SITES = (("A", 8, "CA"), ("B", 8, "CA"))
REFERENCE_A = dict(zip(FIT_SITES + RMSD_SITES,
                       ((0, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 2))))
# Same +90° z rotation and translation in both replicas, with measurement
# displacements 0 and +2 Å in z. The extra site is outside both selections.
RMSD_REPLICAS = (
    ((FIT_SITES[0], (5, -3, 4)), (FIT_SITES[1], (5, -1, 4)),
     (FIT_SITES[2], (4, -3, 4)), (RMSD_SITES[0], (5, -3, 5)),
     (RMSD_SITES[1], (5, -3, 8))),
    ((RMSD_SITES[1], (5, -3, 8)), (("B", 9, "O"), (3, 0, 0)),
     (FIT_SITES[2], (4, -3, 4)), (RMSD_SITES[0], (5, -3, 5)),
     (FIT_SITES[0], (5, -3, 4)), (FIT_SITES[1], (5, -1, 4))),
)
GYRATION_POINTS_A = ((9, 0, 0), (1, 0, 0), (9, 2, 0))
GYRATION_MASSES = (2, 1, 1)
DSSP_ASSIGNMENTS = {("A", 8): ("H", "G", "T", None),
                    ("B", 8): ("E", "B", "S", "C")}
DSSP_HELIX = frozenset(("H", "G", "I"))

# #363. Aligned x positions in Å (y=z=0), keyed by chain/residue/site.
# Site O5 loses an observation while chain B's site stays stationary.
RMSF_POSITIONS_A = {("A", 8, "C1"): (0, 2, 0, 2),
                    ("A", 8, "O5"): (0, 0, 4, None),
                    ("B", 8, "CA"): (7, 7, 7, 7)}
RMSF_DRAWS = ((0, 1, 2, 3), (0, 0, 0, 0), (0, 1, 1, 3))

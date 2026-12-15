import unittest
import glob
import numpy as np

import stcrpy
from stcrpy.tcr_processing import TCRParser
from stcrpy.tcr_geometry import TCRDock, TCRCoM, TCRGeom


class TestTCRGeometry(unittest.TestCase):
    def test_TCRDock_init(self):
        tcr = stcrpy.fetch_TCRs("5hyj")
        [TCRDock.TCRDock(x) for x in tcr]

    def test_calculate_docking_angle_5hyj(self):
        tcr = stcrpy.fetch_TCRs("5hyj")

        tcr_docks = [TCRDock.TCRDock(x) for x in tcr]
        assert all(
            [
                x.calculate_docking_angle() < 50.0
                and x.calculate_docking_angle() > 40.0
                for x in tcr_docks
            ]
        )

    # def test_calculate_docking_angle_7l1d(self):
    #     parser = TCRParser.TCRParser()
    #     pdb_file = "./test_files/7l1d.pdb"
    #     tcr = parser.get_tcr_structure("test", pdb_file)
    #     tcr = stcrpy.fetch_TCRs("7l1d")

    #     tcr_docks = [TCRDock.TCRDock(x) for x in tcr.get_TCRs()]
    #     assert all(
    #         [
    #             x.calculate_docking_angle() < 50.0
    #             and x.calculate_docking_angle() > 40.0
    #             for x in tcr_docks
    #         ]
    #     )

    # def test_calculate_docking_angle_7rrg(self):
    #     # parser = TCRParser.TCRParser()
    #     # pdb_file = "./test_files/7rrg.pdb"
    #     # tcr = parser.get_tcr_structure("test", pdb_file)
    #     tcr = stcrpy.fetch_TCRs("7rrg")

    #     tcr_docks = [TCRDock.TCRDock(x) for x in tcr]
    #     angles = [x.calculate_docking_angle() for x in tcr_docks]
    #     print(angles)
    #     assert all(
    #         [
    #             x.calculate_docking_angle() < 80.0
    #             and x.calculate_docking_angle() > 70.0
    #             for x in tcr_docks
    #         ]
    #     )

    def test_calculate_docking_angle_of_docks(self):
        parser = TCRParser.TCRParser()
        dock_pdb_files = glob.glob(
            "./test_files/TCRHaddock_test_files/predictions/renumbered_complex*.pdb"
        )
        dock_pdb_files.sort()
        for pdb_file in dock_pdb_files:
            tcr = parser.get_tcr_structure("test", pdb_file)
            [TCRDock.TCRDock(x) for x in tcr.get_TCRs()]

    # def test_docking_angle_reverse_docks(self):
    #     parser = TCRParser.TCRParser()
    #     reverse_dock_108 = "./test_files/aligned_complex_108.pdb"
    #     dock_63 = "./test_files/aligned_complex_63.pdb"
    #     dock_pdb_files = [dock_63, reverse_dock_108]
    #     docking_angles = []
    #     for pdb_file in dock_pdb_files:
    #         tcr = parser.get_tcr_structure("test", pdb_file)

    #         tcr_docks = [TCRDock.TCRDock(x) for x in tcr.get_TCRs()]
    #         docking_angles.append(tcr_docks[0].calculate_docking_angle())

    #     print(docking_angles)

    # def test_MH1_TCRCoM(self):
    #     parser = TCRParser.TCRParser()
    #     pdb_file = "./test_files/4nhu.pdb"
    #     tcr_structure = parser.get_tcr_structure("test", pdb_file)
    #     tcr_com = TCRCoM.MHCI_TCRCoM()
    #     # TEST DEPRECATED
    #     # for tcr in tcr_structure.get_TCRs():
    #     #     r, theta, phi = tcr_com.calculate_geometry(
    #     #         tcr,
    #     #         save_aligned_as=f"./test_files/out/aligned_test_{tcr.id}.pdb",
    #     #     )
    #     #     print(r, theta, phi)
    #     # pdb_file = "./stcrpy/stcrpy/tcr_geometry/reference_data/dock_reference_1_imgt_numbered.pdb"
    #     # tcr_structure = parser.get_tcr_structure("test", pdb_file)
    #     # tcr_com = TCRCoM.MHCI_TCRCoM()
    #     # for tcr in tcr_structure.get_TCRs():
    #     #     r, theta, phi = tcr_com.calculate_geometry(
    #     #         tcr,
    #     #         save_aligned_as=f"./test_files/out/aligned_test_dock_ref_mhcI_{tcr.id}.pdb",
    #     #     )
    #     #     print(r, theta, phi)

    # def test_MH2_TCRCoM(self):
    #     parser = TCRParser.TCRParser()
    #     pdb_file = "./test_files/6r0e.cif"
    #     tcr_structure = parser.get_tcr_structure("test", pdb_file)
    #     tcr_com = TCRCoM.MHCII_TCRCoM()
    #     # TEST DEPRECATED
    #     # for tcr in tcr_structure.get_TCRs():
    #     #     r, theta, phi = tcr_com.calculate_geometry(
    #     #         tcr,
    #     #         save_aligned_as=f"./test_files/out/aligned_test_{tcr.id}.pdb",
    #     #     )

    #     # pdb_file = (
    #     #     "./stcrpy/stcrpy/tcr_geometry/include/dock_reference_2_imgt_numbered.pdb"
    #     # )
    #     # tcr_structure = parser.get_tcr_structure("test", pdb_file)
    #     # tcr_com = TCRCoM.MHCII_TCRCoM()
    #     # for tcr in tcr_structure.get_TCRs():
    #     #     r, theta, phi = tcr_com.calculate_geometry(
    #     #         tcr,
    #     #         save_aligned_as=f"./test_files/out/aligned_test_dock_ref_mhcII_{tcr.id}.pdb",
    #     #     )
    #     #     print(r, theta, phi)

    def testTCRGeom(self):
        parser = TCRParser.TCRParser()
        pdb_files = glob.glob("./test_files/TCRCoM_test_files/*.cif")
        # 'TCRpy/test/test_files/TCRCoM_test_files/7sg0.cif')
        for file in pdb_files:
            file_id = file.split("/")[-1].split(".")[0]
            print(file_id)
            tcr = parser.get_tcr_structure(file_id, file)
            for x in tcr.get_TCRs():
                try:
                    x.geometry = TCRGeom.TCRGeom(
                        x,
                        save_aligned_as=f"./test_files/out/{file_id}_aligned.pdb",
                    )
                    print(x.geometry)
                except Exception as e:
                    print(e)

    # def test_TCR_geom_methods(self):
    #     parser = TCRParser.TCRParser()
    #     test_file = "./test_files/8gvb.cif"
    #     tcr = list(parser.get_tcr_structure("8gvb", test_file).get_TCRs())[0]
    #     geometry = tcr.calculate_docking_geometry()
    #     assert "scanning_angle" in geometry

    # def test_calculate_docking_angle_cys_method(self):
    #     import stcrpy

    #     pdb_files = [
    #         "./test_files/5hyj.pdb",
    #         "./test_files/7l1d.pdb",
    #         "./test_files/7rrg.pdb",
    #     ]
    #     tcrs = stcrpy.load_TCRs(pdb_files)

    #     true_scanning_angles = [
    #         42.9581,
    #         47.4101,
    #         47.4101,
    #         73.7909,
    #     ]  # [5hyj, 7l1d, 7rrg] - repeat value is for TCR repeats in PDB file parsed as independent TCR structures
    #     true_pitch_angles = [12.3062, 3.46555, 3.46555, 12.0141]

    #     cys_crossing_angles = []
    #     com_crossing_angles = []
    #     for i, tcr in enumerate(tcrs):
    #         cys_crossing_angles.append(tcr.get_scanning_angle(mode="cys"))
    #         com_crossing_angles.append(tcr.get_scanning_angle(mode="com"))

    #     self.assertTrue(
    #         np.sum(
    #             np.abs(
    #                 np.asarray(cys_crossing_angles) - np.asarray(true_scanning_angles)
    #             )
    #         )
    #         / len(cys_crossing_angles)
    #         < 1.5
    #     )

    #     # pitch = tcr.get_pitch_angle()
    #     # self.assertAlmostEqual(pitch, true_pitch_angles[i])

    # def test_calculate_docking_angle_com_method(self):
    #     import stcrpy

    #     pdb_files = [
    #         "./test_files/5hyj.pdb",
    #         "./test_files/7l1d.pdb",
    #         "./test_files/7rrg.pdb",
    #     ]
    #     tcrs = stcrpy.load_TCRs(pdb_files)

    #     true_scanning_angles = [42.9581, 47.4101, 73.7909]  # [5hyj, 7l1d, 7rrg]
    #     true_pitch_angles = [12.3062, 3.46555, 12.0141]
    #     for i, tcr in enumerate(tcrs):
    #         crossing_angle = tcr.get_scanning_angle(mode="com")
    #         self.assertAlmostEqual(
    #             crossing_angle,
    #             true_scanning_angles[i],
    #         )
    #         pitch = tcr.get_pitch_angle()
    #         self.assertAlmostEqual(pitch, true_pitch_angles[i])

    def test_get_alpha_helices(self):
        import stcrpy

        tcrs = stcrpy.load_TCRs(glob.glob("test_files/TCRCoM_test_files/*.cif"))

        for tcr in tcrs:
            if (
                len(tcr.get_MHC()) == 1
                and hasattr(tcr.get_MHC()[0], "MHC_type")
                and tcr.get_MHC()[0].MHC_type in ["MH1", "MH2"]
            ):
                tcr_geom = TCRGeom.TCRGeom(tcr)
                # since tcr should be aligned to reference MHC mhc vector should be approximately [0, 1, 0]
                self.assertAlmostEqual(
                    np.dot(
                        tcr_geom._get_mhc_helix_vectors(tcr.get_MHC()[0]),
                        np.asarray([0, 1, 0]),
                    ),
                    1,
                    places=1,
                )

    def test_rudolph_scanning_angle(self):
        import stcrpy

        tcrs = stcrpy.load_TCRs(
            glob.glob("test_files/TCRGeom_rudolph_test_files/*.cif")
        )

        rudolph_scanning_angles = {
            "2ckb": 22,
            "1g6r": 23,
            "1mwa": 23,
            "1fo0": 41,
            "1nam": 40,
            "1kj2": 31,
            "1bd2": 48,
        }

        for tcr in tcrs:
            tcr_geom = TCRGeom.TCRGeom(tcr, mode="rudolph")

            assert (
                abs(
                    np.degrees(tcr_geom.scanning_angle)
                    - rudolph_scanning_angles[tcr.parent.parent.id]
                )
                < 3.0
            )

    # --- TCR.score_docking_geometry ---
    #
    # The docking geometry score needs a scanning angle, a pitch angle and the
    # z component of the TCR centre of mass. The "rudolph" mode computes
    # neither a pitch angle nor a centre of mass, so only the "com" and "cys"
    # modes can be scored.
    #
    # The structure 5hyj is a class I TCR:pMHC complex. The scoring
    # distributions were fit to class I complexes, so it is a valid input.
    #
    # Note on repeated calls: the centre of mass calculation superposes the
    # complex onto the reference MHC in place, and the coordinates are float32.
    # A second geometry build on the same TCR object therefore superposes an
    # already superposed structure, which shifts the score by about 1e-6. Each
    # test below that compares two scores exactly re-parses the file.

    SCORE_TEST_FILE = "./test_files/TCRParser_test_files/5hyj.pdb"
    SCORE_TEST_TCR_ID = "ED"

    def _load_score_test_tcr(self):
        """Parse the scoring test file and return one unaligned class I TCR."""
        from stcrpy.tcr_processing import TCRParser

        structure = TCRParser.TCRParser().get_tcr_structure(
            "5hyj", self.SCORE_TEST_FILE
        )
        return {tcr.id: tcr for tcr in structure.get_TCRs()}[self.SCORE_TEST_TCR_ID]

    def _score_from_new_geometry(self, mode):
        """Score a geometry object built directly in the given mode."""
        from stcrpy.tcr_geometry.TCRGeomFiltering import DockingGeometryFilter

        geometry = TCRGeom.TCRGeom(self._load_score_test_tcr(), mode=mode)
        return DockingGeometryFilter().score_docking_geometry(
            geometry.get_scanning_angle(),
            geometry.get_pitch_angle(),
            geometry.tcr_com[-1],
        )

    def test_score_docking_geometry_matches_direct_construction(self):
        """Each mode scores the geometry of that mode, and no other."""
        scores = {}
        for mode in ("com", "cys"):
            scores[mode] = self._load_score_test_tcr().score_docking_geometry(mode=mode)
            self.assertIsInstance(scores[mode], float)
            self.assertEqual(scores[mode], self._score_from_new_geometry(mode))

        # The two modes use different TCR vectors, so the scores must differ.
        self.assertNotEqual(scores["com"], scores["cys"])

    def test_score_docking_geometry_default_mode_is_com(self):
        """The default mode is "com", as the docstring states."""
        self.assertEqual(
            self._load_score_test_tcr().score_docking_geometry(),
            self._score_from_new_geometry("com"),
        )

    def test_score_docking_geometry_rejects_unscorable_modes(self):
        """An unscorable mode raises, instead of scoring a different mode."""
        tcr = self._load_score_test_tcr()
        for mode in ("rudolph", "COM", "comm", ""):
            with self.assertRaises(ValueError):
                tcr.score_docking_geometry(mode=mode)

    def test_score_docking_geometry_recalculates_stale_geometry(self):
        """A geometry held in another mode is recalculated before scoring."""
        tcr = self._load_score_test_tcr()
        tcr.calculate_docking_geometry(mode="cys")
        self.assertEqual(tcr.geometry.mode, "cys")

        score = tcr.score_docking_geometry(mode="com")

        self.assertEqual(tcr.geometry.mode, "com")
        # The score is the "com" score, not the stale "cys" score. The
        # tolerance covers the float32 re-superposition shift described above.
        self.assertAlmostEqual(score, self._score_from_new_geometry("com"), places=4)
        self.assertNotAlmostEqual(
            score, self._score_from_new_geometry("cys"), places=4
        )

    def test_score_docking_geometry_forwards_filter_kwargs(self):
        """Keyword arguments reach the filter, instead of being discarded."""
        from stcrpy.tcr_geometry.TCRGeomFiltering import DockingGeometryFilter

        tcr = self._load_score_test_tcr()
        scanning_angle_only = tcr.score_docking_geometry(
            mode="com", weights=np.array([1, 0, 0])
        )
        expected = DockingGeometryFilter().scanning_angle_pdf.log_probs(
            tcr.geometry.get_scanning_angle()
        )
        self.assertAlmostEqual(scanning_angle_only, float(expected), places=10)
        self.assertNotAlmostEqual(
            scanning_angle_only, tcr.score_docking_geometry(mode="com"), places=4
        )

    def test_score_docking_geometry_warns_outside_the_fit_convention(self):
        """A mode other than the fit mode warns, and the fit mode does not."""
        import warnings

        tcr = self._load_score_test_tcr()
        self.assertEqual(tcr.SCORING_FIT_MODE, "com")

        with self.assertWarns(UserWarning):
            tcr.score_docking_geometry(mode="cys")

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            tcr.score_docking_geometry(mode="com")
        convention_warnings = [
            w for w in caught if "convention" in str(w.message)
        ]
        self.assertEqual(convention_warnings, [])

    def test_score_docking_geometry_is_idempotent(self):
        """Scoring twice returns the same number.

        The centre of mass calculation superposes the complex in place, and
        the coordinates are float32. A rebuild on an already superposed
        structure shifts the score by about 1e-6. A public scoring call must
        not expose that shift, so the second call must reuse the geometry it
        already holds in the requested mode.
        """
        tcr = self._load_score_test_tcr()
        first = tcr.score_docking_geometry(mode="com")
        self.assertEqual(first, tcr.score_docking_geometry(mode="com"))
        self.assertEqual(first, tcr.score_docking_geometry(mode="com"))

    def test_score_docking_geometry_reads_the_scorable_modes_constant(self):
        """The guard reads SCORABLE_GEOMETRY_MODES, not a repeated literal."""
        from stcrpy.tcr_processing.TCR import TCR

        tcr = self._load_score_test_tcr()
        original = TCR.SCORABLE_GEOMETRY_MODES
        try:
            TCR.SCORABLE_GEOMETRY_MODES = ("com",)
            with self.assertRaises(ValueError):
                tcr.score_docking_geometry(mode="cys")
            TCR.SCORABLE_GEOMETRY_MODES = ("com", "cys", "rudolph")
            # "rudolph" is now allowed through the guard, so it reaches the
            # filter and fails there instead. That proves the guard read the
            # constant; it does not make the mode scorable.
            with self.assertRaises(TypeError):
                tcr.score_docking_geometry(mode="rudolph")
        finally:
            TCR.SCORABLE_GEOMETRY_MODES = original
        # The constant is restored, so the normal refusal is back.
        with self.assertRaises(ValueError):
            tcr.score_docking_geometry(mode="rudolph")

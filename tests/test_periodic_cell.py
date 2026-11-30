"""
tests/test_periodic_cell.py

Periodic (PBC) jobs: the translation vectors Gaussian prints in the
orientation tables (atomic number -2) and in a formatted checkpoint's
"Translation vectors" become data["lattice"] instead of dummy atoms,
and the dialog's "Attach Unit Cell (PBC)" option stores the cell on the
loaded molecule as the suite-wide ``moleditpy_cell`` property.
"""

import json
import os
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness  # noqa: E402
from _parser_loader import load_standalone_parser  # noqa: E402

G = gui_harness.load_isolated("gui")

_SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
_BOHR_TO_ANGSTROM = 0.52917721067

_PBC_OUTPUT = """\
 Entering Gaussian System, Link 0=g16
 Charge =  0 Multiplicity = 1
 Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          6           0        0.000000    0.000000    0.000000
      2          1           0        0.000000    0.000000    1.090000
      3         -2           0        5.000000    0.000000    0.000000
      4         -2           0        0.000000    5.000000    0.000000
      5         -2           0        0.000000    0.000000    5.000000
 ---------------------------------------------------------------------
 SCF Done:  E(RHF) =  -37.688000     A.U. after    1 cycles
 Normal termination of Gaussian 16 at Mon Nov 30 01:00:00 2026.
"""


_parser_mod = load_standalone_parser()
fchk = _parser_mod.fchk


def _parser():
    return _parser_mod.GaussianParser()


_TABLE_HEAD = """\
 Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
"""

_ATOM_ROWS = """\
      1          6           0        0.000000    0.000000    0.000000
      2          1           0        0.000000    0.000000    1.090000
"""

_TV_ROWS = """\
      3         -2           0        5.000000    0.000000    0.000000
      4         -2           0        0.000000    5.000000    0.000000
      5         -2           0        0.000000    0.000000    5.000000
"""

_TABLE_TAIL = """\
 ---------------------------------------------------------------------
"""

_JOB_PBC = (
    " Charge =  0 Multiplicity = 1\n"
    + _TABLE_HEAD
    + _ATOM_ROWS
    + _TV_ROWS
    + _TABLE_TAIL
    + " Normal termination of Gaussian 16 at Mon Nov 30 01:00:00 2026.\n"
)

_JOB_PLAIN = (
    " Charge =  0 Multiplicity = 1\n"
    + _TABLE_HEAD
    + _ATOM_ROWS
    + _TABLE_TAIL
    + " Normal termination of Gaussian 16 at Mon Nov 30 01:00:00 2026.\n"
)

_ECHO_OUTPUT = (
    " Symbolic Z-matrix:\n"
    " Charge =  0 Multiplicity = 1\n"
    " C 0.000000 0.000000 0.000000\n"
    " H 0.000000 0.000000 1.090000\n"
    " TV 5.000000 0.000000 0.000000\n"
    " TV 0.000000 5.000000 0.000000\n"
    " TV 0.000000 0.000000 5.000000\n"
    "\n"
    + _JOB_PBC
)


class TestPbcOutputParsing(unittest.TestCase):
    def test_translation_vectors_become_the_lattice_not_atoms(self):
        parser = _parser()
        parser.load_from_memory(_PBC_OUTPUT, "pbc.out")
        self.assertEqual(parser.data["atoms"], ["C", "H"])
        self.assertEqual(len(parser.data["coords"]), 2)
        self.assertEqual(
            parser.data["lattice"],
            [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        )

    def test_two_translation_vectors_give_no_lattice(self):
        output = _PBC_OUTPUT.replace(
            "      5         -2           0        0.000000    0.000000    5.000000\n",
            "",
        )
        parser = _parser()
        parser.load_from_memory(output, "pbc2d.out")
        self.assertEqual(parser.data["atoms"], ["C", "H"])
        self.assertEqual(parser.data["lattice"], [])

    def test_input_section_fit_ignores_translation_vectors(self):
        parser = _parser()
        parser.load_from_memory(_ECHO_OUTPUT, "pbc_echo.out")
        self.assertEqual(len(parser._input_section_coords()), 2)
        self.assertTrue(parser._synthetic_input_frames())

    def test_link1_lattice_follows_the_last_job(self):
        parser = _parser()
        parser.load_from_memory(_JOB_PBC + _JOB_PLAIN, "link1.out")
        self.assertEqual(parser.data["atoms"], ["C", "H"])
        self.assertEqual(parser.data["lattice"], [])

        parser = _parser()
        parser.load_from_memory(_JOB_PLAIN + _JOB_PBC, "link1.out")
        self.assertEqual(
            parser.data["lattice"],
            [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        )

    def test_molecular_output_has_no_lattice(self):
        with open(
            os.path.join(_SAMPLES, "benzene_opt_freq.out"), encoding="utf-8"
        ) as fh:
            content = fh.read()
        parser = _parser()
        parser.load_from_memory(content, "benzene_opt_freq.out")
        self.assertEqual(parser.data["lattice"], [])
        self.assertEqual(len(parser.data["atoms"]), 12)


class TestPbcFchk(unittest.TestCase):
    def test_translation_vectors_convert_from_bohr(self):
        bohr = 5.0 / _BOHR_TO_ANGSTROM
        sections = {"Translation vectors": [bohr, 0, 0, 0, bohr, 0, 0, 0, bohr]}
        lattice = fchk.translation_vectors(sections)
        for axis in range(3):
            self.assertAlmostEqual(lattice[axis][axis], 5.0, places=6)

    def test_missing_or_short_vectors_give_none(self):
        self.assertIsNone(fchk.translation_vectors({}))
        self.assertIsNone(fchk.translation_vectors({"Translation vectors": [1.0]}))

    def test_load_fchk_reads_the_lattice(self):
        with open(
            os.path.join(_SAMPLES, "benzene_fk_opt_freq.fchk"), encoding="utf-8"
        ) as fh:
            content = fh.read()
        bohr = 5.0 / _BOHR_TO_ANGSTROM
        values = [bohr, 0, 0, 0, bohr, 0, 0, 0, bohr]
        content += "Translation vectors                        R   N=           9\n"
        content += "  " + "  ".join(f"{v:.10f}" for v in values) + "\n"
        parser = _parser()
        parser.load_fchk(content, "pbc.fchk")
        self.assertEqual(len(parser.data["atoms"]), 12)
        for axis in range(3):
            self.assertAlmostEqual(parser.data["lattice"][axis][axis], 5.0, places=6)


class TestCellPropertyJson(unittest.TestCase):
    def test_degenerate_or_non_finite_lattice_gives_none(self):
        self.assertIsNone(G.cell_property_json([[0.0, 0.0, 0.0]] * 3))
        self.assertIsNone(
            G.cell_property_json([[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [1.0, 1.0, 0.0]])
        )
        self.assertIsNone(
            G.cell_property_json(
                [[float("inf"), 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]
            )
        )

    def test_volume_threshold_boundary(self):
        # Volume 0.01 * 0.01 * 0.005 = 5e-7, below the 1e-6 degenerate
        # threshold the suite's readers use: no record.
        self.assertIsNone(
            G.cell_property_json(
                [[0.01, 0.0, 0.0], [0.0, 0.01, 0.0], [0.0, 0.0, 0.005]]
            )
        )
        # Volume 0.01 * 0.01 * 0.02 = 2e-6, above the threshold: a record.
        record = json.loads(
            G.cell_property_json(
                [[0.01, 0.0, 0.0], [0.0, 0.01, 0.0], [0.0, 0.0, 0.02]]
            )
        )
        self.assertEqual(
            record["lattice"],
            [[0.01, 0.0, 0.0], [0.0, 0.01, 0.0], [0.0, 0.0, 0.02]],
        )

    def test_schema_and_rounding(self):
        record = json.loads(
            G.cell_property_json(
                [[10.123456789, 0, 0], [0, 11, 0], [0, 0, 12]]
            )
        )
        self.assertEqual(
            record,
            {
                "lattice": [[10.12345679, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
                "origin": [0.0, 0.0, 0.0],
                "pbc": [True, True, True],
            },
        )


class _FakeConformer:
    def __init__(self, n):
        self.positions = [None] * n

    def SetAtomPosition(self, idx, point):
        self.positions[idx] = point


class _FakeMol:
    def __init__(self):
        self.props = {}

    def SetProp(self, key, value):
        self.props[key] = value

    def HasProp(self, key):
        return key in self.props

    def GetProp(self, key):
        return self.props[key]


class _FakeRWMol:
    def __init__(self):
        self._mol = _FakeMol()
        self.atoms = []

    def AddAtom(self, atom):
        self.atoms.append(atom)
        return len(self.atoms) - 1

    def AddConformer(self, conformer):
        self.conformer = conformer

    def GetMol(self):
        return self._mol


_FAKE_CHEM = SimpleNamespace(
    RWMol=_FakeRWMol,
    Conformer=_FakeConformer,
    Atom=lambda number: ("atom", number),
)


class _AttachCase(unittest.TestCase):
    """Dialog fixture shared by the real-Chem and fake-Chem attach tests."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.path = os.path.join(self._tmp.name, "job.out")
        with open(self.path, "w", encoding="utf-8") as fh:
            fh.write("Gaussian output\n")
        self.context = MagicMock()
        self.parser = MagicMock()
        self.parser.filename = self.path
        self.parser.data = {
            "coords": [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0]],
            "atoms": ["O", "H"],
            "charge": 0,
            "lattice": [[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
            "version": "ES64L-G16RevC.01",
            "termination_status": "Terminated normally",
        }
        self.dlg = G.GaussianResultAnalyzerDialog(
            MagicMock(), self.parser, self.path, context=self.context
        )
        # Keep the developer's real settings out of the test.
        self.dlg.settings_file = os.path.join(self._tmp.name, "settings.json")
        self.dlg.attach_cell = False

    def _drawn_mol(self):
        self.context.draw_molecule_3d.reset_mock()
        self.dlg.load_structure_3d()
        return self.context.draw_molecule_3d.call_args.args[0]


class TestAttachUnitCellFakeChem(_AttachCase):
    """The attach wiring with the RDKit boundary faked.

    The main CI job has no RDKit (Chem is None in gui.py and the real
    load_structure_3d returns before drawing), so the wiring is tested
    against a minimal fake of the exact Chem surface the loader uses.
    """

    def setUp(self):
        super().setUp()
        for patcher in (
            patch.object(G, "Chem", _FAKE_CHEM),
            patch.object(G, "Point3D", lambda x, y, z: (x, y, z)),
            patch.object(G, "determine_bonds_without_dummies", lambda *a, **k: None),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_no_property_by_default(self):
        mol = self._drawn_mol()
        self.assertFalse(mol.HasProp("moleditpy_cell"))

    def test_property_written_when_enabled(self):
        self.dlg.attach_cell = True
        mol = self._drawn_mol()
        record = json.loads(mol.GetProp("moleditpy_cell"))
        self.assertEqual(
            record,
            {
                "lattice": [[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
                "origin": [0.0, 0.0, 0.0],
                "pbc": [True, True, True],
            },
        )

    def test_no_property_without_a_lattice(self):
        self.parser.data["lattice"] = []
        self.dlg.attach_cell = True
        mol = self._drawn_mol()
        self.assertFalse(mol.HasProp("moleditpy_cell"))

    def test_no_property_for_a_degenerate_lattice(self):
        self.parser.data["lattice"] = [
            [0.0, 0.0, 0.0],
            [0.0, 11.0, 0.0],
            [0.0, 0.0, 12.0],
        ]
        self.dlg.attach_cell = True
        mol = self._drawn_mol()
        self.assertFalse(mol.HasProp("moleditpy_cell"))

    def test_toggle_persists_and_applies(self):
        self.assertFalse(self.dlg.attach_cell)
        self.dlg._toggle_attach_cell(True)
        self.assertTrue(self.dlg.attach_cell)
        with open(self.dlg.settings_file, encoding="utf-8") as fh:
            saved = json.load(fh)
        self.assertTrue(saved["structure_settings"]["attach_cell"])
        mol = self.context.draw_molecule_3d.call_args.args[0]
        self.assertTrue(mol.HasProp("moleditpy_cell"))


@unittest.skipIf(G.Chem is None, "RDKit is not available in this test environment")
class TestAttachUnitCell(_AttachCase):
    """The same wiring against the real RDKit, where it is installed."""

    def test_no_property_by_default(self):
        mol = self._drawn_mol()
        self.assertFalse(mol.HasProp("moleditpy_cell"))

    def test_property_written_when_enabled(self):
        self.dlg.attach_cell = True
        mol = self._drawn_mol()
        record = json.loads(mol.GetProp("moleditpy_cell"))
        self.assertEqual(
            record,
            {
                "lattice": [[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
                "origin": [0.0, 0.0, 0.0],
                "pbc": [True, True, True],
            },
        )

    def test_no_property_without_a_lattice(self):
        self.parser.data["lattice"] = []
        self.dlg.attach_cell = True
        mol = self._drawn_mol()
        self.assertFalse(mol.HasProp("moleditpy_cell"))

    def test_toggle_persists_and_applies(self):
        # The harness stubs QAction, so the menu entry is exercised through
        # the handler it connects to.
        self.assertFalse(self.dlg.attach_cell)
        self.dlg._toggle_attach_cell(True)
        self.assertTrue(self.dlg.attach_cell)
        with open(self.dlg.settings_file, encoding="utf-8") as fh:
            saved = json.load(fh)
        self.assertTrue(saved["structure_settings"]["attach_cell"])
        mol = self.context.draw_molecule_3d.call_args.args[0]
        self.assertTrue(mol.HasProp("moleditpy_cell"))


if __name__ == "__main__":
    unittest.main()

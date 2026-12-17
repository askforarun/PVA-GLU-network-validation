import tempfile
import unittest
from pathlib import Path

from prepare_lammps_same_coords import overlay_gro_coordinates


class OverlayGroCoordinatesTests(unittest.TestCase):
    def test_replaces_xyz_with_gro_coordinates_in_angstroms(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = root / "input.data"
            gro = root / "input.gro"
            output = root / "output.data"
            data.write_text(
                "LAMMPS data\n\n2 atoms\n\nAtoms # full\n\n"
                "1 1 1 0.0 9.0 9.0 9.0 0 0 0\n"
                "2 1 1 0.0 8.0 8.0 8.0 0 0 0\n\nBonds\n\n"
            )
            gro.write_text(
                "test\n2\n"
                f"{1:5d}{'PVA':<5}{'C1':>5}{1:5d}{0.1:8.4f}{0.2:8.4f}{0.3:8.4f}\n"
                f"{1:5d}{'PVA':<5}{'C2':>5}{2:5d}{0.4:8.4f}{0.5:8.4f}{0.6:8.4f}\n"
                "  1.00000  1.00000  1.00000\n"
            )

            count = overlay_gro_coordinates(data, gro, output)

            self.assertEqual(count, 2)
            lines = output.read_text().splitlines()
            section = lines.index("Atoms # full")
            atom_lines = lines[section + 2 : section + 4]
            self.assertEqual(atom_lines[0].split()[4:7], ["1.00000", "2.00000", "3.00000"])
            self.assertEqual(atom_lines[1].split()[4:7], ["4.00000", "5.00000", "6.00000"])
            self.assertEqual(atom_lines[0].split()[7:10], ["0", "0", "0"])

    def test_rejects_atom_order_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = root / "input.data"
            gro = root / "input.gro"
            data.write_text(
                "LAMMPS data\n\n1 atoms\n\nAtoms # full\n\n"
                "2 1 1 0.0 1.0 2.0 3.0\n\nBonds\n\n"
            )
            gro.write_text(
                "test\n1\n"
                f"{1:5d}{'PVA':<5}{'C1':>5}{1:5d}{0.1:8.4f}{0.2:8.4f}{0.3:8.4f}\n"
                "  1.0 1.0 1.0\n"
            )
            with self.assertRaisesRegex(ValueError, "contiguous and identical"):
                overlay_gro_coordinates(data, gro, root / "output.data")


if __name__ == "__main__":
    unittest.main()

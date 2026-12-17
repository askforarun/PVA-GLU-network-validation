#!/usr/bin/env python3
"""Run a same-coordinate LAMMPS/GROMACS potential-energy comparison."""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from prepare_lammps_same_coords import overlay_gro_coordinates

ROOT = Path(__file__).resolve().parents[1]
COUNTS = {
    17: (2700, 1350),
    21: (2100, 1050),
    25: (1800, 900),
}
KCAL_TO_KJ = 4.184


def run(command: list[str], cwd: Path, *, input_text: str | None = None) -> str:
    result = subprocess.run(
        command,
        cwd=cwd,
        input=input_text,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if result.returncode:
        raise RuntimeError(
            f"Command failed ({result.returncode}): {' '.join(command)}\n{result.stdout}"
        )
    return result.stdout


def lammps_input(data_name: str) -> str:
    return f"""units real
dimension 3
boundary p p p
atom_style full
bond_style harmonic
angle_style harmonic
dihedral_style fourier
special_bonds amber
pair_style lj/cut/coul/long 10.0
pair_modify mix arithmetic tail yes
kspace_style pppm 1.0e-4
read_data {data_name}
neighbor 2.0 bin
neigh_modify delay 0 every 1 check yes
thermo 1
thermo_style custom step ebond eangle edihed evdwl ecoul elong etail pe
run 0
"""


def parse_lammps_potential(log_text: str) -> dict[str, float]:
    expected = ["Step", "E_bond", "E_angle", "E_dihed", "E_vdwl", "E_coul", "E_long", "E_tail", "PotEng"]
    header = None
    last = None
    for line in log_text.splitlines():
        fields = line.split()
        if fields and fields[0] == "Step" and all(item in fields for item in expected[1:]):
            header = fields
            continue
        if header and len(fields) == len(header):
            try:
                values = [float(item) for item in fields]
            except ValueError:
                continue
            if values[0] == 0:
                last = dict(zip(header, values))
    if last is None:
        raise ValueError("Could not find the step-0 LAMMPS thermo energy row")
    return {key: last[key] for key in expected[1:]}


def parse_xvg_last_value(path: Path) -> tuple[float, float]:
    rows = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "@")):
            continue
        values = [float(token) for token in stripped.split()]
        if len(values) >= 2:
            rows.append(values)
    if not rows:
        raise ValueError(f"No numeric energy rows in {path}")
    return rows[-1][0], rows[-1][1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=COUNTS, required=True)
    parser.add_argument("--replica", type=int, choices=(1, 2, 3), required=True)
    parser.add_argument("--converter", type=Path, required=True,
                        help="Path to lammps_to_gro.py from the linked converter repository")
    parser.add_argument("--lammps", default="lmp", help="LAMMPS executable")
    parser.add_argument("--gmx", default="gmx", help="GROMACS executable")
    parser.add_argument("--data", type=Path, help="Override archived compressed LAMMPS data file")
    parser.add_argument("--workdir", type=Path, required=True)
    args = parser.parse_args()

    n_pva, n_glu = COUNTS[args.n]
    pva_atoms = 7 * args.n + 3
    source = args.data or ROOT / "configurations" / f"n{args.n}" / f"replica{args.replica}" / "data.anisocompression_lammps.gz"
    source = source.resolve()
    converter = args.converter.resolve()
    workdir = args.workdir.resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    if not source.is_file():
        parser.error(f"Input data not found: {source}")
    if not converter.is_file():
        parser.error(f"Converter script not found: {converter}")

    data_file = workdir / "data.anisocompression_lammps"
    if source.suffix == ".gz":
        with gzip.open(source, "rb") as src, data_file.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copy2(source, data_file)

    converter_command = [
        sys.executable, str(converter),
        "--infile", data_file.name,
        "--molecule", "HYDROGEL_NETWORK",
        "--system", f"PVA_GLU_n{args.n}_r{args.replica}",
        "--forcefield-out", "forcefield.itp",
        "--itp-out", "network.itp",
        "--topol-out", "topol.top",
        "--gro-out", "converted.gro",
        "--residue-sizes", str(pva_atoms), "31",
        "--residue-names", "PVA", "GLU",
        "--residue-counts", str(n_pva), str(n_glu),
        "--pairs-method", "bfs",
    ]
    run(converter_command, workdir)

    data_same_coordinates = workdir / "data.same_gro_coordinates"
    atom_count = overlay_gro_coordinates(data_file, workdir / "converted.gro", data_same_coordinates)
    (workdir / "in.energy.lammps").write_text(lammps_input(data_same_coordinates.name))
    run(
        shlex.split(args.lammps) + ["-in", "in.energy.lammps", "-log", "lammps_energy.log"],
        workdir,
    )
    lammps_terms = parse_lammps_potential((workdir / "lammps_energy.log").read_text())

    mdp = Path(__file__).with_name("energy_singlepoint.mdp")
    shutil.copy2(mdp, workdir / mdp.name)
    gmx = shlex.split(args.gmx)
    run(gmx + ["grompp", "-f", mdp.name, "-c", "converted.gro", "-p", "topol.top", "-o", "energy.tpr"], workdir)
    run(gmx + ["trjconv", "-f", "converted.gro", "-s", "energy.tpr", "-o", "same_coordinates.trr"], workdir, input_text="0\n")
    run(gmx + ["mdrun", "-s", "energy.tpr", "-rerun", "same_coordinates.trr", "-deffnm", "rerun", "-nt", "1"], workdir)
    run(gmx + ["energy", "-f", "rerun.edr", "-o", "potential.xvg", "-xvg", "none"], workdir, input_text="Potential\n0\n")
    _, gromacs_kj = parse_xvg_last_value(workdir / "potential.xvg")

    lammps_kj = lammps_terms["PotEng"] * KCAL_TO_KJ
    delta = lammps_kj - gromacs_kj
    relative = abs(delta) / max(abs(lammps_kj), abs(gromacs_kj), 1.0)
    summary = {
        "n": args.n,
        "replica": args.replica,
        "atoms": atom_count,
        "lammps_potential_kcal_per_mol": lammps_terms["PotEng"],
        "lammps_potential_kj_per_mol": lammps_kj,
        "gromacs_potential_kj_per_mol": gromacs_kj,
        "difference_lammps_minus_gromacs_kj_per_mol": delta,
        "relative_absolute_difference": relative,
        "lammps_components_kcal_per_mol": lammps_terms,
        "comparison_note": "Same GRO-rounded coordinates; this result is not yet a validated pass/fail threshold.",
    }
    result_path = workdir / "energy_comparison.json"
    result_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"Saved: {result_path}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Run a same-coordinate LAMMPS/GROMACS potential-energy comparison."""

from __future__ import annotations

import argparse
import hashlib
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
thermo_style custom step ebond eangle edihed eimp evdwl ecoul elong etail epair emol pe
run 0
"""


def parse_lammps_potential(log_text: str) -> dict[str, float]:
    expected = [
        "Step", "E_bond", "E_angle", "E_dihed", "E_impro", "E_vdwl",
        "E_coul", "E_long", "E_tail", "E_pair", "E_mol", "PotEng",
    ]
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


def parse_xvg_energy_terms(path: Path) -> dict[str, float]:
    legends: dict[int, str] = {}
    rows: list[list[float]] = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        legend_match = re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"', stripped)
        if legend_match:
            legends[int(legend_match.group(1))] = legend_match.group(2)
            continue
        if not stripped or stripped.startswith(("#", "@")):
            continue
        values = [float(token) for token in stripped.split()]
        if len(values) >= 2:
            rows.append(values)
    if not rows:
        raise ValueError(f"No numeric energy rows in {path}")
    last = rows[-1]
    if not legends:
        raise ValueError(f"No XVG energy-term legends in {path}")
    return {
        label: last[index + 1]
        for index, label in legends.items()
        if index + 1 < len(last)
    }


def make_rerun_mdp(source: Path, destination: Path) -> str:
    """Retain simulation physics settings and adjust single-point controls."""
    overrides = {
        "integrator": "md",
        "nsteps": "1",
        "dt": "0.001",
        "nstlist": "1",
        "nstxout": "0",
        "nstvout": "0",
        "nstfout": "0",
        "nstxout-compressed": "0",
        "nstenergy": "1",
        "nstlog": "1",
    }
    seen: set[str] = set()
    output = [
        "; Derived from the simulation MDP supplied with --simulation-mdp.\n",
        "; Only integration and output controls are changed for a one-frame rerun.\n",
    ]
    for line in source.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith((";", "#")) or "=" not in line:
            output.append(line + "\n")
            continue
        key, _ = line.split("=", 1)
        normalized = key.strip().lower()
        if normalized in {"emtol", "emstep"}:
            continue
        if normalized in overrides:
            output.append(f"{key.rstrip()} = {overrides[normalized]}\n")
            seen.add(normalized)
        else:
            output.append(line + "\n")
    for key, value in overrides.items():
        if key not in seen:
            output.append(f"{key} = {value}\n")
    destination.write_text("".join(output))
    return hashlib.sha256(source.read_bytes()).hexdigest()


def compare_energy_group(lammps_kj: float, gromacs_kj: float) -> dict[str, float]:
    return {
        "lammps": lammps_kj,
        "gromacs": gromacs_kj,
        "lammps_minus_gromacs": lammps_kj - gromacs_kj,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=COUNTS, required=True)
    parser.add_argument("--replica", type=int, choices=(1, 2, 3), required=True)
    parser.add_argument("--converter", type=Path, required=True,
                        help="Path to lammps_to_gro.py from the linked converter repository")
    parser.add_argument("--lammps", default="lmp", help="LAMMPS executable")
    parser.add_argument("--gmx", default="gmx", help="GROMACS executable")
    parser.add_argument(
        "--simulation-mdp", type=Path, required=True,
        help="Exact MDP used for the stage being compared (typically minimize_21step_gromacs.mdp)",
    )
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
    simulation_mdp = args.simulation_mdp.resolve()
    if not simulation_mdp.is_file():
        parser.error(f"Simulation MDP not found: {simulation_mdp}")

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

    # The converter sorts the Atoms/Bonds/etc. sections by numeric ID before
    # emitting the GRO (write_sorted_infile_copy=True in lammps_to_gro.py), so
    # the GRO's atom order matches the *sorted* data file, not the original.
    sorted_data_file = workdir / f"sorted_{data_file.name}"
    if not sorted_data_file.is_file():
        parser.error(f"Expected sorted data file from converter not found: {sorted_data_file}")

    data_same_coordinates = workdir / "data.same_gro_coordinates"
    atom_count = overlay_gro_coordinates(sorted_data_file, workdir / "converted.gro", data_same_coordinates)
    (workdir / "in.energy.lammps").write_text(lammps_input(data_same_coordinates.name))
    run(
        shlex.split(args.lammps) + ["-in", "in.energy.lammps", "-log", "lammps_energy.log"],
        workdir,
    )
    lammps_terms = parse_lammps_potential((workdir / "lammps_energy.log").read_text())

    mdp = workdir / "energy_singlepoint.mdp"
    simulation_mdp_sha256 = make_rerun_mdp(simulation_mdp, mdp)
    gmx = shlex.split(args.gmx)
    run(gmx + ["grompp", "-f", mdp.name, "-c", "converted.gro", "-p", "topol.top", "-o", "energy.tpr"], workdir)
    run(gmx + ["trjconv", "-f", "converted.gro", "-s", "energy.tpr", "-o", "same_coordinates.trr"], workdir, input_text="0\n")
    run(gmx + ["mdrun", "-s", "energy.tpr", "-rerun", "same_coordinates.trr", "-deffnm", "rerun", "-nt", "1"], workdir)
    energy_terms = [
        "Bond", "Angle", "Proper Dih.", "LJ-14", "Coulomb-14", "LJ (SR)",
        "Disper. corr.", "Coulomb (SR)", "Coul. recip.", "Potential",
    ]
    run(
        gmx + ["energy", "-f", "rerun.edr", "-o", "gromacs_energy_terms.xvg"],
        workdir,
        input_text=" ".join(str(index) for index in range(1, len(energy_terms) + 1)) + "\n0\n",
    )
    gromacs_terms = parse_xvg_energy_terms(workdir / "gromacs_energy_terms.xvg")
    required_gromacs_terms = set(energy_terms)
    missing_gromacs_terms = required_gromacs_terms - gromacs_terms.keys()
    if missing_gromacs_terms:
        raise ValueError(f"Missing GROMACS energy terms: {sorted(missing_gromacs_terms)}")
    gromacs_kj = gromacs_terms["Potential"]

    lammps_kj = lammps_terms["PotEng"] * KCAL_TO_KJ
    delta = lammps_kj - gromacs_kj
    relative = abs(delta) / max(abs(lammps_kj), abs(gromacs_kj), 1.0)
    summary = {
        "n": args.n,
        "replica": args.replica,
        "atoms": atom_count,
        "simulation_mdp": str(simulation_mdp),
        "simulation_mdp_sha256": simulation_mdp_sha256,
        "lammps_potential_kcal_per_mol": lammps_terms["PotEng"],
        "lammps_potential_kj_per_mol": lammps_kj,
        "gromacs_potential_kj_per_mol": gromacs_kj,
        "difference_lammps_minus_gromacs_kj_per_mol": delta,
        "relative_absolute_difference": relative,
        "lammps_components_kcal_per_mol": lammps_terms,
        "lammps_components_kj_per_mol": {
            key: value * KCAL_TO_KJ for key, value in lammps_terms.items()
        },
        "gromacs_components_kj_per_mol": gromacs_terms,
        "cross_engine_component_groups_kj_per_mol": {
            "bonded_bond": compare_energy_group(
                lammps_terms["E_bond"] * KCAL_TO_KJ, gromacs_terms["Bond"]
            ),
            "bonded_angle": compare_energy_group(
                lammps_terms["E_angle"] * KCAL_TO_KJ, gromacs_terms["Angle"]
            ),
            "proper_dihedral": compare_energy_group(
                lammps_terms["E_dihed"] * KCAL_TO_KJ, gromacs_terms["Proper Dih."]
            ),
            "lennard_jones_including_1_4_and_dispersion_correction": compare_energy_group(
                lammps_terms["E_vdwl"] * KCAL_TO_KJ,
                sum(gromacs_terms[key] for key in ("LJ-14", "LJ (SR)", "Disper. corr.")),
            ),
            "electrostatics_including_1_4_and_reciprocal_space": compare_energy_group(
                (lammps_terms["E_coul"] + lammps_terms["E_long"]) * KCAL_TO_KJ,
                sum(gromacs_terms[key] for key in ("Coulomb-14", "Coulomb (SR)", "Coul. recip.")),
            ),
            "potential_total": compare_energy_group(lammps_kj, gromacs_kj),
        },
        "lammps_energy_closure_kcal_per_mol": {
            "pe_minus_pair_and_molecular": lammps_terms["PotEng"] - lammps_terms["E_pair"] - lammps_terms["E_mol"],
            "pair_minus_vdw_and_coulomb_terms": lammps_terms["E_pair"] - lammps_terms["E_vdwl"] - lammps_terms["E_coul"] - lammps_terms["E_long"],
        },
        "comparison_note": (
            "Same GRO-rounded coordinates and workflow-native force-field settings. "
            "The engines use different potential-shift and long-range correction conventions; "
            "interpret component differences before treating the total-energy difference as a conversion error."
        ),
    }
    result_path = workdir / "energy_comparison.json"
    result_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"Saved: {result_path}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Overlay GRO-rounded coordinates onto a coefficient-bearing LAMMPS data file."""

from __future__ import annotations

import argparse
import re
from pathlib import Path


def gro_coordinates(path: Path) -> list[tuple[int, float, float, float]]:
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        raise ValueError(f"GRO file is too short: {path}")
    count = int(lines[1].strip())
    if len(lines) < count + 3:
        raise ValueError(f"GRO atom count exceeds available records: {path}")
    result = []
    for i, line in enumerate(lines[2 : 2 + count], start=1):
        serial = int(line[15:20])
        expected_serial = i % 100000
        if serial != expected_serial:
            raise ValueError(
                f"GRO order/serial mismatch at atom {i}: got {serial}, "
                f"expected {expected_serial}"
            )
        result.append(
            (i, float(line[20:28]), float(line[28:36]), float(line[36:44]))
        )
    return result


def overlay_gro_coordinates(data_path: Path, gro_path: Path, output_path: Path) -> int:
    """Replace LAMMPS x/y/z with the corresponding GRO coordinates in angstroms."""
    lines = data_path.read_text().splitlines(keepends=True)
    gro = gro_coordinates(gro_path)
    atom_header = None
    for i, line in enumerate(lines):
        if re.match(r"^\s*Atoms(?:\s+#.*)?\s*$", line.rstrip("\r\n")):
            atom_header = i
            break
    if atom_header is None:
        raise ValueError(f"No Atoms section in {data_path}")

    atom_records: list[tuple[int, list[str], str, str]] = []
    for i in range(atom_header + 1, len(lines)):
        line = lines[i]
        body, marker, comment = line.partition("#")
        fields = body.split()
        if not fields:
            continue
        if not fields[0].isdigit():
            break
        if len(fields) < 7:
            raise ValueError(f"Malformed full-style atom record at line {i + 1}")
        atom_records.append((i, fields, marker, comment.rstrip("\r\n")))

    if len(atom_records) != len(gro):
        raise ValueError(
            f"Atom count mismatch: LAMMPS has {len(atom_records)}, GRO has {len(gro)}"
        )

    for expected_id, ((line_index, fields, marker, comment), (gro_id, x, y, z)) in enumerate(
        zip(atom_records, gro), start=1
    ):
        atom_id = int(fields[0])
        if atom_id != expected_id or gro_id != expected_id:
            raise ValueError(
                "Atom order must be contiguous and identical in LAMMPS and GRO "
                f"files; expected {expected_id}, got LAMMPS {atom_id}, GRO {gro_id}"
            )
        fields[4:7] = [f"{10.0 * x:.5f}", f"{10.0 * y:.5f}", f"{10.0 * z:.5f}"]
        newline = "\n" if lines[line_index].endswith("\n") else ""
        suffix = f" # {comment}" if marker else ""
        lines[line_index] = " ".join(fields) + suffix + newline

    output_path.write_text("".join(lines))
    return len(gro)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="LAMMPS data file")
    parser.add_argument("--gro", type=Path, required=True, help="Converted GRO file")
    parser.add_argument("--output", type=Path, required=True, help="Output LAMMPS data file")
    args = parser.parse_args()
    count = overlay_gro_coordinates(args.data, args.gro, args.output)
    print(f"Wrote {args.output} with {count} GRO-matched coordinates (nm -> angstrom).")


if __name__ == "__main__":
    main()

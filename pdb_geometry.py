#!/usr/bin/env python3
"""批量计算 PDB 中蛋白质的质心及各轴上的两端坐标，单位为 Å。"""

import argparse
import csv
from math import fsum, isfinite
from pathlib import Path


PROTEIN_RESIDUES = set("""
    ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL
    ASX GLX SEC PYL MSE HYP HID HIE HIP HSD HSE HSP CYX CYM ASH GLH LYN
    SEP TPO PTR
""".split())
ATOMIC_MASS = {
    "H": 1.008, "D": 2.014, "C": 12.011, "N": 14.007, "O": 15.999,
    "P": 30.974, "S": 32.06, "SE": 78.971,
}
AXES = "xyz"


def read_protein_atoms(pdb):
    atoms = {}
    with pdb.open(encoding="ascii", errors="replace") as source:
        for number, line in enumerate(source, 1):
            record = line[:6].strip()
            if record == "ENDMDL":
                break
            residue = line[17:20].strip()
            if record not in ("ATOM", "HETATM") or residue not in PROTEIN_RESIDUES:
                continue

            name = line[12:16].strip()
            element = line[76:78].strip().upper()
            if not element:
                element = "SE" if residue in ("MSE", "SEC") and name == "SE" else name.lstrip("0123456789")[:1]
            if element not in ATOMIC_MASS:
                raise ValueError(f"{pdb.name} 第 {number} 行的元素无法识别（{element!r}）。")
            try:
                xyz = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
                occupancy = float(line[54:60].strip() or "1")
                if not all(map(isfinite, (*xyz, occupancy))):
                    raise ValueError
            except ValueError as exc:
                raise ValueError(f"{pdb.name} 第 {number} 行的坐标或占有率无效。") from exc

            alt = line[16]
            priority = (occupancy, alt == " ", alt == "A")
            atom_key = (line[21:27], name)
            if atom_key not in atoms or priority > atoms[atom_key][0]:
                atoms[atom_key] = (priority, ATOMIC_MASS[element], xyz)

    if not atoms:
        raise ValueError(f"{pdb.name} 中没有找到可识别的蛋白质原子。")
    return [(mass, xyz) for _, mass, xyz in atoms.values()]


def center_of_mass(atoms):
    mass = fsum(weight for weight, _ in atoms)
    return tuple(fsum(weight * xyz[i] for weight, xyz in atoms) / mass for i in range(3))


def geometry_row(pdb):
    atoms = read_protein_atoms(pdb)
    center = center_of_mass(atoms)
    coordinates = [xyz for _, xyz in atoms]
    ends = []
    for i in range(3):
        ends.extend(min(coordinates, key=lambda xyz: xyz[i]))
        ends.extend(max(coordinates, key=lambda xyz: xyz[i]))
    return [pdb.name, len(atoms), *(f"{value:.4f}" for value in (*center, *ends))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=Path.cwd(),
                        help="输入 PDB 所在目录，默认当前目录")
    args = parser.parse_args()
    try:
        folder = args.folder.expanduser().resolve()
        files = sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() == ".pdb")
        if not files:
            raise ValueError(f"{folder} 中没有找到 PDB 文件。")
        rows = [geometry_row(pdb) for pdb in files]
        header = ["pdb", "atom_count", *(f"com_{axis}" for axis in AXES)]
        header.extend(f"{axis}_{end}_{component}"
                      for axis in AXES for end in ("min", "max") for component in AXES)
        output = folder / "pdb_geometry.csv"
        with output.open("w", encoding="utf-8-sig", newline="") as target:
            writer = csv.writer(target)
            writer.writerow(header)
            writer.writerows(rows)
        print(f"已计算 {len(rows)} 个 PDB，结果保存到 {output}")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"错误：{exc}\n")


if __name__ == "__main__":
    main()

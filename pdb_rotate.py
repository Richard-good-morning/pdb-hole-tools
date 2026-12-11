#!/usr/bin/env python3
"""绕蛋白质的质量加权质心旋转 PDB 坐标。"""

import argparse
import math
from pathlib import Path

from pdb_geometry import center_of_mass, read_protein_atoms


def rotate_pdb(pdb, axis, degrees):
    center = center_of_mass(read_protein_atoms(pdb))
    first, second = {"x": (1, 2), "y": (2, 0), "z": (0, 1)}[axis]
    radians = math.radians(degrees)
    cosine, sine = math.cos(radians), math.sin(radians)
    lines = pdb.read_bytes().splitlines(keepends=True)
    if any(line.startswith((b"ANISOU", b"SIGUIJ", b"SIGATM")) for line in lines):
        raise ValueError("此 PDB 含各向异性或误差记录，脚本仅支持普通坐标记录。")

    for index, line in enumerate(lines):
        if line[:6] not in (b"ATOM  ", b"HETATM"):
            continue
        fields = [line[start:start + 8] for start in (30, 38, 46)]
        a = float(fields[first]) - center[first]
        b = float(fields[second]) - center[second]
        fields[first] = f"{center[first] + a * cosine - b * sine:8.3f}".encode("ascii")
        fields[second] = f"{center[second] + a * sine + b * cosine:8.3f}".encode("ascii")
        if any(len(field) != 8 or not math.isfinite(float(field)) for field in fields):
            raise ValueError(f"第 {index + 1} 行的旋转坐标超出 PDB 字段范围或无效。")
        lines[index] = line[:30] + b"".join(fields) + line[54:]
    return b"".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path, help="输入 PDB 文件")
    parser.add_argument("--axis", choices=("x", "y", "z"), default="z")
    parser.add_argument("--angle", type=float, required=True, help="旋转角度，正角遵循右手定则")
    parser.add_argument("--output", "-o", type=Path, help="默认保存为原文件名_rotated.pdb")
    args = parser.parse_args()

    try:
        pdb = args.pdb.expanduser().resolve()
        output = args.output or pdb.with_name(f"{pdb.stem}_rotated.pdb")
        output = output.expanduser().resolve()
        if not math.isfinite(args.angle):
            raise ValueError("--angle 必须为有限数值。")
        rotated = rotate_pdb(pdb, args.axis, args.angle)
        with output.open("xb") as target:
            target.write(rotated)
        print(f"已生成 {output}")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"错误：{exc}\n")


if __name__ == "__main__":
    main()

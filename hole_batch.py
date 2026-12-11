#!/usr/bin/env python3
"""Run HOLE on the PDB files in a directory and overlay their radius profiles."""

import argparse
import math
from pathlib import Path
import re
import shutil
import subprocess

from pdb_geometry import center_of_mass, read_protein_atoms


PROFILE_ROW = re.compile(rb"mid-|sampled")


def find_program(name, bin_dir):
    program = shutil.which(str(bin_dir / name) if bin_dir else name)
    if not program and bin_dir is None:
        program = shutil.which(str(Path.home() / "hole2" / "exe" / name))
    if not program:
        raise ValueError(f"找不到 {name}，请设置 PATH 或传入 --hole-bin。")
    return str(Path(program).resolve())


def geometry_parameters(pdb, args):
    length = math.hypot(*args.cvect)
    if not math.isfinite(length) or length == 0:
        raise ValueError("--cvect 必须是有限的非零向量。")
    direction = tuple(value / length for value in args.cvect)
    center, lower, upper = args.cpoint, args.lower, args.upper
    if center is None or lower is None or upper is None:
        atoms = read_protein_atoms(pdb)
        if center is None:
            center = center_of_mass(atoms)
        if lower is None or upper is None:
            positions = [math.fsum(value * axis for value, axis in zip(xyz, direction))
                         for _, xyz in atoms]
            lower = min(positions) if lower is None else lower
            upper = max(positions) if upper is None else upper
    if not all(map(math.isfinite, (*center, lower, upper))) or lower > upper:
        raise ValueError(f"{pdb.name} 的 CPOINT 或扫描上下限无效。")
    return center, lower, upper


def run_structure(pdb, args, programs, radius_file):
    folder = pdb.parent
    name = pdb.stem
    inp = pdb.with_suffix(".inp")
    log = folder / f"{name}_out.txt"
    tsv = folder / f"{name}_out.tsv"
    sphere = folder / f"{name}_out.sph"
    solid = folder / f"{name}_solid.sos"
    vmd = folder / f"{name}_solid.vmd_plot"
    center, lower, upper = geometry_parameters(pdb, args)
    cpoint = "  ".join(map(str, center))
    cvect = "  ".join(map(str, args.cvect))
    inp.write_text(
        f"coord {pdb.name}\nradius {radius_file}\nsphpdb {sphere.name}\n\n"
        f"CPOINT  {cpoint}\nCVECT   {cvect}\n"
        f"UPPER  {upper}\nLOWER  {lower}\n",
        encoding="utf-8",
    )

    # Some HOLE builds exit successfully even when they produce no sphere file.
    sphere.unlink(missing_ok=True)
    with inp.open("rb") as source, log.open("wb") as output:
        subprocess.run([programs["hole"]], cwd=folder, stdin=source,
                       stdout=output, stderr=subprocess.STDOUT, check=True)

    with log.open("rb") as source, tsv.open("wb") as output:
        for line in source:
            if PROFILE_ROW.search(line):
                output.write(line)
    if not sphere.is_file() or sphere.stat().st_size == 0:
        raise ValueError(f"HOLE 没有生成有效的 {sphere.name}，请查看 {log}。")

    solid.unlink(missing_ok=True)
    subprocess.run(
        [programs["sph_process"], "-sos", "-dotden", "15", "-color",
         sphere.name, solid.name],
        cwd=folder, check=True,
    )
    with solid.open("rb") as source, vmd.open("wb") as output:
        subprocess.run([programs["sos_triangle"], "-s"], cwd=folder,
                       stdin=source, stdout=output, check=True)
    return tsv, center


def read_profile(tsv):
    positions, radii = [], []
    with tsv.open("rb") as source:
        for line in source:
            candidates = [line.split()[:2], [line[:11], line[11:22]]]
            for fields in candidates:
                try:
                    position, radius = (float(field.replace(b"D", b"E")) for field in fields)
                except ValueError:
                    continue
                if math.isfinite(position) and math.isfinite(radius):
                    positions.append(position)
                    radii.append(radius)
                break
    return positions, radii


def plot_profiles(plt, profiles, args, destination):
    fig, ax = plt.subplots(figsize=(6, 10))
    try:
        position_bounds = []
        for tsv, _ in profiles:
            positions, radii = read_profile(tsv)
            if not positions:
                raise ValueError(f"{tsv} 中没有可绘制的半径数据。")
            position_bounds.extend((min(positions), max(positions)))
            label = tsv.stem.removesuffix("_out")
            ax.plot(radii, positions, linewidth=1.5, label=label, alpha=0.85)
        ax.legend(loc="upper right", fontsize=12, framealpha=0.9, edgecolor="gray")
        ax.set_xlabel("Pore radius (Å)", fontsize=14)
        ax.set_ylabel("Position (Å)", fontsize=14)
        ax.tick_params(axis="both", direction="out", length=4)
        ax.set_xlim(args.xlim)
        ylim = args.ylim
        if ylim is None:
            length = math.hypot(*args.cvect)
            direction = tuple(value / length for value in args.cvect)
            # The profile positions are measured along CVECT.
            centers = [math.fsum(value * axis for value, axis in zip(center, direction))
                       for _, center in profiles]
            midpoint = (min(centers) + max(centers)) / 2
            extent = max(abs(position - midpoint) for position in position_bounds + centers)
            half_span = max(1.0, extent * 1.05)
            ylim = (midpoint - half_span, midpoint + half_span)
        ax.set_ylim(ylim)
        fig.tight_layout()
        fig.savefig(destination, dpi=150, bbox_inches="tight")
    finally:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=Path.cwd(),
                        help="输入 PDB 所在目录，默认当前目录")
    parser.add_argument("--cpoint", nargs=3, type=float, help="手动覆盖蛋白质的质量加权质心")
    parser.add_argument("--cvect", nargs=3, type=float, default=(0.0, 0.0, 1.0))
    parser.add_argument("--upper", type=float, help="手动覆盖沿 CVECT 的最大投影坐标")
    parser.add_argument("--lower", type=float, help="手动覆盖沿 CVECT 的最小投影坐标")
    parser.add_argument("--radius-file", type=Path, default=Path("~/hole2/rad/simple.rad"))
    parser.add_argument("--hole-bin", type=Path, help="HOLE 三个可执行程序所在目录")
    parser.add_argument("--xlim", nargs=2, type=float, default=(0, 8))
    parser.add_argument("--ylim", nargs=2, type=float, help="手动指定纵轴范围，默认根据 CPOINT 和曲线范围自动选择")
    args = parser.parse_args()

    try:
        folder = args.folder.expanduser().resolve()
        pdb_files = sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() == ".pdb")
        if not pdb_files:
            raise ValueError(f"{folder} 中没有找到 PDB 文件。")
        if len({p.stem.casefold() for p in pdb_files}) != len(pdb_files):
            raise ValueError("存在同名 PDB 文件，生成的结果会重名。")
        radius_file = args.radius_file.expanduser().resolve()
        if not radius_file.is_file():
            raise ValueError(f"找不到半径参数文件 {radius_file}，请设置 --radius-file。")
        bin_dir = args.hole_bin.expanduser().resolve() if args.hole_bin else None
        programs = {name: find_program(name, bin_dir)
                    for name in ("hole", "sph_process", "sos_triangle")}

        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        profiles = []
        for pdb in pdb_files:
            print(f"处理 {pdb.name}", flush=True)
            try:
                profiles.append(run_structure(pdb, args, programs, radius_file))
            except subprocess.CalledProcessError as exc:
                raise ValueError(f"{pdb.name} 处理失败：{exc}。HOLE 日志见 {pdb.stem}_out.txt。") from exc
        destination = folder / "radius.png"
        plot_profiles(plt, profiles, args, destination)
        print(f"已生成 {destination}")
    except ModuleNotFoundError as exc:
        parser.exit(1, f"绘图依赖缺失（{exc.name}）。可运行 python -m pip install matplotlib。\n")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"错误：{exc}\n")


if __name__ == "__main__":
    main()

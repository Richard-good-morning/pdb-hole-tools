# PDB 与 HOLE 批处理工具

计算蛋白质的质心和坐标范围，绕质心旋转结构，并用 HOLE 批量分析孔径。已在安装了 HOLE 的 Ubuntu 环境中跑通。

## 环境

需要 Python 3.9 或更新版本。三个脚本应放在同一目录。只有批处理绘图需要 Matplotlib。

```bash
python3 -m pip install -r requirements.txt
```

批处理还需要 HOLE 的 `hole`、`sph_process` 和 `sos_triangle`。将它们加入 `PATH`，或者用 `--hole-bin` 指定可执行程序目录。脚本也会在 `~/hole2/exe` 查找。半径参数文件默认为 `~/hole2/rad/simple.rad`，可用 `--radius-file` 指定其他文件。

## 用法

在仓库目录运行以下命令。示例假定 `structures/` 中已有 `protein.pdb`。

```bash
# 统计目录中每个 PDB 的质心和 X、Y、Z 两端坐标
python3 pdb_geometry.py structures/

# 绕质量加权质心旋转，并把旋转结果放进同一输入目录
python3 pdb_rotate.py structures/protein.pdb --axis x --angle 180 \
  -o structures/protein_flipped.pdb

# 对目录内的原始和旋转后结构运行 HOLE，并叠加绘图
python3 hole_batch.py structures/
```

- `pdb_geometry.py` 在输入目录生成 `pdb_geometry.csv`。
- `pdb_rotate.py` 同步旋转原子和配体坐标，角度单位为度，正角遵循右手定则。已有同名输出时会报错。
- `hole_batch.py` 为每个 PDB 生成 INP、日志、TSV、球体和 VMD 文件，并在输入目录生成 `radius.png`。重复运行会更新同名批处理产物。

批处理默认沿 +Z 扫描，以蛋白质的质量加权质心作为 `CPOINT`，并从原子沿扫描方向的投影范围取 `LOWER` 和 `UPPER`。可用 `--cpoint`、`--cvect`、`--lower`、`--upper` 手动设置。纵轴范围默认根据扫描方向上的质心和曲线数据自动计算，也可用 `--ylim` 指定。

质心计算取第一个模型，按标准氨基酸和脚本列出的常见修饰残基识别蛋白质，同一原子有多个构象时取占有率最高的坐标。旋转脚本遇到 `ANISOU`、`SIGUIJ` 或 `SIGATM` 记录时会报错。

每个脚本都支持 `--help`。

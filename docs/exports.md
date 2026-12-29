# Litho Lab 仿真归档

在 Python 结果窗口点击「下载完整归档 ZIP」，在 MATLAB 结果窗口点击「完整 ZIP」。每次导出使用最近一次成功仿真的参数和数据，截面位置取当前光标。修改输入后请先重新运行。多次试验建议按工艺条件命名，例如 `NA090_D220_60s.zip`。脚本导出到同一路径会替换已有文件。

## 从哪里开始看

两版使用相同的归档文件名。可以先用表格软件打开 `depth.csv`，查看驻波、曝光和显影随深度的变化。需要定量分析时读取 `data.mat`，其中含所有深度的原始数组。颜色映射、显示时的降采样、界面上的四舍五入都不会应用于 MAT 数据。

| 文件 | 内容 |
|---|---|
| `data.mat` | 结构体 `data`，包括仿真配置、原始输入矩阵、二维和三维结果、光学中间量、坐标、求解器及本次计算耗时 |
| `fields.mat` | 结构体 `fields`，含权重最高的有效光源点在当前深度的复电场、空间像复电场、衍射频谱和 S/P 投影。并列时选列优先顺序的第一个点 |
| `manifest.json` | 版本 `LithoLab/2`、生成程序、标量参数、模型、实际网格、单位、当前显示量、截面和光源点编号。完整矩阵保存在 `data.params` |
| `sources.csv` | 每个有效光源点的掩膜面频率、归一化权重及未乘权重的入射偏振向量 |
| `films.csv` | 介质序号、折射率、消光系数、厚度。首尾介质的厚度不参与计算 |
| `zernike.csv` | Fringe 1–37 编号、径向阶、带符号的方位频率及系数（waves） |
| `rate_curve.csv` | 在剩余感光组分 m = 0 到 1 上等距采样 1001 点，按本次参数计算的溶解速率（nm/s） |
| `profile_x.csv`、`profile_y.csv` | 拟合成功时保存。按 CD 测量区间等距输出 51 个高度的左右壁位置、局部切线预测位置和宽度 cd_nm。mean_cd_nm 是对曲线积分得到的最终 CD。angle_height_nm 为角度测量高度，left_deg、right_deg 为该处相对基底的角度。ridge 为 1 表示胶线，0 表示开口。光源或光瞳视图导出时采用晶圆中心截线。 |
| `depth.csv` | 每个深度的光强最小值、均值、最大值，潜像、PEB、速率均值，到达时间有限的点占比及其时间均值，显影后保留比例 |
| 72 个 `.txt` | 24 个显示量各 3 份。三维数据保存 XY、XZ、YZ，二维数据保存 XY、X 剖面、Y 剖面。复量遵循视图定义，光瞳相位文件统一命名为 `pupil_angle_*.txt` |

`manifest.json` 中的 `parameters` 统一使用 Python 标量参数名。两版 `data.params` 保留各自脚本使用的命名，例如 `source_data` 与 `sourceData`。原始 TXT 的数值保留，文件路径、注释和文本排版不保存。Python 的 MAT 还保留 `settings_json`，MATLAB 的 MAT 还保留分阶段计时 `timing`。如果复用了缓存，`elapsed` 只计本次运行。

## 生成归档

命令行可直接运行 `uv run litho.py --output results/run01.zip`。加入 `--full` 使用原始采样，加入 `--until 60` 限时显影。脚本也可把已有结果写入 ZIP，无需再次进行完整仿真。两种语言的归档接口都按 **从 1 开始的 (x, y, z)** 定位，默认取最接近坐标原点的样本和中间深度。界面操作则使用当前选择的位置。

```python
from litho import Settings, simulate, export_zip

p = Settings()
r = simulate(p)
path = export_zip("results/run01.zip", p, r, "bulk", (48, 48, 18))
```

模块版分别从 `litholab.optics`、`litholab.process` 和 `litholab.export` 导入上述三个对象。请传入与结果配套的参数。MATLAB 可用 `[]` 代替截面编号选用默认值。

```matlab
p = LithoLab('defaults');
r = LithoLab('simulate',p);
path = LithoLab('exportzip',r,'bulk',[48 48 18],fullfile('results','run01.zip'));
```

## 读取和恢复复电场

以下代码在解压目录运行。两个版本都能用归档中的光学量在原始 N × N 网格上恢复任意有效光源点、任意已采样深度的复电场，不需要重新计算其他光源、膜系递推或显影。代码中的 1 指 `sources.csv` 第一行数据。读取归档内样例时，用 `fields.source_index` 和 `fields.z_index` 作为对应编号。

```python
from scipy.io import loadmat
from litho import ray_fields  # 模块版从 litholab.optics 导入

data = loadmat("data.mat", simplify_cells=True)["data"]
sample = loadmat("fields.mat", simplify_cells=True)["fields"]
first = ray_fields(data, source_index=1, z_index=1)
ez = first["bulk"][:, :, 2]
print(data["height"].shape, sample["z_nm"], abs(ez).max())
```

```matlab
load('data.mat','data')
load('fields.mat','fields')
first = LithoLab('fields',data,1,1);
Ez = first.bulk(:,:,3);
disp(max(abs(Ez(:))))
```

无偏振矢量照明时，`manifest.json` 中 `source_points` 是物理点数，`source_modes` 是其两倍。`sources.csv`、`source_rays` 和 MAT 的 Jones 矩阵按每点 X、Y 顺序成对排列，每行权重为该点的一半。`source_index` 选择其中一行。`fields.mat` 只保存一个态的示例。`jx, jy, jz` 是两个态在照明出瞳的分量均方根。

光源点之间非相干。每个点的 `fields.air` 和 `fields.bulk` 均按 (y, x, Ex/Ey/Ez) 排列，已经乘过权重的平方根。分别对各点与三个分量的模平方求和，再乘 `data.air_scale` 或 `data.bulk_scale`，可恢复空间像或该深度的胶内相对光强。不要重复乘权重，也不要把不同光源点的复振幅直接相加。`fields.sp` 为有效瞳点上的加权 S/P 分量，`fields.spectrum` 是该点斜入射下未加权的中心化掩膜频谱。计算使用完整网格逆变换，与加速算法可能有浮点舍入差。

## 数组索引和物理量

| data 字段 | 约定 |
|---|---|
| `x, y, z, mask_axis` | nm。X 向右，Y 向下，Z 自胶顶向下。掩膜两个方向均用 mask_axis。实际深度间隔为 z 中相邻点之差 |
| `source, source_axis, source_rays, jones, jx, jy, jz` | 光源归一化权重、归一化坐标、有效点表、2 × 2 偏振矩阵及偏振分量。MAT 的点序对应 MATLAB 的 `find(data.source>0)`。source_rays 的六列与 sources.csv 去掉 index 后一致 |
| `mask, mask_spectrum` | 振幅透过率、中心化未归一化 FFT。掩膜空间频率为 `frequency * params.mag` |
| `frequency, aperture, pupil_rays` | frequency 为晶圆面频率轴（1/nm）。aperture 是有效光瞳，pupil_rays 两列为有效点 fx、fy，行序同 `find(data.aperture)`。TXT 频率坐标换算为 1/μm |
| `jones_obj, jones_img` | 完整物方和像方旋转矩阵，顺序为 3 × 3 × 有效瞳点数 |
| `wave_zernike, wave_import, wavefront, wave_defocus, apodization, pupil` | 前两项之和为 wavefront（waves）。再加离焦，乘 2π 后作为复光瞳相位，振幅由 apodization 给出 |
| `interface_rs, interface_rp, interface_ts, interface_tp` | 单界面 Fresnel 复振幅。行对应有效瞳点，第 j 列对应介质 j → j+1 |
| `layer_theta, layer_kz, layer_alpha, layer_phase, layer_rs, layer_rp, layer_ts, layer_tp` | 行对应有效瞳点，列对应所有介质。依次为复折射角（rad）、纵向波矢（rad/nm）、轴向强度衰减系数（1/nm）、单程复传播因子、有效反射及透射复振幅 |
| `theta, kz, alpha, phase, rs, rp, ts, tp` | 目标胶层的相同量还原到 N × N 频率网格，光瞳外填零。P 偏振系数采用统一切向电场符号 |
| `air, bulk, latent, peb, rate, arrival, remaining, height` | 空间像、胶内光强、曝光后及烘烤后剩余浓度、显影速率（nm/s）、到达时间（s）、保留区域、胶厚（nm）。MAT 体数据均按 (y,x,z)，Python 内存和 NPZ 体数据按 (z,y,x) |

Python 的 NPZ 保持原有光源 `jones` 的行优先顺序和 (点,2,2) 形状。新增的 `source_rays`、`pupil_rays` 及关联的光瞳与膜系数据在两版都使用列优先点序。单点情况下 SciPy 的 `simplify_cells=True` 会去掉单元素轴，恢复函数已处理这种情况。

## 使用限制

- 限时显影保持截止条件，未到达的时间在 MAT 和 TXT 中为 `Inf`。某层没有有限到达时间时，`depth.csv` 的有限时间均值为 `NaN`。全量模式下有限时间占比可能为 1，当前时刻的保留比例仍可能非零。需要研究未来的到达时间时请勾选全量计算。
- 归档不展开所有光源点和深度的复场笛卡尔积。示例为 512 × 512 × 71、492 个光源点，单是胶内三分量复双精度场全展开就需要约 409 GiB。恢复其他点使用保存的光学量和一次所选点的衍射、传播计算。
- 导出会临时占用磁盘，建议为大网格预留数 GB。支持文件选择器的浏览器可用「ZIP 另存为…」直接流式写入。标准归档内的 MAT 使用 SciPy 可读的 Level 5 容器。MATLAB 单独保存 MAT 时仍使用 v7.3，归档内超大结构体接近 2 GiB 时也会改用 v7.3，此时需用 MATLAB `load` 或支持 MATLAB v7.3 的 HDF5 读取器。

### 一维线条的电场和频谱

无限线结果另存 `data.line_orders`，每行对应一个通过光瞳的衍射级次。16 列依次为光源编号、级次、晶圆侧 fx 和 fy（1/nm）、归一化掩膜傅里叶系数、加权像方 Ex/Ey/Ez、加权 S/P、目标层 θ、kz、ts、tp、rs、rp。前四列取实部。单光源 `fields.spectrum` 为未加权的系数向量，`fields.frequencies` 给出对应的二维频率。`fields.air` 和 `fields.bulk` 保持原有形状。光瞳图及 `mask_spectrum` 仍按显示网格导出，斜线的栅格预览频谱不参与一维成像。

### 无限密集孔

使用双向周期单元时，`data.cell_shape` 保存 [Ny, Nx]，`data.hole_orders` 与 `line_orders` 共用 16 列格式。第二列改为中心化单元频谱的零基行优先索引 q。X、Y 级次分别为 `mod(q,Nx)-Nx/2` 和 `floor(q/Nx)-Ny/2`。单光源复场可按同一接口重建。掩膜方向及物镜像差旋转角随参数保存在 `data.params` 中。

# Litho Lab · 计算光刻

从环形照明、周期线条掩模和矢量投影，一直模拟到多层膜内曝光、烘烤、显影和剩余胶厚。计算和数据保存在本机。

在 Wafer 侧设置像方 NA 和掩膜、晶圆共用的每轴点数 N。N 可为任意正整数，实际规模取决于内存。固定深度层数时，N 加倍会使体数据内存约增至四倍。掩膜步长为 `dx/mag`，晶圆步长为 `dx`。掩模和晶圆 X/Y 在每格中心采样，左右边界都不取。空间索引为 `(0:N-1)-(N-1)/2`，奇数 N 包含原点，偶数 N 的原点位于中央两点之间。FFT 频率索引仍为 `-floor(N/2):ceil(N/2)-1`。例如 N=512、dx=20 nm 时，晶圆坐标为 −5110 至 5110 nm。光源坐标和胶层上下表面保持原定义。

## OpenFrame 全透像面归一化

两版默认勾选「物镜 → OpenFrame 归一化」。参数 JSON 的 `open_frame` 控制开关，缺省时开启。对同一系统中振幅透过率恒为 1 的无图形掩模，每个光源模式只有零级衍射。相位在求模平方时抵消，零级的偏振变换保持场模长。直接计算像面参考强度 `clear_intensity = n₀ Σ wᵢ RCᵢ(0)²`，其中 wᵢ 为当前模式的实际强度权重。该过程不改变光源点的相对权重。

空间像、离焦扫描和胶内体像共除以这一标量，保留胶内反射、吸收和驻波。曝光使用处理后的体像。导入的工艺截面不再缩放。体像目标峰值为独立的二次缩放选项，单独验证 OpenFrame 时保持为 0。

使用 365.3 nm 标量 240 点算例，441 个有效光源点的参考强度为 1.0376538623。开启后空间像峰值为 1.142957，体像峰值为 1.010261，最大显影速率为 75.51149 nm/s。下文历史绝对强度基准及其 CSV 使用关闭 OpenFrame 的结果，复核脚本显式关闭该开关。

## 显影后轮廓拟合

运行模拟后，在第 12 步「剩余胶厚 · 轮廓拟合」使用正交剖面模式。点击俯视图或移动 X、Y 滑块，选择胶线或开口。两个截面分别沿 X 和 Y 测量。斜线的截面宽度取决于切线方向，测量线宽时应让截面垂直于线条。沿无限长线条的方向没有完整侧壁。

- 以基底为高度零点、原始胶厚为 D。光标处胶厚达到 50% D 时选择胶线，否则选择开口。在半高交点之间定位当前特征，避开相邻周期。
- 从半高交点沿各侧单调段取样，用保形分段三次 Hermite 插值（PCHIP）拟合横坐标 x(h)。绿线显示测量区间。在 5%–15% D 内对右壁与左壁的横坐标差积分，再除以区间高度得到最终 CD（nm）。
- 圆点对应 10% D。左右侧壁角分别使用此处局部导数计算，取相对基底的锐角 atan2(1, |dx/dh|)，垂直为 90°。
- Python 在 Wafer 侧、MATLAB 在「Wafer 侧 → 轮廓测量」调整高度后点击运行。脚本和 JSON 使用 `cd_low_pct`、`cd_high_pct`、`angle_pct`，以百分数输入，默认 5、15、10。旧 JSON 自动补齐默认值。角度位置可独立设置，所有高度都在 0–100% 内，CD 下限须小于上限。
- 缺少完整双侧交点时不报告拟合值。此方法基于单值胶厚，无法解析倒扣、悬空或埋藏空洞。陡壁测量受横向步长限制，建议减小 dx 检查收敛。拟合不改变显影结果。

Python 可用 `from litholab.process import fit_profile`，调用 `fit_profile(x, height, index, thickness, cd_low_pct=5, cd_high_pct=15, angle_pct=10)`。返回结果中的 `mean_cd` 和 `angles` 为最终 CD 和左右侧壁角，无法测量时返回 `None`。

从胶厚视图导出完整 ZIP，每个拟合成功的截面会增加一个 `profile_x.csv` 或 `profile_y.csv` 文件。

## 保存参数与复现实验

- Python 桌面和网页版在「工艺参数」下点击「导出 JSON」。点击「导入 JSON」并选择文件后默认自动运行。取消「导入后运行」可先核对或修改参数。
- MATLAB 在左侧「仿真条件」下方、光源等选项卡上方点击「导入 JSON」或「导出 JSON」。默认勾选「导入后运行」，取消勾选可仅恢复参数。顶部「仿真参数」菜单也保留相同功能。

两版共用 `LithoLab/settings/1` 格式。导出读取当前表单，包含尚未运行的修改、隐藏选项、光源和掩膜矩阵、自定义矩形、像差矩阵及 37 项系数、膜层表、曝光、烘烤和显影设置。TXT 数值嵌入文件，换电脑无需原 TXT。MATLAB 的 `dense` 和 `use_mex` 单独保存在 `matlab` 中，Python 保留这两个选项供回传。仅导入时右侧仍是上次运行结果。完整结果另存 MAT 或 ZIP，ZIP 中的 `manifest.json` 仅供查阅。

## 选择成像模型

在「光源 → 成像模型」选择 Vector SPK（默认）、Vector SP 或 Abbe 标量，再运行仿真。脚本中用 Python 的 `Settings(imaging="scalar")` 或 MATLAB 的 `p.imaging='scalar'`，改为 `vector` 即可恢复矢量模型。

Abbe 标量对每个光源点分别计算掩模衍射谱，乘以光阑和包含像差、离焦的相位光瞳，逆变换求模平方，最后按光源权重非相干累加。三个模型统一采用振幅变迹 `sqrt(cos(θ物) / cos(θ像))`。旧版标量使用单位振幅，导入旧参数重算时结果可能变化。偏振角、Jones 矩阵和 SPK/SP 选择均不影响标量结果。两模型沿用同样的介质强度尺度，不按峰值归一化。

胶内场在标量模式下采用场及其法向导数连续的界面条件，以纵向波数为导纳计算单组系数，保留多层反射、吸收和驻波。该近似与非磁性介质的 TE 公式相同，不是两种偏振的平均。显影算法不变。

标量 GUI 隐藏偏振专属结果。为兼容旧归档，导出的三分量复场仅第一通道存放标量场，另外两通道为零。Jones 矩阵以单位矩阵占位，S/P 系数字段保存同一组标量系数。模型记录在 `data.params.imaging` 中。


## 线条方向、孔阵列与像差旋转

Python 与 MATLAB 默认使用无限长密集线。线长 `length=0` 启用一维成像，`rotation=0°` 沿 X 延伸，`90°` 沿 Y 延伸，也可指定斜角。密集线的重复数 `periods=0` 表示沿法向每隔 `pitch` 铺满视场。输入正整数可限制线条数。孤立线只保留一条。二维孔、矩形组合和 TXT 掩模仍走二维路径。掩膜页可直接选 X 水平或 Y 垂直，或输入任意方向角。

密集孔默认沿两个方向无限重复。重复数 X（Python `count_x`，MATLAB `countX`）和 Y（`periods`）各自用 0 表示无限，正整数表示指定列数或行数。两项填 3 可恢复旧版 3 × 3 阵列。双向无限且两个周期均不超过掩膜视场时，在一个周期单元内做二维 FFT，按实际衍射级次成像。部分方向限制数量或周期大于视场时，对视场内的掩膜栅格做二维计算，需留意 FFT 边界。

物镜页的像差旋转（Python `wave_rotation`，MATLAB `waveRotation`）使用角度制，默认 0°。Zernike 37 项与 TXT 波前一起绕光瞳中心旋转。正角度从 +X 转向 +Y，在 Y 向下的预览中为顺时针。掩膜角度、偏振和离焦量保持独立。

正线长会切换到有限线段的二维成像。要复现历史三线算例，请设置 `length=8000`、`periods=3`，并选原始采样。

## MATLAB 版

MATLAB 工作台默认保留在普通 `close all` 之后。使用 `app = LithoLab();` 启动后可用 `close(app)` 单独关闭。在支持 `backgroundPool` 的 MATLAB 中，预览和仿真在后台执行，命令行可继续使用。

下载 [LithoLab.m](matlab/LithoLab.m)，将 MATLAB 当前目录切换到文件所在目录，输入 `LithoLab` 即可打开中文 GUI。支持圆形与环形照明、TXT 光源及掩膜导入、X/Y/S/P 偏振、六类掩膜、37 项 Zernike 像差、限时显影、三视图和 MAT 导出。另有可选的 C++ MEX 显影加速。

[MATLAB 使用说明与测试](matlab/README.md) · [三视图截图](docs/matlab-preview.png)

## Python 版 · 独立桌面窗口

Windows 用户安装 [uv](https://docs.astral.sh/uv/) 后，将 [LithoLab.cmd](standalone/LithoLab.cmd) 和 [litho.py](standalone/litho.py) 放在同一目录，双击 `LithoLab.cmd`。首次启动需联网下载 Python 和 Qt 等依赖。启动器需要 uv，尚未打包成独立 EXE。

Windows、macOS 和 Linux 也可只下载 `litho.py`，在文件所在目录运行

```bash
uv run --with "PySide6>=6.7,<7" litho.py --desktop
```

如果当前 Python 环境已安装计算依赖和 PySide6，可运行 `python litho.py --desktop` 或在仓库根目录运行 `python -m litholab --desktop`。Qt WebEngine 在独立窗口中加载本机界面，沿用网页版本的仿真、三视图和导出功能。下载文件时会弹出保存对话框。关闭窗口会停止本地服务，未保存的结果将丢失。桌面模式和浏览器模式的仿真数据互相独立。

## Python 版 · 浏览器和命令行

下载 [standalone/litho.py](standalone/litho.py)，在文件所在目录运行

```bash
uv run litho.py
```

需要先安装 [uv](https://docs.astral.sh/uv/getting-started/installation/)。首次启动会下载依赖。程序会打开浏览器，关闭服务请在终端按 Ctrl+C。如果没有自动打开，请访问终端显示的本地地址。

使用已有的 Python 3.10–3.13 也可以直接在 IDE 中调试。推荐 64 位 Python 3.12。Windows x64 可使用 scikit-fmm 的预编译轮子，Linux/macOS 从源码安装时需要 C/C++ 编译器及 Python 开发头文件。

```bash
python -m pip install "numpy>=1.26" "scipy>=1.12" "scikit-fmm>=2023.4.2"
python litho.py
```

单文件内可以直接在 `Jones_Polar_ex`、`film_stack`、`aerial_bulk` 和 `simulate` 设断点。需要避免 GUI 工作线程时，可用下面的命令在主线程运行并导出。

```bash
uv run litho.py --output results/run01.zip
uv run litho.py --output preview.npz
uv run litho.py --full --output full.npz
uv run litho.py --full --until 60 --output limited.mat
```

## 界面与结果

![计算光刻工作台的胶内光强与纵向截面](docs/preview.png)

默认自动运行快速预览。切换左侧四组参数，调整后点击「更新」。光源与掩膜缩略图会提前更新，主图保留上次成功运行的结果。「恢复默认」重置全部预览参数。

| 参数页 | 功能 |
|---|---|
| 光源 | 圆形、环形、TXT 权重矩阵，无偏振、X/Y/S/P 偏振或任意线偏振角。图中箭头为偏振在 XY 面的投影 |
| [掩膜](docs/python-mask.png) | 一维密集线与孤立线、二维孤立孔与密集孔、自定义矩形组合和 TXT 振幅矩阵。支持参数化图形旋转、偏移、椭圆孔和明暗反转 |
| [物镜](docs/python-surface.png) | 倍率、离焦量、Fringe Z1–Z37 像差。系数为波长数，未作 RMS 归一化，瞳函数乘以 exp(2πiW) |
| Wafer 侧 | 像方 NA、采样网格、目标胶层、多层膜系、剂量、扩散长度及显影速率模型 |

- 共 12 个环节、25 个显示量。点击 XY 图选取 X、Y 截线，点击 XZ、YZ 图切换深度，或拖动滑块。二维数据展示双向剖面。右上角可切换双角度曲面，绘制当前 XY 平面在 −42° 和 48° 方位下的形状。曲面最多每轴采样 73 点，数值比较请使用原始导出。
- 掩膜面尺寸以 nm 表示，其他实空间图使用晶圆面坐标。图的列是 X，行是 Y，Y 向下增大，深度 Z 也向下增大。
- GUI 默认不勾选「计算全胶到达时间场」，脚本和命令行保留全量默认值。勾选后可复用到达时间场。未勾选时会按指定秒数限制快速行进法的传播范围。未到达位置显示为灰色，导出为正无穷。更改截止时间会重算显影。胶厚按剩余体素计数。
- 导出 NPZ 保留原始复数和双精度数组，体数据按 (z, y, x) 排列。导出 MAT 可在 MATLAB 中用 `load('litho.mat')` 打开，体数据在 `data` 中按 (y, x, z) 排列。参数保存在 `data.settings_json` 中，使用 `jsondecode` 读取。原始网格文件约 0.8 GB，建议预留数 GB 空闲内存及磁盘空间。

### 完整归档 ZIP

Python 点击「下载完整归档 ZIP」，MATLAB 点击「完整 ZIP」。每个包有 83 份文件，包含完整仿真结构体 `data.mat`、一组可直接查看的复电场 `fields.mat`、5 张 CSV 表、75 份 TXT 与参数清单 `manifest.json`。Python 的「ZIP 另存为…」支持指定路径和流式写入。

解压后可先打开 `depth.csv` 检查各深度的驻波与保留比例。两版均保存每个界面的 Fresnel 系数、所有膜层的有效系数、完整偏振旋转矩阵、分项波前及原始输入矩阵。利用这些数据可以恢复任意有效光源点、任意已采样深度的 Ex、Ey、Ez 复数分量。详见[归档字段、单位与复电场恢复示例](docs/exports.md)。

### 指定路径保存 MAT 结构体

在支持文件保存对话框的本地 Chrome 或 Edge 中，结果区的「MAT 另存为…」可指定目录和文件名。其他浏览器请用顶部「导出 MAT」并在浏览器设置中启用下载前询问位置。保存最近一次成功仿真的完整结果，修改参数后需重新运行才能导出新结果。

单文件版可运行 `uv run litho.py --output "results/run01.mat"`。已有结果可直接保存，不需要重算。请传入该次仿真的参数，避免参数与结果不一致。

```python
from litho import Settings, simulate, export_mat

p = Settings()
result = simulate(p)
path = export_mat("results/run01.mat", p, result)
```

模块版从 `litholab.export` 导入 `export_mat`。函数会创建父目录，省略扩展名时补上 .mat，同名文件会被替换。MATLAB 中可用 `s = load('results/run01.mat','data');` 读取，参数为 `s.data.params`，胶内光强为 `s.data.bulk`，同时保留原有 JSON 字段。

### 导出 TXT

在结果窗口选择显示量和截线，点击「导出当前 TXT」。二维显示量可选 XY 矩阵、X 或 Y 剖面，三维显示量可选 XY、XZ、YZ。双角度曲面共用原始 XY 网格。完整 ZIP 会同时导出所有显示量。光源、光瞳和实空间各使用自己的网格，同类沿用当前截线，其余取中心，所有体数据使用同一深度。

每份文件第一行以 `#` 开头，记录数值单位、坐标起点、步长与截面位置。文件名中第一个轴对应列，第二个轴对应行，单条剖面写成一行。用 `numpy.loadtxt` 可直接读取。导出的是最近成功计算的显示量，复数按图中振幅、相位或实部保存。两版 TXT 均将限时未到达点记为 Inf。完整复数及全部深度请用 MAT 或 NPZ。

### 三处变迹矩阵的 A/B 对照

**无偏振矢量照明**　在光源栏选择矢量模型和「无偏振」。Python 用 `Settings(polarization="unpolarized")`，MATLAB 用 `p.polarization='unpolarized'`。每个光源点用互不相干的 X、Y 两个入射态表示，各分配该点权重的一半。两路各自经过三次变迹、像差和膜系传播，保留全局 Ez。空间像和胶内体像均取 `(I_X + I_Y)/2`，再进行一次曝光、烘烤和显影。标量模型忽略偏振设置。

光源图隐藏方向箭头，分量图显示两态的均方根。物理光源点数不变，`source_rays` 中每点对应连续两行，先 X 后 Y。单独恢复的复场只属于其中一个偏振态，重建总强度时对全部行的加权场取模平方后求和。

在「光源 → 成像模型」选择 A · SPK（默认）或 B · SP，运行模拟后比较第 05 步的胶面空间像和离焦扫描。参数沿用 `ez_mode`，MAT 文件中查看 `data.params.ez_mode`。

两版仅改变照明出瞳、物镜入瞳、物镜出瞳的偏振矩阵构造。设 R 为完整 SPK 出瞳旋转，Q = diag(1,1,0)。A 使用 R，B 使用 RQ，以 3×3 形式存储两个横向通道。入瞳分别使用相应物方矩阵的转置。出瞳第三行的前两项仍为 −u、−v，保留像方全局 Ez。两版均累加 Ex、Ey、Ez 三分量光强，使用相同的几何方向余弦、振幅变迹、离焦和膜系公式，无峰值归一化。

MAT 和 NPZ 中 `jones_ill` 对应 `source_rays`，`jones_obj` 和 `jones_img` 对应 `pupil_rays`。三个数组均按 3×3×光线数保存。物镜入瞳实际使用 `jones_obj` 各页的转置。周期级次路径按实际衍射方向另算矩阵，归档的物镜矩阵为采样光瞳上的诊断值。

MATLAB 在 matlab 目录运行 [compareEz](matlab/compareEz.m) 可直接查看 A、B 和差值图。运行 `r=compareEz(p)` 使用自定义参数获取两套完整结果。单文件版本也可直接设置 `p.ez_mode='B'`，Python 使用 `Settings(ez_mode="B")`。默认对照算例使用快速预览的二维孤立孔、100 nm 离焦和三层折射率均为 1 的无损介质。可在相同的 z 采样位置对比 B 的 `air3d` 和 `bulk`。

### 胶内体像为何可能大于 1

`bulk` 是供曝光模型使用的相对电场强度，计算式为 `|n+iκ| Σⱼ wⱼ (|Exⱼ|²+|Eyⱼ|²+|Ezⱼ|²)`。此处电场未计权，代码把 √wⱼ 乘入各光源的电场。每个光源点内部先相干叠加前后向波与各衍射级次，再按光源点累加强度。局部值可以大于 1。判断能量守恒要比较法向平均坡印廷通量并计入吸收。复折射率模长是当前曝光模型的尺度约定，不能直接当作净通量转换系数。

快速预览参数下，默认密集线峰值约 0.5232。仅改为全 1 的 TXT 掩模，胶面强度为 1.03660746。将胶层下方全部换成同折射率的半无限基底以消除反射，胶面强度为 0.97732908。将光源改为轴上单点、膜系改为无损空气 / n=1.5 的半波厚度薄膜 / 空气，胶面、中面、底面解析强度分别为 1.5、2/3、1.5。

均匀二维掩模使用精确光源频率的零级平面波，归档键为 `uniform_orders`。旧版对斜入射平面波做有限窗口 FFT，频率不在网格上时，频谱泄漏和光瞳截断会产生虚假横向起伏。一般非均匀二维光栅图仍使用有限窗口 FFT，建议固定 dx 增大视场，对比中心区域的收敛性。程序不按峰值缩放，也不把超过 1 的强度裁为 1。

### 显影加速

显影从首层采样中心同时开始。当 X 或 Y 方向的全部速率截面逐点相等时，该方向的相邻点不会更早到达。程序只求解一个重复截面，再恢复完整网格。无容差匹配、降采样或求解器切换。MATLAB 分组行进算法对一般图案还用位置标记去除重复活动点，通常额外使用每个带边界体素 4 字节。

以下为旧版含端点采样下对比提交 `9dbf5d2` 的显影阶段耗时（秒）。使用快速预览参数，改为 N=160、Ns=5、dz=10 nm，71 层。复用速率场，计入轮廓计算，三次取中位数。各组到达时间、剩余胶和胶厚与各自旧版逐点一致。

| 实现 | 图案 | 60 s 限时，优化前 → 后 | 全量，优化前 → 后 |
|---|---|---|---|
| MATLAB FIM（Octave） | 密集线 | 0.635 → 0.025 | 1.358 → 0.033 |
| MATLAB FIM（Octave） | 孤立孔 | 0.055 → 0.038 | 1.549 → 1.353 |
| Python scikit-fmm | 密集线 | 0.418 → 0.012 | 0.722 → 0.010 |

### 显影速率模型

在 Wafer 侧选择模型，脚本使用 `Settings(model="MACK")`。记 m 为限制在 [0,1] 的烘烤后剩余浓度，x = 1 − m，n 为反应指数，h 为缺口指数，c 为阈值。定义 A(q) = (q+1)/(q−1) · (1−c)^q，G(q) = (1+A(q)) x^q / (A(q)+x^q)。

| 模型 | 速率（nm/s） |
|---|---|
| MACK | Rmax G(n) + Rmin，要求 n > 1 |
| ENHANCED MACK | Rbase (1 + k_enh x^n) / (1 + k_inh m^inhibition) |
| NORCH | Rmax x^n G(h) + Rmin |
| ENHANCED NORCH | Rmax x^n G(h) + Rmin S^x (1 − G(h))²，默认 |

沿用指定的 NORCH 拼写表示缺口模型，普通版采用常量基线。ENHANCED NORCH 在 m=0 时背景项为零，速率为 Rmax，在 m=1 时速率为 Rmin。ENHANCED MACK 的示例参数 Rbase=1、k_enh=114.6、k_inh=1/0.036−1、抑制指数=2，使两个端点分别为 0.036 和 115.6 nm/s。新模型参数未针对实际材料拟合，定量使用前应以显影速率曲线标定。

### 导入矩阵

在「物镜」导入[像差 TXT 方阵](matlab/examples/wave.txt)，数值单位为 waves。边长由文件自动识别，列沿 X 向右，行沿 Y 向下，两轴按开区间 (−1, 1) 等分网格的中心定位，最外半格沿用最近边值。程序在单位圆内双线性插值，1 × 1 表示常量。总波前为方阵插值与 Fringe Z1–Z37 之和。仅使用文件时请清零 Z 系数，移除方阵会保留 Z 系数。 Python 脚本中可用 `Settings(wave_data=read_matrix(text))`。

光源和掩膜选择 TXT 模式后可上传文件或直接粘贴。每行列数一致，支持空格、Tab、逗号、分号分隔及 #、% 注释。按矩阵行从上到下、列从左到右排列。GUI 单个文件限 128 MiB，整个参数请求限 512 MiB。

- [光源样例](matlab/examples/source.txt) 使用非负方阵，横纵坐标均取 (−1, 1) 内的格心。只取单位圆内的正权重，归一化后按光强非相干叠加。矩阵边长独立于 Ns。S 偏振为切向，P 为径向，中心点分别取 Y 与 X 方向。
- [掩膜样例](matlab/examples/mask.txt) 使用 0 到 1 的振幅透过率，可为矩形矩阵。最近邻重采样后覆盖整个掩膜视场。自定义矩形模式每行输入中心 X、中心 Y、宽、高、振幅，后续图元覆盖先前图元。

### 采样与输出

修改参数时，光源、掩膜和物镜预览会自动刷新，完整仿真结果保留到下次运行成功。物镜页显示含离焦的波前和光瞳振幅。膜层表旁的色带按当前膜系折射率实部的范围着色，蓝色越深表示实部越大，橙框标出目标胶层。各层高度与设置的厚度成正比。厚度为零的入射介质和衬底保留在表格中，不占图中高度。

仿真时可点击「中止仿真」，上一次成功的结果会保留。程序在进度更新时检查中止请求，正在执行的 FFT 或显影求解可能需要先完成。

**3D 空间像** 在第 05 步选择离焦扫描，可查看 XY、XZ、YZ 截面。取目标胶层厚度 D 和深度步长 dz，等分成 `K=max(2,ceil(D/dz))` 格，取 `z=(j+0.5)D/K`，j 从 0 到 K−1。每层等效离焦量 `air_defocus = defocus + z`（nm）。例如胶厚 700 nm、步长 10 nm、初始离焦 −350 nm 对应从 −345 到 +345 nm 的 70 层扫描。

对每个光源点，给胶面光瞳乘以 `exp(2πi n₀ z (1−cosθ)/λ)`，再对三分量求光强并按光源权重累加。这里 n₀ 为入射介质折射率。完整体数据 `air3d` 在 Python 中按 Z、Y、X 排列，在 MATLAB 中按 Y、X、Z 排列。`air` 单独显示设定离焦下的二维空间像。胶内体像 `bulk` 与 `air3d` 共用中心坐标 `z`，不含胶面和胶底。显影首层中心到达时间为零。不再另算或导出胶层边界。剩余胶厚为未显影点数乘以 z 间距。CD 和侧壁角的百分比高度从底部向上量取，以最后一个 z 值为基准。700 nm 胶厚、2.5 nm 间距时，z 为 1.25 至 698.75 nm，10% 高度为 69.875 nm。

胶层深度区间数、PEB 扩散长度与深度步长的比值、膜层数均无固定上限。深度步长大于胶厚时保留两层胶内采样。界面估算主要体数据时，每个中心体素计 49 字节，另计表面光学数据。实际峰值还取决于光源、缓存及中间数组。

![物镜实时预览](docs/objective-live.png) ![膜层表与折射率色带](docs/film-stack.png)

光源栏勾选按外环采样（`sigma_grid=true`）时，圆形和环形照明的两轴使用 `linspace(-σₒ, σₒ, Ns)（含两端点）`，环形仍按内环半径剔除中心点。外环为零时仅计算轴上单点。TXT 保持原坐标。旧 JSON 默认关闭该选项。

光源网格 `Ns` 为每轴采样点数，支持任意正整数。圆形和环形光源默认按 `linspace(-1,1,Ns)` 采样（含两端点），偶数网格不含原点，`Ns=1` 仅采原点。有效光源点数由照明范围决定，若无有效点请调整 Ns 或 σ。增大 Ns 会增加计算时间和内存需求。TXT 光源使用导入方阵边长。

| 预设 | N × N | 光源采样 Ns | dx | dz | 默认胶层切片数 |
|---|---|---|---|---|---|
| 快速预览 | 96 × 96 | 9 | 40 nm | 20 nm | 35 |
| 原始采样 / `--full` | 512 × 512 | 41 | 20 nm | 10 nm | 70 |

两档的视场和光源采样均有差异。预览用于调参，定量比较请固定网格并检查采样收敛。自定义 dz 不能整除膜厚时，均匀细分到能覆盖两面的最小区间数。FFT 隐含周期边界，需留出足够大的空白区域。

```python
import json
import numpy as np

with np.load("preview.npz") as data:
    params = json.loads(str(data["settings"]))
    print(params["films"], data["bulk"].shape)
    # 体数据按 [z, y, x] 排列。x 为晶圆面横向坐标，y 使用相同向量。
    print(data["z"], data["height"].max())
```

主要键包括 `source, jones, jx, jy, jz, mask, wavefront, pupil, jones_zx, theta, ts, tp, rs, rp, phase, alpha, air, air3d, air_defocus, bulk, latent, peb, rate, arrival, remaining, height`。频率轴 `frequency` 以 nm⁻¹ 表示，GUI 上换算成 μm⁻¹。长度单位 nm，显影速率 nm/s，时间 s，剂量按 mJ/cm² 输入，C 使用匹配的倒数单位。光强沿用原稿的相对标度。

## 光学和工艺约定

1. `Jones_Polar_ex(FX, FY, wavelength, n)` 返回形状为 `(..., 3, 3)` 的实旋转矩阵。逐项等于原稿的 Ill_ex。用 1/(1+cos θ) 消除轴上奇点。入瞳使用转置，出瞳使用正向旋转。物方介质为空气，像方入射介质取膜系第一行。保留原稿的 RC 变迹、离焦相位、三分量投影和非相干光源加权叠加。
2. 膜系按光传播方向排列，每行是 n、消光系数 κ、厚度 d。首尾介质为半无限，厚度忽略。目标胶层 m 从 1 开始，默认为 2。模型采用各向同性、无增益的平面相干膜，入射介质无吸收。折射率 N = n + iκ，正向场为 exp(i k_z z)，取 Im(k_z) ≥ 0 的分支。吸收层的偏振投影也使用复折射角。若恰好落在中间层临界角，行波分解奇异，程序会提示调整采样。
3. `E_trans_coeff_eff(pol, theta, n, k, d, m, wavelength)` 接受弧度入射角，返回目标层顶面的前向场 t、底面向下看的有效反射系数 r、单程传播因子 a 和复角 Θ。传入 `return_alpha=True` 额外返回轴向强度衰减系数 α_z = 2 Im(k_z)。a 包含相位，|a|² = exp(−α_z d)，与原稿中反射项的 a² 一致。材料本征吸收系数为 4πκ/λ，倏逝波的轴向衰减不一定代表能量吸收。调用 `film_stack` 可获取每一层的结果，数组第 0 维为膜层。
4. s、p 分别由基底向上递推有效反射，再向下递推前向振幅，包含多次往返。rₚ 按同一切向电场方向定义，与常见反射 p 基矢的符号相反，已在反射场重建时处理。|t|² 本身通常不等于功率透射率。
5. 曝光后浓度为 exp(−C·dose·I_bulk)。PEB 使用三维可分离高斯滤波、对称边界、各轴截断半径 ceil(3σ)。显影速率按所选模型计算。使用 scikit-fmm 一阶快速行进法，首层中心到达时间为零。到达时间大于显影时间的位置保留光刻胶。剩余胶厚按每列保留体素数乘以实际深度间隔计算，若有悬垂或空腔应直接查看三维 `remaining`。

原稿来自 OCR，两个缺失函数按上述约定重建。原稿采用实角的部分胶内基矢在这里改用复角，环形光源边界加了浮点容差，显影采用标准一阶 FMM。原稿中未调用的演示数据、侧壁高斯过程拟合和未使用的工艺窗口变量没有纳入主流程。未获得完整 MATLAB 基准结果，未验证与原软件逐像素一致。

## 源码开发与验证

```bash
python -m pip install -r requirements.txt
python -m litholab
python build.py
python -m unittest discover -v
```

光学计算见 [optics.py](litholab/optics.py)，工艺模型见 [process.py](litholab/process.py)，导出见 [export.py](litholab/export.py)，GUI 在 [ui.html](litholab/ui.html) 和 [本地服务](litholab/__main__.py)。修改后运行 `python build.py` 重新生成独立版，避免直接改生成文件导致两份代码漂移。

```python
from dataclasses import replace
from litholab.optics import Settings
from litholab.process import simulate

p = Settings(defocus=100)
result = simulate(p)
later = simulate(replace(p, seconds=90), previous=(p, result))
```

一维线条沿法向做 FFT 和逆 FFT，逐光源保留二维入射方向，在实际衍射级次上计算 Jones 变换、像差和膜层响应。光强沿线不变，按旋转角投影回原网格。

二维路径中，可分离掩膜按唯一的光源横纵坐标复用一维 FFT，其余掩膜逐点执行二维 FFT，光瞳仅计算有效频点。若单轴场频率最高阶次为 K，强度最高为 2K，故在至少 4K+1 点上分批逆变换并累加强度，再一次性傅里叶插值回原网格。可用 `aerial_bulk(p, dense=True)` 对比完整尺寸的逆 FFT。GUI 调整曝光或工艺参数会复用光学结果，全量模式下只改显影时间时还会复用到达时间场。

用与 MATLAB 版相同的 TXT 样例进行批处理，Z7 和 Z9 分别设置为 0.08、0.05 波长。独立脚本可将下方两个模块导入改为 `from litho import Settings, read_matrix, simulate, Zernike37`。

```python
from pathlib import Path
from litholab.optics import Settings, read_matrix, Zernike37
from litholab.process import simulate

samples = Path("matlab/examples")
coeff = [0.0] * 37
coeff[6], coeff[8] = 0.08, 0.05
p = Settings(
    source_type="txt", source_data=read_matrix((samples / "source.txt").read_text()),
    mask_type="txt", mask_data=read_matrix((samples / "mask.txt").read_text()),
    polarization="s", zernike=coeff, seconds=60, full_development=False,
)
result = simulate(p)
print(result["height"].max(), Zernike37(0.2, 0.3, coeff))
```

`source_type` 可选 `annular, circular, txt`，`polarization` 可选 `x, y, s, p, linear`，`mask_type` 可选 `denseLines, isolatedLine, denseHoles, isolatedHole, custom, txt`。Python 参数使用下划线，如 `pitch_x, count_x, hole_x, hole_y, offset_x, offset_y`。线宽 `cd=0` 表示半周期。两种实现共用[物理约定和参数含义](matlab/README.md)。

在旧版含端点的 512 × 512 × 71 网格下，60 s 限时计算与全量计算的剩余胶区域逐体素一致，最大胶厚差约 0.179 nm。使用上述 TXT 示例及偏振、像差条件对照 GNU Octave 运行的 MATLAB 版，胶内光强最大绝对差约 1.8 × 10⁻¹⁵。

测试覆盖 TXT 权重、六种掩膜、37 项像差、限时显影、MAT 导出、Ill_ex 矩阵、Fresnel 单界面、布儒斯特角、全反射、四分之一波膜、能量守恒、吸收、频谱分解、全尺寸逆 FFT 对照、曝光与显影解析解、缓存切换和单文件同步。

## 参数依赖与增量更新

首次用「全量运行」建立结果。此后「更新」与上一次成功仿真的参数比较，合并所有变动影响的模块。没有有效变化时复用结果。「全量运行」可用于独立复核。输入预览图旁的色标对应各自的数值范围。

| 修改项 | 重新计算范围 |
| --- | --- |
| 光源、掩膜图形（含掩膜 CD）、物镜像差 | 更新相应输入，从空间像和胶内光强继续向下计算 |
| 仅改变胶层下方的膜层折射率 | 保留空间像，从胶内光强继续计算 |
| 剂量或曝光常数 C | 曝光 → 烘烤 → 显影速率 → 到达时间 → 剩余胶厚 → 轮廓测量 |
| 扩散长度 | 从烘烤开始及后续各步 |
| 显影模型或当前模型使用的速率参数 | 从显影速率开始及后续各步 |
| 切换全胶到达时间场，或限时模式下修改显影时间 | 到达时间、剩余胶厚、轮廓测量 |
| 已有全胶到达时间场，仅改变显影时间 | 剩余胶厚、轮廓测量 |
| CD 取平均区间或侧壁角测量高度 | 仅在查看或导出轮廓时更新测量，复用剩余胶厚 |

按模块复用，傅里叶成像和扩散可能影响整个视场，因此不按局部像素截取计算。查询具体两组参数的依赖计划可用 Python 的 `litholab.process.update_plan(old, p)` 或 MATLAB 的 `LithoLab('updateplan', old, p)`。返回值中为真的模块需要更新。

## 放大查看

Python 在结果区点击「放大主图」，或右键单击预览图、膜层、主图或剖面图。滚轮围绕鼠标位置缩放，按住拖动平移，双击复位，Esc 关闭。原图仍可单击选择截面。

MATLAB 在「放大查看」菜单选择图像，在独立窗口使用「放大」「缩小」「平移」「复位」。两版查看的都是打开时的图像快照，参数更新后请重新打开。放大不增加频率采样点，不改变仿真和导出数据。

## 365.3 nm 标量空间像、体像与显影速率复核

导入 [240 点参数](examples/scalar-air-365nm.json)，或查看[三项峰值与独立计算的对照](docs/scalar-air-365nm.md)。在项目根目录运行 `python -m tests.audit_scalar_air`，或在 MATLAB 的 `matlab` 目录运行 `stats=checkScalarAir()`。这些检查不改变仿真值。

## 640 点半格和端点采样对照

[441 点标量预设](examples/slitho-365nm-scalar-441.json) 使用 ±1 光源网格，胶内步长和横向步长均为 2.5 nm。[采样验证报告](docs/sampling-640.md) 对比单端、双端和半格采样，并单独核对从 280×640 半格 PEB 切换到 281×641 显影速率节点的影响。

## 365.3 nm 密集暗线复核

两版均可导入[参数 JSON](examples/slitho-365nm.json)。采用 Vector SPK 无偏振、圆形照明 σ=0.6、NA=0.65、掩模周期 6400 nm、暗线宽 3200 nm、4 倍缩小。晶圆横向 640 点，胶内 280 个深度点，步长均为 2.5 nm。

关闭 OpenFrame 后，Ns=41 时，默认 ±1 采样得到 441 个有效点，胶内峰值为 1.052941（深度 8.75 nm）。选 ±σₒ 后得到 1257 个有效点，胶内峰值为 1.052623（深度 11.25 nm）。两者均排除物理边界，仍高于 S-Litho 参考峰值 1.0137。

### RC 与膜系复核

在仓库根目录运行 `python -m tests.audit_rc`。脚本专用于上述 50% 占空比、四层膜、无偏振工况。复用光源和 Jones 计算，对 0、±1、±3 级组成的场独立求和。分别联立三个界面的切向电场和磁场连续条件，核对 S/P 递推解。全周期平均后，胶顶和胶底轴向净能流之差 0.18974504 与胶内吸收积分一致。

物镜振幅使用辐射修正因子 RC = √(cos θ物 / cos θ像)。在本例两侧均为空气的约定下，各级次满足 RC² cos θ像 = cos θ物。脚本的照明权重、RC 次数、折射率、能流及光源边界采样对照仅用于诊断。轴向净能流和与材料吸收相关的电场模平方是不同物理量。能量闭合不证明外部软件采用同一剂量定义。

## 按 S-Litho 体像峰值对齐

导入 [365.3 nm 峰值对齐示例](examples/slitho-365nm-peak.json)，或在 Wafer 侧设“体像目标峰值”（MATLAB 位于“曝光与烘烤”）。参数 `bulk_target` 默认为 0，表示关闭。正值指定每次仿真的胶内三维光强最大值。峰值统计只取胶内格心，物理边界使用相同倍率。零光强无法对齐正峰值。

原始峰值记录在 `raw_bulk_peak`，倍率 `bulk_factor = bulk_target / raw_bulk_peak`。空间像不变，曝光、烘烤和显影使用缩放后的体像。只改目标值可复用光学结果。示例使用 ±σ 采样，1257 个光源点，倍率约 0.963023077。改变光学条件后倍率会重新计算，比较不同工况的绝对强度时请关闭此功能。对齐峰值不能验证空间分布或物理模型。

### 相对 RC 对照试验

在物镜栏勾选“相对 RC”，将 Wafer 侧体像目标峰值设为 0，或导入 [365.3 nm 相对 RC 预设](examples/slitho-365nm-relative-rc.json)。默认和旧 JSON 仍使用绝对 RC。

每个相干模式的振幅使用 RC(f)/RC(f₀)，f₀ 是该光源点的零级像方频率。实际把光源强度权重乘以 cos(θ像方零级)/cos(θ物方零级)，不再归一化。标量和矢量均适用。导出的 source 保留输入分布，source_rays 第三列包含修正，apodization 仍为公共光瞳的绝对 RC。切换后重新计算空间像、体像和后续工艺。

运行 `python -m tests.audit_rc` 可独立复核。1257 点算例的胶内峰值约为 1.013713，峰值位于第 5 行，S-Litho 参考为第 4 行。单个峰值接近尚不能证明两者的辐射约定一致。

### 从指定工艺阶段导入截面

先设置胶厚、横向步长 dx 和下游工艺参数。MATLAB 在「Wafer 侧 → 曝光与烘烤」，Python 在「Wafer 侧」选择导入阶段，载入 TXT / CSV 后点击「更新」或「全量运行」。每次使用一份截面，切换阶段会清空已加载的矩阵。移除数据后再次运行即可恢复光学计算，网格参数沿用当前值。

| 导入阶段 | import_stage | 输入值 | 下一步 |
|---|---|---|---|
| 体像 | bulk | 非负相对光强，可超过 1 | 曝光生成潜像 |
| 潜像 | latent | 曝光后剩余感光组分浓度 [0,1] | PEB 扩散 |
| PEB 烘烤像 | peb | 烘烤后剩余感光组分浓度 [0,1] | 计算显影速率 |
| 显影速率 | rate | 正数，单位 nm/s | FMM 计算到达时间 |

- 可直接读取结果 ZIP 中相应的截面，如 `peb_XZ.txt`，并勾选 XZ。默认 YZ。矩阵至少 2×2，行从胶顶到胶底，列沿 X 或 Y 递增，正交方向视为均匀。仅使用有限实数，不含坐标列、标题行或胶层边界。支持空格、逗号、分号和制表符，注释使用 # 或 %。
- 文件导入自动设 N 为列数、dz 为胶厚除以行数、体像目标峰值为 0，保留 dx。700 nm 胶厚、280×640 数据对应 N=640，dz=2.5 nm，首行中心深度 1.25 nm。
- 更新仅作用于导入阶段之后的计算。例如导入 PEB 后，改变曝光剂量或扩散长度不会修改输入，改变显影模型会更新速率及下游结果。所有入口都继续计算形貌、剩余胶厚和轮廓测量。
- 参数 JSON 使用 `bulk_data` 保存输入矩阵，`bulk_xz` 保存方向，旧文件默认按体像解释。ZIP 仅导出可用阶段，depth.csv 中未计算的列用 NaN 标记。MAT 中体数据按 Y×X×Z 保存，均匀方向长度为 1，胶厚图为 N×N。

### 单一工艺网格

体像、潜像、PEB、速率、到达时间和二值形貌共用胶内中心网格。700 nm 胶厚、280 层时，深度从 1.25 到 698.75 nm，步长 2.5 nm。旧 JSON 的 `latent_half_step` 已停用，导入时忽略。

首层中心整面设 T=0。以实际网格间距求解 |∇T|=1/R。只保留 T 大于显影时间的体素，不插值、不平滑。每列剩余胶厚等于保留体素数乘以层厚，所以即使在 0 秒时首层也已扣除，本例最大胶厚 697.5 nm。底切处该值是累计材料厚度，完整形貌请看 remaining。CD 和侧壁角拟合只用于测量，不修改二值结果。

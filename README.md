# Litho Lab · 计算光刻

从环形照明、三线掩模和矢量投影，一直模拟到多层膜内曝光、烘烤、显影和剩余胶厚。计算和数据保存在本机。

## MATLAB 版

下载 [LithoLab.m](matlab/LithoLab.m)，将 MATLAB 当前目录切换到文件所在目录，输入 `LithoLab` 即可打开中文 GUI。支持圆形与环形照明、TXT 光源及掩膜导入、X/Y/S/P 偏振、六类掩膜、37 项 Zernike 像差、限时显影、三视图和 MAT 导出。另有可选的 C++ MEX 显影加速。

[MATLAB 使用说明与测试](matlab/README.md) · [三视图截图](docs/matlab-preview.png)

## Python 版 · 只复制一个文件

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
uv run litho.py --output preview.npz
uv run litho.py --full --output full.npz
```

## 界面与结果

![计算光刻工作台的胶内光强与纵向截面](docs/preview.png)

- 默认自动运行快速预览。左侧编辑照明、剂量、显影、掩模、网格、膜系和速率模型后点击「运行模拟」。切换采样预设只改变下面表格中的网格参数。「恢复默认」会恢复所有预览参数。
- 顶部 12 个环节可切换。光瞳和膜系有显示量下拉框。点击 XY 图选择 x 截线，点击 YZ 图改变深度，也可拖动滑块。颜色范围由当前视图决定，请用色标和剖面数值比较。
- xy 图的列是 x，行是 y，y 向下增大。截面横轴为 y，深度 z 向下增大。掩模使用掩模面坐标，其他实空间图使用晶圆面坐标。掩模与 All.m 的行列赋值一致，周期沿 y 方向。
- 「导出 NPZ」保存最近一次成功计算的参数和数组。只有浏览器图像传输使用单精度，原始复数与双精度结果保留在 NPZ。原始采样导出约 0.8 GB，建议预留数 GB 空闲内存和磁盘空间。

| 预设 | N × N | 光源采样 Ns | dx | dz | 默认胶层切片数 |
|---|---|---|---|---|---|
| 快速预览 | 96 × 96 | 9 | 40 nm | 20 nm | 36 |
| 原始采样 / `--full` | 512 × 512 | 41 | 20 nm | 10 nm | 71 |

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

主要键包括 `source, mask, pupil, jones_zx, theta, ts, tp, rs, rp, phase, alpha, air, bulk, latent, peb, rate, arrival, remaining, height`。频率轴 `frequency` 以 nm⁻¹ 表示，GUI 上换算成 μm⁻¹。长度单位 nm，显影速率 nm/s，时间 s，剂量按 mJ/cm² 输入，C 使用匹配的倒数单位。光强沿用原稿的相对标度。

## 光学和工艺约定

1. `Jones_Polar_ex(FX, FY, wavelength, n)` 返回形状为 `(..., 3, 3)` 的实旋转矩阵。逐项等于原稿的 Ill_ex。用 1/(1+cos θ) 消除轴上奇点。入瞳使用转置，出瞳使用正向旋转。物方介质为空气，像方入射介质取膜系第一行。保留原稿的 RC 变迹、离焦相位、三分量投影和等权非相干光源叠加。
2. 膜系按光传播方向排列，每行是 n、消光系数 κ、厚度 d。首尾介质为半无限，厚度忽略。目标胶层 m 从 1 开始，默认为 2。模型采用各向同性、无增益的平面相干膜，入射介质无吸收。折射率 N = n + iκ，正向场为 exp(i k_z z)，取 Im(k_z) ≥ 0 的分支。吸收层的偏振投影也使用复折射角。若恰好落在中间层临界角，行波分解奇异，程序会提示调整采样。
3. `E_trans_coeff_eff(pol, theta, n, k, d, m, wavelength)` 接受弧度入射角，返回目标层顶面的前向场 t、底面向下看的有效反射系数 r、单程传播因子 a 和复角 Θ。传入 `return_alpha=True` 额外返回轴向强度衰减系数 α_z = 2 Im(k_z)。a 包含相位，|a|² = exp(−α_z d)，与原稿中反射项的 a² 一致。材料本征吸收系数为 4πκ/λ，倏逝波的轴向衰减不一定代表能量吸收。调用 `film_stack` 可获取每一层的结果，数组第 0 维为膜层。
4. s、p 分别由基底向上递推有效反射，再向下递推前向振幅，包含多次往返。rₚ 按同一切向电场方向定义，与常见反射 p 基矢的符号相反，已在反射场重建时处理。|t|² 本身通常不等于功率透射率。
5. 曝光后浓度为 exp(−C·dose·I_bulk)。PEB 使用三维可分离高斯滤波、对称边界、各轴截断半径 ceil(3σ)。保留原稿的缺口型速率公式。使用 scikit-fmm 一阶快速行进法，顶面到达时间为零。到达时间大于显影时间的位置保留光刻胶。剩余胶厚在各列首次保留位置线性插值，若有悬垂或空腔应直接查看三维 `remaining`。

原稿来自 OCR，两个缺失函数按上述约定重建。原稿采用实角的部分胶内基矢在这里改用复角，环形光源边界加了浮点容差，显影采用标准一阶 FMM。原稿中未调用的演示数据、侧壁高斯过程拟合和未使用的工艺窗口变量没有纳入主流程。未获得完整 MATLAB 基准结果，未验证与原软件逐像素一致。

## 源码开发与验证

```bash
python -m pip install -r requirements.txt
python -m litholab
python build.py
python -m unittest discover -v
```

光学计算见 [optics.py](litholab/optics.py)，工艺模型见 [process.py](litholab/process.py)，GUI 在 [ui.html](litholab/ui.html) 和 [本地服务](litholab/__main__.py)。修改后运行 `python build.py` 重新生成独立版，避免直接改生成文件导致两份代码漂移。

```python
from dataclasses import replace
from litholab.optics import Settings
from litholab.process import simulate

p = Settings(defocus=100)
result = simulate(p)
later = simulate(replace(p, seconds=90), previous=(p, result))
```

矩形掩模使用两个一维 FFT，光瞳仅计算有效频点。若单轴场频率最高阶次为 K，强度最高为 2K，故在至少 4K+1 点上分批逆变换并累加强度，再一次性傅里叶插值回原网格。可用 `aerial_bulk(p, dense=True)` 对比完整尺寸的逆 FFT。GUI 调整曝光或工艺参数会复用光学结果，只改显影时间时还会复用到达时间场。

测试覆盖 Ill_ex 矩阵、Fresnel 单界面、布儒斯特角、全反射、四分之一波膜、能量守恒、吸收、频谱分解、全尺寸逆 FFT 对照、曝光与显影解析解、缓存切换和单文件同步。

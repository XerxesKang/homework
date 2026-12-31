# Litho Lab · MATLAB 版

将 [LithoLab.m](LithoLab.m) 单独保存到本机，在 MATLAB 中切换到该目录并运行

```matlab
LithoLab
```

建议使用 MATLAB R2020b 或更新版本，保留 UTF-8 编码。基础计算使用 MATLAB 自带函数，无需 Python、附加工具箱或编译器。界面初始化时会自动运行快速预览。需要调试单个步骤时，可在文件中的局部函数内设断点。

## 独立生成一维密集线

只需下载 [denseLineMask.m](denseLineMask.m)。运行 `[t,u] = denseLineMask();` 即可得到默认的暗线透射振幅和掩模侧坐标。以下示例同时生成用于 FFT 的单周期采样和二维预览。

```matlab
p = struct('N',240,'dx',20,'mag',0.25,'pitch',6400,'cd',3200, ...
           'rotation',0,'invert',true,'offsetX',0,'offsetY',0);
[t,u,g,M] = denseLineMask(p);
subplot(2,1,1)
stairs(u,t); ylim([-0.1 1.1]); xlabel('Mask (nm)'); ylabel('Amplitude')
subplot(2,1,2)
imagesc(u,u,M); axis image xy; colormap(jet); colorbar
xlabel('Mask X (nm)'); ylabel('Mask Y (nm)')
```

`dx` 为晶圆步长，`cd`、`pitch`、偏移和输出坐标采用掩模侧 nm。线条沿 X 时 `rotation=0`，沿 Y 时为 90°。`invert=true` 表示暗线，`periods=0` 表示无限重复，`length=0` 表示无限长。可直接传入 LithoLab 的一维密集线参数结构体。

示例中 `t` 沿线条法向覆盖 240 个格心，步长 80 nm。成像所用的 `g.t` 覆盖一个周期，共 80 点，坐标为 `g.u`。若需手动复现偶数网格的傅里叶级数，记得补偿半格相位。只取前三个输出时不会生成二维数组。

## 显影后轮廓拟合

运行模拟后，在第 12 步「剩余胶厚 · 轮廓拟合」使用正交剖面模式。点击俯视图或移动 X、Y 滑块，选择胶线或开口。两个截面分别沿 X 和 Y 测量。斜线的截面宽度取决于切线方向，测量线宽时应让截面垂直于线条。沿无限长线条的方向没有完整侧壁。

- 以基底为高度零点、原始胶厚为 D。光标处胶厚达到 50% D 时选择胶线，否则选择开口。在半高交点之间定位当前特征，避开相邻周期。
- 从半高交点沿各侧单调段取样，用保形分段三次 Hermite 插值（PCHIP）拟合横坐标 x(h)。绿线显示测量区间。在 5%–15% D 内对右壁与左壁的横坐标差积分，再除以区间高度得到最终 CD（nm）。
- 圆点对应 10% D。左右侧壁角分别使用此处局部导数计算，取相对基底的锐角 atan2(1, |dx/dh|)，垂直为 90°。
- Python 在 Wafer 侧、MATLAB 在「Wafer 侧 → 轮廓测量」调整高度后点击运行。脚本和 JSON 使用 `cd_low_pct`、`cd_high_pct`、`angle_pct`，以百分数输入，默认 5、15、10。旧 JSON 自动补齐默认值。角度位置可独立设置，所有高度都在 0–100% 内，CD 下限须小于上限。
- 缺少完整双侧交点时不报告拟合值。此方法基于单值胶厚，无法解析倒扣、悬空或埋藏空洞。陡壁测量受横向步长限制，建议减小 dx 检查收敛。拟合不改变显影结果。

从胶厚视图导出完整 ZIP，每个拟合成功的截面会增加一个 `profile_x.csv` 或 `profile_y.csv` 文件。

脚本中用 `fit = LithoLab('fitprofile',r.x,r.height(yIndex,:),xIndex,r.z(end),5,15,10)` 计算 X 截面。若非空，`fit.mean_cd` 是最终 CD，`fit.angles` 为左右侧壁角，`fit.cd` 是区间内各高度的宽度。

## 保存参数与复现实验

- Python 桌面和网页版在「工艺参数」下点击「导出 JSON」。点击「导入 JSON」并选择文件后默认自动运行。取消「导入后运行」可先核对或修改参数。
- MATLAB 在左侧「仿真条件」下方、光源等选项卡上方点击「导入 JSON」或「导出 JSON」。默认勾选「导入后运行」，取消勾选可仅恢复参数。顶部「仿真参数」菜单也保留相同功能。

两版共用 `LithoLab/settings/1` 格式。导出读取当前表单，包含尚未运行的修改、隐藏选项、光源和掩膜矩阵、自定义矩形、像差矩阵及 37 项系数、膜层表、曝光、烘烤和显影设置。TXT 数值嵌入文件，换电脑无需原 TXT。MATLAB 的 `dense` 和 `use_mex` 单独保存在 `matlab` 中，Python 保留这两个选项供回传。仅导入时右侧仍是上次运行结果。完整结果另存 MAT 或 ZIP，ZIP 中的 `manifest.json` 仅供查阅。

```matlab
p = LithoLab('defaults');
p.fullDevelopment = false;
path = LithoLab('exportsettings',p,'litho_settings.json');
q = LithoLab('importsettings',path);
r = LithoLab('simulate',q);
```

MATLAB R2021b 及以上版本在可用时通过 `backgroundPool` 执行启动预览和后续仿真，命令行可继续运行其他脚本。较旧版本、GNU Octave 或后台任务提交失败时使用同步计算。直接调用 `LithoLab('simulate',p)` 仍同步返回结果。

窗口使用普通非模态模式并隐藏图形句柄。默认设置下，`close all` 保留工作台，`plot` 也不会覆盖其图像。关闭窗口时会取消该窗口尚未完成的后台任务。

```matlab
app = LithoLab();
figure; plot(1:10);
close all             % 关闭普通图窗，保留工作台
assert(isgraphics(app))
close(app)            % 或直接点击工作台右上角关闭按钮
```

`close all hidden` 或显式删除窗口仍可关闭工作台。

![GNU Octave Qt 下的 MATLAB 版三视图](../docs/matlab-preview.png)

## 设置条件和看图

光源栏可选择 Vector SPK、Vector SP 或 Abbe 标量，均使用振幅变迹 `sqrt(cos(θ物) / cos(θ像))`。标量模式跳过 Jones 变换，保留光瞳相位和 TE 薄膜干涉。脚本示例为 `p=LithoLab('defaults'); p.imaging='scalar'; r=LithoLab('simulate',p);`。详见[成像模型与标量导出约定](../README.md#选择成像模型)。

「光源 → 成像模型」统一切换照明出瞳、物镜入瞳和物镜出瞳。设置 `p.ez_mode='A'` 使用 SPK，设置 `p.ez_mode='B'` 使用 SP。两版均保留全局 Ez。用 `compareEz` 查看对照图，用 `LithoLab('jones',fx,fy,lambda,n,'B')` 查看 SP 出瞳矩阵。详见[矩阵定义与导出约定](../README.md#三处变迹矩阵的-ab-对照)。

修改参数时，光源、掩膜和物镜预览会自动刷新，完整仿真结果保留到下次运行成功。物镜页显示含离焦的波前和光瞳振幅。膜层表旁的色带按当前膜系折射率实部的范围着色，蓝色越深表示实部越大，橙框标出目标胶层。各层高度与设置的厚度成正比。厚度为零的入射介质和衬底保留在表格中，不占图中高度。

仿真时可点击「中止仿真」，上一次成功的结果会保留。程序在进度更新时检查中止请求，正在执行的 FFT 或显影求解可能需要先完成。

**3D 空间像** 在第 05 步选择离焦扫描，可查看 XY、XZ、YZ 截面。取目标胶层厚度 D 和深度步长 dz，等分成 `K=max(2,ceil(D/dz))` 格，取 `z=(j+0.5)D/K`，j 从 0 到 K−1。每层等效离焦量 `air_defocus = defocus + z`（nm）。例如胶厚 700 nm、步长 10 nm、初始离焦 −350 nm 对应从 −345 到 +345 nm 的 70 层扫描。

对每个光源点，给胶面光瞳乘以 `exp(2πi n₀ z (1−cosθ)/λ)`，再对三分量求光强并按光源权重累加。这里 n₀ 为入射介质折射率。完整体数据 `air3d` 在 Python 中按 Z、Y、X 排列，在 MATLAB 中按 Y、X、Z 排列。`air` 单独显示设定离焦下的二维空间像。胶内体像 `bulk` 与 `air3d` 共用中心坐标 `z`，不含胶面和胶底。显影首层中心到达时间为零。不再另算或导出胶层边界。剩余胶厚为未显影点数乘以 z 间距。CD 和侧壁角的百分比高度从底部向上量取，以最后一个 z 值为基准。700 nm 胶厚、2.5 nm 间距时，z 为 1.25 至 698.75 nm，10% 高度为 69.875 nm。

胶层深度区间数、PEB 扩散长度与深度步长的比值、膜层数均无固定上限。深度步长大于胶厚时保留两层胶内采样。界面估算主要体数据时，每个中心体素计 49 字节，另计表面光学数据。实际峰值还取决于光源、缓存及中间数组。

左侧按 **光源、掩膜、物镜、Wafer 侧** 分页。光源页和掩膜页同时预览两种输入。修改输入后点击「更新」，上次的结果会保留到新计算成功。右侧菜单包含 12 个环节、25 个显示量。下列截图来自 GNU Octave Qt。

| 页面 | 设置和查看 |
|---|---|
| [光源](../docs/matlab-source.png) | 圆形、环形或 TXT 权重，波长、光源网格、偏振及其箭头预览 |
| [掩膜](../docs/matlab-preview.png) | 密集线、孤立线、孤立孔、密集孔、矩形组合、TXT 振幅 |
| [物镜](../docs/matlab-objective.png) | 缩小倍率、离焦量、37 项 Zernike 系数和波前 |
| [Wafer 侧](../docs/matlab-wafer.png) | 像方 NA、采样与膜系、曝光与烘烤、显影速率模型。显影时间在该页下方，计算范围开关在运行按钮上方 |

长度单位为 nm，显影速率为 nm/s，时间为 s。膜系从入射介质到基底排列，每行为折射率 n、消光系数 k、厚度 d。首尾半无限层的厚度填 0。目标层 m 从 1 计数，默认第 2 层。增减底层膜后检查 m。

- 「快速预览」与「原始采样」只切换 N、Ns、dx、dz。两档视场和光源采样不同，定量比较请固定采样条件。默认环形光源取 16 或 512 个等权点。
- 三维数据显示 XY、固定 Y 的 XZ 和固定 X 的 YZ 三个截面，深度向下增大。点击图像或移动滑块定位。二维数据显示 XY 图与 X、Y 两条截线。切换「俯视图 / 双角度曲面」可从 −42° 和 48° 两个方位观察当前 XY 平面的标量值。
- 「导出 MAT」保存最近一次成功计算的 `data` 结构体，包含参数、复振幅、三维场和计时。体数组顺序为 **(y, x, z)**。对比 Python 结果时用 `permute(data.bulk,[3 1 2])` 对齐。

## 指定路径保存 MAT

在界面点击「导出 MAT」选择文件。脚本可把已有仿真结果直接保存到指定路径，自动创建父目录并补齐省略的 .mat 后缀。同名文件会被替换。

```matlab
p = LithoLab('defaults');
r = LithoLab('simulate',p);
path = LithoLab('exportmat',r,fullfile(pwd,'results','run01.mat'));
s = load(path,'data');
disp(s.data.params)
```

## 完整归档 ZIP

结果窗口点击「完整 ZIP」保存 83 份文件，包括完整结构体、单光源复电场、逐深度统计等 5 张 CSV 表、75 份 TXT 和参数清单。脚本指定截面时采用从 1 开始的索引，传入 `[]` 可使用默认截面。

```matlab
p = LithoLab('defaults');
r = LithoLab('simulate',p);
path = LithoLab('exportzip',r,'bulk',[48 48 18],fullfile('results','run01.zip'));
unzip(path,fullfile('results','run01'));
s = load(fullfile('results','run01','data.mat'),'data');
f = LithoLab('fields',s.data,1,18);
Ez = f.bulk(:,:,3);
```

两版采用统一的 [LithoLab/2 归档格式](../docs/exports.md)，可根据保存的光学数据恢复任意有效光源点、任意已采样深度的复电场。脚本会替换同名归档。

## TXT 导出与显影模型

结果区的「当前 TXT」可选择 XY、XZ、YZ 或二维图的 X、Y 剖面。只需 TXT 时也可调用 `LithoLab('exporttxt',r,'bulk',[ix iy iz],folder)`，目录需已存在，脚本写入会覆盖同名文件。坐标和单位在首行注释中。

在 Wafer 侧选择「显影速率模型」，或设置 `p.model='ENHANCED MACK'`。独立计算曲线可用 `rate=LithoLab('rate',linspace(1,0,101),p)`。默认 ENHANCED NORCH 的背景项乘以缺口函数补值的平方。参见[四种模型的公式和标定说明](../README.md#显影速率模型)。

## 显影时间上限

GUI 默认不勾选「计算全胶到达时间场」，脚本接口保留全量默认值。完整到达时间场适合反复调整显影时间，改变时间只需重新计算胶形与胶厚。未勾选时，两种求解器均以 Wafer 侧的显影时间为上限。MEX 只把不超过上限的候选点放入堆，纯 MATLAB 的分组行进算法 只从这些点继续更新邻域。限时模式改变截止时间时会重算显影，未变化的光学场、曝光、烘烤和速率仍复用。

```matlab
p = LithoLab('defaults');
p.fullDevelopment = false;
p.seconds = 60;
r = LithoLab('simulate',p);
reached = isfinite(r.arrival);
disp([nnz(reached),numel(reached)])
```

- `r.timeLimit` 为停止时间，全量时为 `Inf`。限时计算的未到达点在 `r.arrival` 中记为 `Inf`，到达时间图用灰色表示。它们在截止时刻仍保留，不能据此推断最终到达时间。
- 使用严格阈值 `remaining = arrival > seconds`，胶厚按保留体素数计算。
- 如果本机有旧版 `litho_fmm.mex*`，请用本版源码重新编译以支持第三个时间参数，或取消「优先使用 MEX」。

## 光源、掩膜与像差 TXT

在「物镜」导入[像差 TXT 方阵](examples/wave.txt)，数值单位为 waves。边长由文件自动识别，列沿 X 向右，行沿 Y 向下，两轴按开区间 (−1, 1) 等分网格的中心定位，最外半格沿用最近边值。程序在单位圆内双线性插值，1 × 1 表示常量。总波前为方阵插值与 Fringe Z1–Z37 之和。仅使用文件时请清零 Z 系数，移除方阵会保留 Z 系数。

三个导入按钮都读取无表头的实数矩阵，按行排列，可用空格、制表符或逗号分隔。支持空行和以 `#` 或 `%` 开始的注释。矩阵行沿 Y 向下，列沿 X 向右。MAT 文件中同时保存输入矩阵，后续重算无需原文件。

```matlab
p = LithoLab('defaults');
p.sourceType = 'txt';
p.sourceData = LithoLab('readtxt',fullfile('examples','source.txt'));
p.polarization = 's';
p.maskType = 'txt';
p.maskData = LithoLab('readtxt',fullfile('examples','mask.txt'));
p.waveData = LithoLab('readtxt',fullfile('examples','wave.txt'));
s = LithoLab('source',p);
mask = LithoLab('mask',p);
r = LithoLab('simulate',p);
```

**光源**可选 `'circular'`、`'annular'` 和 `'txt'`。圆形使用外半径，环形使用内外半径。导入的[光强权重示例](examples/source.txt)为非负方阵，边长决定光源网格，两个方向均取 (−1, 1) 内的格心。单点位于中心。单位圆外忽略，圆内正权重归一化为总和 1。各点独立成像，按强度加权非相干叠加。大矩阵的有效点数直接影响耗时。

**无偏振矢量照明**　在光源栏选择矢量模型和「无偏振」。Python 用 `Settings(polarization="unpolarized")`，MATLAB 用 `p.polarization='unpolarized'`。每个光源点用互不相干的 X、Y 两个入射态表示，各分配该点权重的一半。两路各自经过三次变迹、像差和膜系传播，保留全局 Ez。空间像和胶内体像均取 `(I_X + I_Y)/2`，再进行一次曝光、烘烤和显影。标量模型忽略偏振设置。

光源图隐藏方向箭头，分量图显示两态的均方根。物理光源点数不变，`source_rays` 中每点对应连续两行，先 X 后 Y。单独恢复的复场只属于其中一个偏振态，重建总强度时对全部行的加权场取模平方后求和。

`p.polarization` 可取 `'x'`、`'y'`、`'s'`、`'p'`、`'linear'`、`'unpolarized'`。X/Y 以固定坐标为基准，S 为切向、P 为径向，中心点分别约定为 Y、X。自定义线偏振使用 `pol_deg`。单一偏振时，每个有效点先用 2 × 2 Jones 旋转矩阵作用于 X 偏振，再以 Ill_ex 倾斜至三维。结果 `r.jones(:,:,i)` 按 MATLAB 的 `find(r.source>0)` 顺序对应各点，`r.jx, r.jy, r.jz` 为三分量分布。箭头为 XY 投影，显示密集时会抽样。

**掩膜**使用掩膜面尺寸。可平移、旋转参数化图形并反转明暗，正角度在 Y 向下的图中顺时针旋转。特征尺寸过小时请减小 dx，避免图形漏采样。

| `maskType` | 参数 |
|---|---|
| `denseLines` / `isolatedLine` | 水平线宽 `cd`、线长 `length`，密集线另设 Y 周期 `pitch` 与重复数 `periods`。API 线宽 0 表示半周期，GUI 初始为 800 nm |
| `isolatedHole` / `denseHoles` | `holeX, holeY` 为孔宽、高。勾选 `ellipse` 得到椭圆。阵列另设 `pitchX, pitch, countX, periods` |
| `custom` | `rectangles` 每行是 [中心 X, 中心 Y, 宽, 高, 振幅]，后面图元覆盖前面图元 |
| `txt` | [振幅示例](examples/mask.txt)。矩形矩阵的值为 0 到 1，按最近邻铺满整个 N × N 视场。使用相同尺寸可保留原像素 |

默认 `length=0` 表示无限长，`rotation` 指定延伸方向，0° 沿 X，90° 沿 Y。密集线默认 `periods=0`，沿垂直于线的方向按周期铺满。指定正整数可限制线条数量。正线长启用有限线段的二维计算。可直接选择 X 水平、Y 垂直或自定义方向角。

密集孔默认 `countX=0`、`periods=0`，各轴 0 表示无限，正值限制该轴数量。双向无限且周期均不超过视场时，按一个 `pitchX × pitch` 单元计算二维衍射级次，并将倒格矢按掩膜角度旋转后加上光源频率。有限阵列、单轴无限或周期大于视场时走视场栅格路径。

一维模式中，`orderImage` 只对线的法向剖面进行傅里叶变换。周期铺满且周期不超过视场时，使用一个周期的离散样本，实际光瞳频率为 (光源频率 + 级次 × 单位法向量 / 周期) / 倍率。其他情况采用有限采样窗口，斜线使用两倍窗口覆盖对角线。孤立线法向仍存在 FFT 周期边界，建议扩大视场检查收敛。两种模式共享偏振、像差和多层膜模型。强度沿线不变，复电场保留沿线的相位。单光源导出格式见 [导出说明](../docs/exports.md)。

## 37 项物镜像差

`p.waveRotation` 独立控制 Zernike 与 TXT 波前叠加后的方向，单位为度，默认 0。物镜用反向旋转的归一化瞳坐标分别求值，正 90° 把 X 倾斜转为 Y 倾斜。离焦、光瞳变迹、偏振、掩膜及光源不随之旋转。

使用 **Fringe Z1–Z37** 约定，未作 RMS 归一化。输入单位为波长数，初始全部为零。表格标出径向阶数 n 和带符号的方位阶数 m，正 m 对应 cos，负 m 对应 sin。Z1 为活塞，Z2、Z3 为倾斜，Z4 为离焦，Z9 为初级球差，Z37 为径向 12 阶项。Z4 和物镜离焦量会共同作用。若仪器导出 Noll 或 RMS 归一化系数，请先转换编号及归一化。

```matlab
p = LithoLab('defaults');
p.zernike([7 9]) = [.08 .05];
[x,y] = meshgrid((-256:2:256)/257);
W = LithoLab('zernike',x,y,p.zernike);
imagesc(W); axis image; colorbar
r = LithoLab('simulate',p);
```

局部函数 `Zernike37` 通过上述接口独立调用。输入为单位瞳坐标，瞳外返回零。投影光瞳乘上 `exp(2i*pi*W)`，`r.wavefront` 保存未包裹的像差波前，`angle(r.pupil)` 包含离焦与像差的总相位。

## 采样预设

| 预设 | N × N | Ns | dx / dz | 默认 z 切片数 |
|---|---|---|---|---|
| 快速预览 | 96 × 96 | 9 | 40 / 20 nm | 35 |
| 原始采样 | 512 × 512 | 41 | 20 / 10 nm | 70 |

光源栏勾选按外环采样（`sigma_grid=true`）时，圆形和环形照明的两轴使用 `linspace(-σₒ, σₒ, Ns)（含两端点）`，环形仍按内环半径剔除中心点。外环为零时仅计算轴上单点。TXT 保持原坐标。旧 JSON 默认关闭该选项。

光源网格 `Ns` 为每轴采样点数，支持任意正整数。圆形和环形光源默认按 `linspace(-1,1,Ns)` 采样（含两端点），偶数网格不含原点，`Ns=1` 仅采原点。有效光源点数由照明范围决定，若无有效点请调整 Ns 或 σ。增大 Ns 会增加计算时间和内存需求。TXT 光源使用导入方阵边长。

在「Wafer 侧 → 采样与膜系」设置像方数值孔径 `NA` 和每轴网格点数 `N`。掩膜和晶圆使用相同的正整数 N，支持奇数及超过 512 的网格。掩模和晶圆 X/Y 在每格中心采样，左右边界都不取。空间索引为 `(0:N-1)-(N-1)/2`，奇数 N 包含原点，偶数 N 的原点位于中央两点之间。FFT 频率索引仍为 `-floor(N/2):ceil(N/2)-1`。掩膜侧步长为 `dx/mag`。单个双精度实数体数组约需 `8*N^2*numel(r.z)` 字节，同时保存多个体数组时需预留足够内存。

全网格包含约 1,861 万体素，请为中间数组和缓存预留数 GB 内存。全尺寸计算推荐启用下方 MEX。使用批处理时可随时在 MATLAB 命令行中断长任务。

## 批处理与调试

```matlab
p = LithoLab('defaults');              % 或 LithoLab('full')
p.defocus = 100;
p.pol_deg = 30;
r = LithoLab('simulate',p);
disp(r.timing)
p.seconds = 90;
r2 = LithoLab('simulate',p,r);         % 复用显影到达时间
v = LithoLab('views',r2,'remaining',[48 48 12]);
imagesc(v.coord,v.z,v.xz)
xlabel('X / nm'); ylabel('Z / nm')
save('result.mat','r2','-v7.3')
```

`LithoLab('stages')` 返回显示量键名、标题与单位。`r.x` 是晶圆面坐标，掩模面坐标为 `r.x/p.mag`。`r.frequency` 以 nm⁻¹ 表示，频域视图仅显示包住光瞳的区域，坐标换算为 μm⁻¹。视图索引按所显示区域的 [ix iy iz] 输入。

```matlab
p = LithoLab('defaults');
J = LithoLab('jones', [0 .5/p.wavelength], [0 0], p.wavelength, 1);
F = LithoLab('film','p',linspace(0,1,101),p.films,p.wavelength);
plot(real(F.theta(:,1)),abs(F.t(:,p.m)))
xlabel('Incidence / rad'); ylabel('|t_p|')
```

局部函数 `Jones_Polar_ex` 返回 3 × 3 × 光线数 的旋转矩阵。膜系函数 `E_trans_coeff_eff` 返回按光线和膜层排列的结构体。各列对应一个介质，`theta` 为复折射角（弧度），`t` 是该层顶面前向场，`r` 是底面有效反射振幅，`a` 是复单程传播因子，`alpha = 2*imag(kz)` 为轴向强度衰减系数，单位 nm⁻¹。入射介质无吸收，内部膜层恰在临界角时需调整采样。详见[共用的物理约定](../README.md#光学和工艺约定)。

## 加速与验证

分组行进和 MEX 路径会检查整个显影速率场。若沿 X 或 Y 的所有截面完全相同，平面初始条件使到达时间沿该方向也相同，因此只计算一次截面，再恢复原尺寸。分组行进另用位置标记代替每轮活动点排序去重，通常每个带边界体素增加 4 字节。详见[显影阶段基准测试](../README.md#显影加速)。

- 二维模式下，可分离的掩膜按光源点坐标复用一维 FFT，其他图形使用完整二维 FFT，仅在有效光瞳内预计算介质和偏振响应。最高场频率阶次为 K 时，强度带宽至 2K。逆变换采用至少 4K+1 点的平滑长度，光源累加后只做一次频域补零插值。设 `p.dense=true` 可用原网格逆变换作精度对照。
- 深度切片分批逆变换，PEB 采用对称边界的三次一维高斯卷积。修改剂量可复用光学场，修改显影模型可复用烘烤结果，全量模式下仅调整显影时间则重新判断保留区域并统计保留体素。
- 单文件默认可用向量化分组行进法，按到达时间分组，在组内完成迎风更新后冻结该组。可选的 [litho_fmm.cpp](litho_fmm.cpp) 使用最小堆快速行进法（FMM）。二者求解相同的一阶迎风 Eikonal 离散方程，首层中心到达时间为 0。两者在显影时间恰落在体素到达时间附近时可能因舍入而有边界差异。

使用可选加速时，将 CPP 与 M 文件放在同一目录，配置 MATLAB 支持的 C++ 编译器后执行

```matlab
mex -setup C++
mex -O litho_fmm.cpp
test_LithoLab(true)
LithoLab
```

已编译的 MEX 与操作系统及 MATLAB 版本相关，仓库仅保存源码。取消勾选「优先使用 MEX 显影加速」或设置 `p.useMex=false` 可使用纯 MATLAB 路径。

[test_LithoLab.m](test_LithoLab.m) 可直接运行数值测试，传入 `true` 会额外测试 GUI 两种模式、各环节显示、滑块与参数重算。没有 MEX 时跳过编译版对照。TXT 测试需要同时下载 examples 目录。

在 GNU Octave 9.4.0、单线程 FFTW、Linux 环境下，原始采样配合 MEX 的一次完整仿真约 130 秒。与同仓库 Python 版逐点比较，胶内光强最大绝对差约 2.1 × 10⁻¹⁵，剩余胶厚最大差约 4.1 × 10⁻¹² nm，保留区域完全一致。实际 MATLAB 性能尚未验证。

旧版含端点采样下，以默认光学参数和 512 × 512 × 71 网格，将显影时间限制为 60 s 后，MEX 路径的显影阶段实测约 3.38 s，之前的全量基准约 31.6 s。限时求解确定了 440,774 个体素的到达时间。与全量基准对照，保留区域逐体素一致，胶厚最大绝对差为 0.1791 nm。上述显影用时不含光学成像和烘烤。

以下历史对照使用旧光源采样，数值不作为当前格心采样的回归基准。

### 原稿 I_air 与单文件版 r.air 的对照

在 GNU Octave 9.4.0 中，原稿 `All.m` 的空间像计算段与 [单文件版 3f6d6df](https://github.com/XerxesKang/homework/blob/3f6d6df/matlab/LithoLab.m#L422-L542) 的结果在双精度舍入误差范围内一致。原稿只有 `Jones_Polar_ex` 调用，缺少函数体。对照时按原稿 `Ill_ex` 的三角公式独立补齐，未调用新版 Jones 函数。结论限于这一假设和以下参数，未核验原稿的胶内成像和显影。

两边使用 365 nm 波长、NA 0.9、1/4 倍率、X 偏振、零离焦及零像差。原始采样为 512 × 512，晶圆侧步长 20 nm，41 × 41 环形光源的内外 σ 为 0.5 和 0.8。两边的 492 个等权光源点、三条密集线掩膜的 2,929 个开口像素及 2,009 个光瞳采样点均逐点匹配。

原稿逐光源在 512 × 512 网格上计算三个电场分量，将各分量模平方乘光源权重和介质折射率后累加。新版将权重的平方根乘入复振幅，在 108 × 108 网格上做逆 FFT，累加强度后按带宽补零插值并恢复原尺度。比较时直接相减，未对结果归一化、平移或转置。

| 指标 | 实测值 |
|---|---:|
| 原稿峰值 | 0.7150101741501241 |
| 单文件版峰值 | 0.7150101741501240 |
| 最大绝对误差 | 3.22 × 10⁻¹⁵ |
| 均方根误差 | 9.56 × 10⁻¹⁷ |
| 相对 L2 误差 | 1.48 × 10⁻¹⁵ |
| 绝对误差超过 10⁻¹² 的像素 | 0 / 262,144 |

![原稿与单文件版空间像、绝对误差和 x 等于零处的强度截线](../docs/matlab-air-comparison.png)

上表和对比图基于旧网格。当前 N=512 时空间索引为 `-255.5:255.5`。对照前须在原稿中按相同的空间坐标重新生成掩模和照明相位，并保持 FFT 频率索引为整数。整像素平移无法消除半格偏移。

在 MATLAB 工作区已有原稿的 `I_air` 时，可用以下代码复核。请使用 `full`，GUI 的快速预览只有 96 × 96 个像素。

```matlab
p = LithoLab('full');
p.length = 8000; p.periods = 3;
r = LithoLab('simulate', p);
assert(isequal(size(I_air), [512 512], size(r.air)));
assert(all(isfinite(I_air(:))) && all(isfinite(r.air(:))));
reference = I_air; % 已按同一网格重新计算
e = r.air(:) - reference(:);
maxAbs = max(abs(e))
rmse = sqrt(mean(abs(e).^2))
relativeL2 = norm(e) / norm(I_air(:))
overTolerance = nnz(abs(e) > 1e-12)
assert(overTolerance == 0);
```

若只有 OCR 文本，可单独运行原稿第 8–86、95、99–133 行，并在最后补一个 `end` 结束光源循环。这些行已包含计算 `I_air` 所需的输入和累加过程。以下为此次对照使用的独立 `Jones_Polar_ex.m`，频率和波长分别采用 m⁻¹ 和 m。

```matlab
function [a,b,c,d,e,f,g,h,k] = Jones_Polar_ex(FX,FY,w,n)
t = asin(w*hypot(FX,FY)/n);
p = atan2(FY,FX);
ct = cos(t); st = sin(t); cp = cos(p); sp = sin(p);
a = sp.^2 + ct.*cp.^2; b = -sp.*cp + ct.*cp.*sp; c = st.*cp;
d = -sp.*cp + ct.*cp.*sp; e = cp.^2 + ct.*sp.^2; f = st.*sp;
g = -st.*cp; h = -st.*sp; k = ct;
end
```

### 全尺寸与带宽插值空间像对照

此处为有限三线算例（`length=8000`、`periods=3`）。在 GNU Octave 9.4.0 中以 26760a3 的 `full` 参数分别运行 `imageFields` 的两条空间像路径。临时测试副本跳过胶内计算和后续工艺，保留插值前的光强。加速结果与完整仿真的空间像逐点相同。

| 计算方式 | 输出尺寸 | 峰值 |
|---|---|---:|
| 全尺寸逆 FFT | 512 × 512 | 0.7150101741501239 |
| 108 点逆 FFT、傅里叶插值及尺度恢复 | 512 × 512 | 0.7150101741501239 |
| 108 点逆 FFT，仅恢复尺度 | 108 × 108 | 0.7137252115608662 |
| 108 点逆 FFT，仅插值，按加速结果除以尺度因子推算 | 512 × 512 | 361.15783716843055 |
| 108 点逆 FFT 原始输出 | 108 × 108 | 360.50879142564753 |

前两行直接相减，最大绝对误差为 2.33 × 10⁻¹⁵，均方根误差为 7.66 × 10⁻¹⁷。粗网格步长约 94.81 nm，峰值采样位置与 20 nm 网格不同。省略尺度恢复会将同一网格上的光强放大 (512/108)⁴ 倍。

![空间像与中心截线](../docs/air-fft.png)

「更新」按[参数依赖表](../README.md#参数依赖与增量更新)复用上次成功结果。「全量运行」重新计算全部模块。用 `LithoLab('updateplan', old, p)` 查询两组参数对应的更新范围。

### 当前版与归档 All.m 的三组空间像复核

在 matlab 目录运行 `stats=checkOriginalAir()`。脚本提取原稿空间像计算段，按 Ill_ex 独立补齐缺失的 Jones_Polar_ex。当前版使用 full 参数、SPK、三条有限长线（length=8000、periods=3），仅为减少无关计算将 dz 设为 350 nm、显影时间设为零。输出列为原稿峰值、当前峰值、最大绝对误差、RMSE、相对 L2 误差。

| 对照 | 原稿峰值 | 当前版峰值 | 最大绝对误差 |
|---|---:|---:|---:|
| 各自网格按索引直接比较 | 0.715010174 | 0.779953962 | 0.117183 |
| 原稿改用当前半格网格 | 0.779953962 | 0.779953962 | 3.33e-15 |
| 当前版导入原稿二值掩模 | 0.715010174 | 0.715010174 | 3.33e-15 |

Octave 实测，原稿和当前版的透光像素数分别为 2929 和 3000。第一行的物理坐标相差半格。相同掩模阵列下，照明坐标原点的平移只引入各光源点独立的常相位，不改变非相干累加光强。

Wafer 侧 → 曝光与烘烤 → 体像目标峰值可设置 `p.bulk_target`（0 关闭）。参见[峰值对齐示例](../examples/slitho-365nm-peak.json)和[计算说明](../README.md#按-s-litho-体像峰值对齐)。

### 单一工艺网格

体像、潜像、PEB、速率、到达时间和二值形貌共用胶内中心网格。700 nm 胶厚、280 层时，深度从 1.25 到 698.75 nm，步长 2.5 nm。旧 JSON 的 `latent_half_step` 已停用，导入时忽略。

首层中心整面设 T=0。以实际网格间距求解 |∇T|=1/R。只保留 T 大于显影时间的体素，不插值、不平滑。每列剩余胶厚等于保留体素数乘以层厚，所以即使在 0 秒时首层也已扣除，本例最大胶厚 697.5 nm。底切处该值是累计材料厚度，完整形貌请看 remaining。CD 和侧壁角拟合只用于测量，不修改二值结果。

# Litho Lab · MATLAB 版

将 [LithoLab.m](LithoLab.m) 单独保存到本机，在 MATLAB 中切换到该目录并运行

```matlab
LithoLab
```

建议使用 MATLAB R2020b 或更新版本，保留 UTF-8 编码。基础计算使用 MATLAB 自带函数，无需 Python、附加工具箱或编译器。界面初始化时会先计算一次快速预览。需要调试单个步骤时，可在文件中的局部函数内设断点。

![GNU Octave Qt 下的 MATLAB 版三视图](../docs/matlab-preview.png)

## 调参和看图

1. 左侧表格可滚动，双击数值修改光源、投影、偏振、掩模、采样、曝光、烘烤和显影参数。长度统一为 nm，显影速率为 nm/s，时间为 s。膜系按入射顺序排列，每行为折射率 n、消光系数 k、厚度 d，首尾半无限层的厚度填 0。目标层 m 从 1 计数，默认第 2 层。增减底层膜后检查 m。
2. 「快速预览」与「原始采样」只切换 N、Ns、dx、dz。点击「运行模拟」应用改动。两档视场和光源采样不同，定量比较请固定采样条件。默认环形光源取 28 或 492 个等权点。
3. 顶部菜单可选 12 个环节的 20 个显示量。三维数据同时显示 XY 水平面、固定 Y 的 XZ 截面、固定 X 的 YZ 截面，深度向下增大。点击任一图像或移动 X/Y/Z 滑块定位。横向和纵向的物理比例请按坐标轴读取。二维数据提供 XY 图与 X、Y 两条截线。切换「俯视图 / 双角度曲面」可对同一 XY 平面观察 −42° 和 48° 方位的曲面，曲面高度是当前物理量。
4. 「导出 MAT」保存最近一次成功计算得到的 `data` 结构体，包含参数、复振幅、三维场和计时。体数组顺序为 **(y, x, z)**，与 Python 版的 (z, y, x) 不同。对比前可在 MATLAB 中用 `permute(data.bulk,[3 1 2])` 对齐。

| 预设 | N × N | Ns | dx / dz | 默认 z 切片数 |
|---|---|---|---|---|
| 快速预览 | 96 × 96 | 9 | 40 / 20 nm | 36 |
| 原始采样 | 512 × 512 | 41 | 20 / 10 nm | 71 |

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

- 对可分离矩形掩模使用一维 FFT，仅在有效光瞳内预计算介质和偏振响应。最高场频率阶次为 K 时，强度带宽至 2K。逆变换采用至少 4K+1 点的平滑长度，光源累加后只做一次频域补零插值。设 `p.dense=true` 可用原网格逆变换作精度对照。
- 深度切片分批逆变换，PEB 采用对称边界的三次一维高斯卷积。修改剂量可复用光学场，修改显影模型可复用烘烤结果，仅调整显影时间则重新判断保留区域并插值计算胶厚。
- 单文件默认可用向量化活动集快速迭代法（FIM）。可选的 [litho_fmm.cpp](litho_fmm.cpp) 使用最小堆快速行进法（FMM）。二者求解相同的一阶迎风 Eikonal 离散方程，顶面到达时间为 0。FIM 的更新阈值为 1e−12 × max(1, 候选时间)。两者在显影时间恰落在体素到达时间附近时可能因舍入而有边界差异。

使用可选加速时，将 CPP 与 M 文件放在同一目录，配置 MATLAB 支持的 C++ 编译器后执行

```matlab
mex -setup C++
mex -O litho_fmm.cpp
test_LithoLab(true)
LithoLab
```

已编译的 MEX 与操作系统及 MATLAB 版本相关，仓库仅保存源码。取消勾选「优先使用 MEX 显影加速」或设置 `p.useMex=false` 可使用纯 MATLAB 路径。

[test_LithoLab.m](test_LithoLab.m) 可直接运行数值测试，传入 `true` 会额外测试 GUI 两种模式、各环节显示、滑块与参数重算。没有 MEX 时跳过编译版对照。

在 GNU Octave 9.4.0、单线程 FFTW、Linux 环境下，原始采样配合 MEX 的一次完整仿真约 130 秒。与同仓库 Python 版逐点比较，胶内光强最大绝对差约 2.1 × 10⁻¹⁵，剩余胶厚最大差约 4.1 × 10⁻¹² nm，保留区域完全一致。该结果用于核对两套实现，实际 MATLAB 性能及原始 OCR 脚本的数值一致性尚未验证。

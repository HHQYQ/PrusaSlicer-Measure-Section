# PrusaSlicer Measure & Section

这是基于 PrusaSlicer **2.9.7 稳定版**的独立修改版，保留上游 AGPL-3.0-or-later 许可。

- [下载 Windows x64 安装包和便携版](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/latest)
- [修改版源码](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/tree/codex/prusaslicer-2.9.7-three-point-circle)
- [Windows 构建与安装验证](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/actions/workflows/build_windows.yml)

## [1.0.2 更新说明](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/tag/v1.0.2.0)

本版本采用独立版本号 **1.0.2**（PE 文件版本 **1.0.2.0**，标注基于 PrusaSlicer **2.9.7**），内部预设兼容版本保持 `2.9.7`。

- **STEP 解析拓扑直通（`StepTopology`）**。导入 STEP 时保留解析平面、圆柱与圆锥拓扑并随 3MF、变换和网格编辑传递，在测量、面编辑、孔编辑及倒角/圆角工具中直接消费精确半径与轴向。
- **侧栏特征状态树与参数配方重放（`MeshEditRecipe`）**。对象列表下方新增特征状态树，支持单步抑制/恢复、双击步骤参数回改、失效步骤重新选择同类几何替换修复、增量缓存与取消重建、3D 视口悬停高亮，并随 3MF 与 Undo/Redo 持久化。
- **STL 替换自动对齐与面/孔编辑增强**。替换 STL 时自动检测 90° 旋转与平移对齐（~50 ms）并保留贴床摆放重放配方；面编辑新增「外缘倒角跟随移动」开关（默认关闭）与斜面偏移/旋转动态范围提示；孔编辑新增单级孔改径/定向移孔动态限制提示。
- **高密度圆孔倒角/圆角修复与缓存提速**。修复 STL 内部对角线误判导致的倒角/圆角上限偏小问题并新增限制来源明细与批量限制边高亮定位；修复 720+ 段圆孔布尔运算失败与端盖翻折；新增持久缓存、后台预识别与并行边界扫描，重复打开工具毫秒级命中。
- **高密度圆孔测量、三目标捕捉与测量驱动改孔**。突破高密度圆孔倒角/圆角测量段数限制；倒圆角后的圆孔支持分别捕捉**圆角外边缘**、**圆角弧半径（`R`）**与**内孔圆柱（`Ø`）**，并增加同轴浮标避让、来源精度提示（STEP/网格/三点/剖面）及自动识圆后双击直径直达「编辑孔径」。
- **倒角后常驻测量标注重绑定修复**。修复带圆角孔倒角后内孔与未切割圆角弧常驻标注误失效的问题，改用真实网格曲面交叉取样与直接圆柱匹配，并区分圆角/倒角/孔口失效提示。
- **代码清理、中文翻译与回归验证**。清理冗余自动下载器与 8 处潜在缺陷，补齐全部简体中文翻译（MO `5,158` 条，零漏译），7 组原生 CTest、几何门禁与实模验收全通过。

### 特征状态树与新增交互边界（1.0.2）

| 能力 | 入口与操作 | 使用边界 |
|---|---|---|
| 特征树参数回改 | 在特征状态树双击已启用步骤名称，修改参数确定后自动重建（支持倒角、圆角、各级孔径/ΔØ、移孔、面偏移、对齐间距、旋转及平移）。 | 单位为毫米和度；批量孔同级使用统一输入；重建成功单步撤销，失败或取消保留原件。 |
| 增量重建与取消 | 重建时查看当前步骤和总步数，可随时取消。 | 复用成功前序计算与原始网格尺寸；前序抑制或异常时自动重评估下游依赖。 |
| 失效步骤修复 | 用原工具重新选择正确面/边/孔并应用；若末步与失效步骤同类，在失效行点「修复」确认替换。 | 末步不留副本；后续步骤须可重放；弹出提示时选保留抑制步骤以维持历史。 |
| 编辑动态上下限 | 面编辑选斜面偏移/旋转轴、孔编辑选单级孔改径/定向移孔时自动显示几何范围。 | 越界禁用预览；多级孔、批量孔、基准边移孔及内部相交仍以完整预览为准。 |
| 三目标捕捉与精度提示 | 圆/圆角测量可分别捕捉圆角外边缘、圆角弧半径与内孔壁；区分 STEP、网格拟合、三点圆和剖面并显示局部径向偏差。 | 局部径向偏差仅描述拾取三角面采样，不代表整圈拟合误差或实物公差。 |
| 测量驱动编辑孔径 | 单体自动识圆并锁定孔口或内圆柱后，双击测量面板直径或点「编辑孔径」进入孔编辑。 | 仅适用于可匹配的孔口与内圆柱；圆角弧、三点圆与剖切截线隐藏该入口。 |

## 功能与使用

以下版本号表示修改版功能首次提供的版本。使用前从上方下载页确认对应版本是否已发布。

### 测量

- **普通测量**。选中模型，打开「测量」（U），按需选择点、边、面或圆。按住 Shift 可选取特征上的点。普通测量可查看距离和角度，也可选取已识别圆的圆心作为测量点。
- **圆/圆角测量**。在「测量模式」中选择「圆/圆角测量」（原「圆测量」）。在 2.9.7.11 或 SLA 编辑器中，使用「三点测圆」复选框进入。Windows FFF 默认自动识别整圆和圆角弧（包括无需剖切的 `R0.5` 等小圆角与 3 段 90°/拆分条带圆角，采用 PCA 平面与几何最小二乘精修），悬停与锁定均在圆心处显示琥珀/青色圆环与 `Ø直径 (R半径)` 悬浮尺寸胶囊，锁定后未钉住仍可在其他圆/圆角上持续悬停预览。识别失败时可关闭自动识别切换三点取样（吸附可见网格顶点，也可用于椭圆或倒角边）。
- **基准面垂直距（2.9.7.12）**。在 Windows FFF 编辑器中选择「垂直距离」，单击面锁定基准。移动鼠标实时显示目标点到基准面的垂线与悬浮距离胶囊，单击锁定读数；钉住后自动清除当前目标点并保留基准面，可继续连续选取新目标（按住 Shift 吸附可见顶点）。对于斜面，距离随取点位置而变。Esc 或退格键可依次清除目标和基准。
- **圆心距（2.9.7.12）**。在 Windows FFF 编辑器中选择「圆心距」，默认自动捕捉圆心，依次点击两个高亮圆边。识别不到圆边时，在「取圆方式」中切换到「三点取圆」。图形区标出两圆各自的 `Ø` 胶囊、三维中心距、沿打印平台坐标轴的带符号 ΔX、ΔY、ΔZ 和两圆面法线夹角 α。侧栏提供以第一圆为基准的面内投影距、轴向偏移和直径差，以及「钉住项」复选框（`3D`、`ΔX`、`ΔY`、`ΔZ`、`α`，默认勾选 `ΔX/ΔY/ΔZ`）。点击「钉住已选」在单次撤销快照内添加勾选项并保留第一圆以便连续测 A→B、A→C。用「重选第二圆」复用第一圆，用「重新测量」清空两圆。
- **倒角测量**。在 Windows FFF 编辑器中选择「倒角测量」，悬停直边倒角斜面或圆孔/外圆锥面倒角即可预览高亮与三维悬浮尺寸胶囊（对称 45° 显示 `C{尺寸} (角度)`，非对称显示斜宽×退让，锥面显示 `Ø外→Ø内 (角度)`），单击锁定后仍可悬停其他倒角对比并直接切换；钉住后自动解锁继续连续测量。
- **常驻测量标注与预览联动（1.0.1）**。全部 5 种测量模式均支持将结果钉住为视口常驻标注（单次撤销、可逐条开关/删除/清空，退出测量后默认继续显示）：已钉住的圆/圆角直径以整圈圆环 + 圆心点显示，与悬停预览一致；圆心距 `ΔX / ΔY / ΔZ` 以红/绿/蓝正交分线段显示并支持标签重叠避让；数据随 3MF `v1/v2` 保存（仅含 `Center3D` 时保持 `v1` 兼容）。在「面编辑」「孔编辑」「倒角/圆角」预览期间，受影响的常驻标注以琥珀色实时显示 `旧值 → 新值 (Δ)`。
- **悬垂坡角（2.9.7.12）**。在 Windows FFF 的测量面板勾选「显示悬垂坡角」，转动视角露出模型底面。指针移到朝下的模型表面时，坡角会浮现在指针旁，侧栏同时显示读数。水平悬空面为 0°，越接近竖直越接近 90°。朝上表面、竖直面和剖切填充无读数。实际支撑可在切片预览中查看。
- **单位**。长度与坐标读数及剖切偏移随英寸设置换算，单位显示为 `in` 或 `mm`。角度使用度。

2.9.7.12 的新测量功能适用于选中的一个零件实例，可在该实例内的多个体之间测量。

圆/圆角测量、圆心距、垂直距离和倒角测量都支持左键轻点取样、左键拖动旋转、右键或中键拖动平移及滚轮缩放。移动视角时保留已完成的取点和基准。

### 剖切与透明度

- **单平面和复合平面剖切**。点击左侧剖切立方体图标，选择 YZ、XZ 或 XY 主平面并调整位置和方向。复合剖切添加第二个正交平面，在视图中隐藏两平面共同限定的一角。可关闭剖切填充，点击「等轴测」恢复标准视角。反转剖切保持相机朝向。剖切只影响视图，打开切割等工具时会暂停，关闭后可恢复。
- **剖视测量**。测量模式可用在单剖和复剖。关闭填充后仍可量模型及切口边界。拖动剖切滑块时暂停拾取，普通测量在调整后需重新选取。自 2.9.7.12 起，锁定的真实几何基准在剖切移动后仍可使用，被裁掉时会显示隐藏状态，圆心距的跨圆标注也会暂时收起。依赖剖切几何的基准在切面改变后需重选。换件、变换或替换网格后也需重新选取。
- **分级透明度（2.9.7.11）**。Windows FFF 编辑器支持为整个实例、多个体、同一网格中独立的封闭实体、连通平面及识别出的圆柱孔壁设置 0–100% 透明度。细一级的设置优先。设置可随撤销及 3MF 项目保存，切片结果保持一致。自 2.9.7.14 起，替换或重新加载网格时保留体级设置，并清除失效的面与独立实体设置。2.9.7.12 的测量面板也提供「穿透透明层选取」。开启后，优先选取射线上最近的不透明面，底面也可选。射线上只有半透明面时，可选取背向视角的半透明面。100% 透明的面会被跳过。

### 网格编辑与摆放

- **面编辑（2.9.7.13）**。在 Windows FFF 编辑器选中一个独立的闭合单体，打开测量与倒角圆角旁的「面编辑」。选操作和目标，输入尺寸后点「预览」。默认显示蓝色结果模型和橙色原轮廓，也可原位切换查看修改前、修改后的完整形状。确认后点「应用」。偏移方向可选所选面法线或零件 X、Y、Z 轴。沿轴输入的是轴向距离，偏移后的平面与原面平行。大网格的小范围偏移可复用同一模型的自交校验数据。长度按 mm/in 设置显示。当前会话可撤销，保存 3MF 后可从编辑结果继续选面或切片。
  - **编辑面**。橙色填充表示选区，青色表示基准。偏移面可拖动或输入带符号的距离，可识别的外缘平面倒角会随所选面移动。基准面定位用平行面确定法向间距，选「设为齐平」可使两面共面。旋转面选目标面边界的直边作轴。平移特征时点选顶面和侧面，用视口手柄在底座平面内平移或旋转。
  - **编辑孔**。点击直通孔、平底盲孔、圆柱沉孔、锥形沉头孔或台阶孔的内壁，每一级孔径都有独立输入。锥形沉头保留深度，锥角由两端直径确定。移孔可拖动红 X、绿 Y、蓝 Z 轴手柄，位移沿各轴在孔口平面上的投影累加。沿孔轴的方向灰显。角度环和「方向角」输入框用于调整平面内的位移方向。使用基准边时，可指定孔心到边的垂直距离，沿边坐标保留。移动开口面时，孔底和台阶仍在原位置。
  - **适用条件**。特征平移针对连接同一平面底座、可重建交界的面组。孔编辑针对可从网格识别的同轴圆孔。预览会拒绝穿壁、相交、非闭合或存在自交的结果。应用前会提示需要清除的面级涂绘。
- **STL 倒角与圆角（2.9.7.11）**。在 Windows FFF 编辑器可直接选边，也可通过两点辅助选择完整直棱、自动识圆或三点辅助选择完整圆柱孔口/外圆（孔口识别基于无量纲转角判据，支持大尺寸零件上的高细分小孔如 720 段 Ø2.5 mm，并继续跳过 `< 24` 段粗网格圆）。输入毫米尺寸，检查预览后应用。应用时生成完整结果，可一次撤销整批修改。支持符合几何条件的共面相接直边和矩形/多边形闭环。程序检查加工尺寸、干涉和网格有效性。加工后可保存 3MF 或导出 STL。
- **旋转与摆放**。打开「旋转」（R），单击轴手柄正向旋转 90°，拖动可自由旋转。侧栏「旋转（相对）」使用固定基准，同一轴从 30° 改为 45° 时，最终相对基准为 45°。同实例重新选中时可恢复读数。点击「设为旋转基准」可保持姿态并归零。选中完整模型后，点击「自动朝向并居中」可用凸包最大支撑面贴底，并将模型居中放到当前打印平台。

### Windows 安装与验证

安装 `*-Setup.exe`，或解压 `*-Portable.zip` 到可写目录后运行 `prusa-slicer.exe`。安装包沿用原 AppId，支持覆盖升级并保留用户预设。应用升级提示读取本项目的 GitHub 正式发布，点击提示可打开发布页。需要时通过「配置 → 配置向导」设定打印机和材料。发布页同时提供对应的完整源码 `*-Source.zip` 和三个包的 `SHA256.txt`。

Windows CI 检查复合剖切着色器、几何与透明度回归、编译、安装、覆盖升级和命令行启动。真实 STL 的交互取点和显卡显示在本地试用版中验收。本地编译可参考下方上游 Windows 指南。

### 功能文档维护

每次新增、修改或移除面向用户的功能，都在同一改动中更新本 README 的功能清单和用法。验收时核对操作入口、版本和适用范围，再将代码与 README 一同更新到 GitHub。

---


![PrusaSlicer logo](/resources/icons/PrusaSlicer.png?raw=true)

# PrusaSlicer

You may want to check the [PrusaSlicer project page](https://www.prusa3d.com/prusaslicer/).
Prebuilt Windows, OSX and Linux binaries are available through the [git releases page](https://github.com/prusa3d/PrusaSlicer/releases) or from the [Prusa3D downloads page](https://www.prusa3d.com/drivers/). There are also [3rd party Linux builds available](https://github.com/prusa3d/PrusaSlicer/wiki/PrusaSlicer-on-Linux---binary-distributions).

PrusaSlicer takes 3D models (STL, OBJ, AMF) and converts them into G-code
instructions for FFF printers or PNG layers for mSLA 3D printers. It's
compatible with any modern printer based on the RepRap toolchain, including all
those based on the Marlin, Prusa, Sprinter and Repetier firmware. It also works
with Mach3, LinuxCNC and Machinekit controllers.

PrusaSlicer is based on [Slic3r](https://github.com/Slic3r/Slic3r) by Alessandro Ranellucci and the RepRap community.

See the [project homepage](https://www.prusa3d.com/slic3r-prusa-edition/) and
the [documentation directory](doc/) for more information.

### What language is it written in?

All user facing code is written in C++.
The slicing core is the `libslic3r` library, which can be built and used in a standalone way.
The command line interface is a thin wrapper over `libslic3r`.

### What are PrusaSlicer's main features?

Key features are:

* **multi-platform** (Linux/Mac/Win) and packaged as standalone-app with no dependencies required
* complete **command-line interface** to use it with no GUI
* multi-material **(multiple extruders)** object printing
* multiple G-code flavors supported (RepRap, Makerbot, Mach3, Machinekit etc.)
* ability to plate **multiple objects having distinct print settings**
* **multithread** processing
* **STL auto-repair** (tolerance for broken models)
* wide automated unit testing

Other major features are:

* combine infill every 'n' perimeters layer to speed up printing
* **3D preview** (including multi-material files)
* **multiple layer heights** in a single print
* **spiral vase** mode for bumpless vases
* fine-grained configuration of speed, acceleration, extrusion width
* several infill patterns including honeycomb, spirals, Hilbert curves
* support material, raft, brim, skirt
* **standby temperature** and automatic wiping for multi-extruder printing
* [customizable **G-code macros**](https://github.com/prusa3d/PrusaSlicer/wiki/PrusaSlicer-Macro-Language) and output filename with variable placeholders
* support for **post-processing scripts**
* **cooling logic** controlling fan speed and dynamic print speed

### Development

If you want to compile the source yourself, follow the instructions on one of
these documentation pages:
* [Linux](doc/How%20to%20build%20-%20Linux%20et%20al.md)
* [macOS](doc/How%20to%20build%20-%20Mac%20OS.md)
* [Windows](doc/How%20to%20build%20-%20Windows.md)

### Can I help?

Sure! You can do the following to find things that are available to help with:
* Add an [issue](https://github.com/prusa3d/PrusaSlicer/issues) to the github tracker if it isn't already present.
* Look at [issues labeled "volunteer needed"](https://github.com/prusa3d/PrusaSlicer/issues?utf8=%E2%9C%93&q=is%3Aopen+is%3Aissue+label%3A%22volunteer+needed%22)

### What's PrusaSlicer license?

PrusaSlicer is licensed under the _GNU Affero General Public License, version 3_.
The PrusaSlicer is originally based on Slic3r by Alessandro Ranellucci.

### How can I use PrusaSlicer from the command line?

Please refer to the [Command Line Interface](https://github.com/prusa3d/PrusaSlicer/wiki/Command-Line-Interface) wiki page.

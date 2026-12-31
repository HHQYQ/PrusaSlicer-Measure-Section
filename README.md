# PrusaSlicer Measure & Section

基于 PrusaSlicer **2.9.7 稳定版**的独立修改版，提供测量与常驻标注、剖切、分级透明查看、STEP 解析拓扑、侧栏特征状态树以及 STL/STEP 面、孔与边缘编辑功能。保留上游 AGPL-3.0-or-later 许可。

## Windows x64 下载

**当前正式版为 1.0.3（基于 PrusaSlicer 2.9.7，PE 文件版本 1.0.3.0）**。覆盖安装可保留打印机预设。使用便携版时，解压后运行 `prusa-slicer.exe`。已移除启动自动检查应用更新，可按需手动检查本项目 GitHub Releases。

- [Windows x64 安装包](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/download/v1.0.3.0/PrusaSlicer-1.0.3.0-Three-Point-Circle-x64-Setup.exe)
- [便携版 ZIP](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/download/v1.0.3.0/PrusaSlicer-1.0.3.0-Portable.zip)
- [正式发布说明、对应源码和 SHA-256 校验](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/tag/v1.0.3.0)
- [最近一次已发布的正式版](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/latest)

## 1.0.3 更新内容

- **独立孔管理器与工程基准坐标系**：左侧工具栏新增「孔管理器」浮动面板，支持按体局部坐标定义并随 3MF/Undo 持久化工程基准（`+Z` 面 / 原点 / `+X` 轴）；按不同朝向面独立分字母编号（当前基准面 `H#`，其余各面 `A#`/`B#`/`C#`…，支持一键按基准重排与重载防补位）；提供「全部孔位」总表、彩色「所在面」列、多维筛选联动 3D 孔号浮标、表头升降序排序、双向高亮与「转到孔编辑」跳转。
- **全孔型完整尺寸、锥形钻尖盲孔与倒角/圆角独立标注**：支持通孔、平底盲孔、118° 锥形钻尖盲孔（同步兼容孔编辑改径/移孔）、柱形沉孔（全深不被倒角/圆角截短）、锥形沉头孔与阶梯孔；按 20% 比例规则区分孔口倒角与锥形沉头并拟合相切圆角半径 `R`；修复实模圆角切线缝与微三角形漏检。
- **中英文双语 CSV 导出**：默认输出 UTF-8 带 BOM 的中英文双语表格（Excel 直接打开不乱码），涵盖所在面、通盲、沉孔参数、倒角/圆角数量及 `S1…Sn` 全部分段明细。
- **共享识别核心与特征树提速**：收敛 `GeometryRecognition` 共享识别与缓存核心，补充直接选边未命中诊断提示，特征树升级 8 槽 LRU 前缀缓存（`P95 ≈ 11.5 ms`）；补齐全部简体中文译文（MO `5,277` 条，零漏译），8 组原生 CTest、几何门禁与实模验收全部通过。

## 1.0.2 更新内容

- **STEP 解析拓扑直通（`StepTopology`）**：导入 STEP 时保留精确圆柱、圆锥与平面解析信息，随变换、3MF 与面/边编辑自动传递，在测量、面编辑、孔编辑与倒角/圆角工具中直接消费精确半径与法向。
- **侧栏特征状态树与配方重放（`MeshEditRecipe`）**：对象列表下方新增特征状态树，支持单步抑制/恢复、双击参数回改、失效步骤替换修复、增量缓存取消与 3D 悬停高亮，随 3MF / Undo 持久化；替换 STL 时支持 90° 自动对齐与安全重放。
- **高密度圆孔倒角/圆角修复与缓存提速**：修复 STL 内部对角线误判导致的孔壁深度与上限偏小问题并新增限制来源提示与批量限制边高亮；修复 720+ 段圆孔布尔失败与端盖翻折；新增持久缓存、后台预识别与并行扫描。
- **高密度圆孔测量、三目标捕捉与测量驱动改孔**：倒圆角后可分别捕捉**圆角外边缘**、**圆角弧半径（`R`）**与**内孔圆柱（`Ø`）**，新增来源精度提示及自动识圆后直达「编辑孔径」；修复带圆角孔倒角后常驻内孔/圆角标注重绑定误失效问题。
- **工程清理与全套回归**：清理冗余自动下载器与 8 处潜在缺陷，补齐全部简体中文翻译（MO `5,158` 条，零漏译），7 组原生 CTest、几何门禁与实模验收全通过。

## 主要功能

### 圆/圆角测量、倒角测量与常驻标注

圆/圆角测量自动识别整圆、内孔圆柱与圆角弧（倒圆角后可分别捕捉**圆角外边缘**、**圆角弧半径 `R`**与**内孔圆 `Ø`**），显示来源精度提示，锁定孔圆后可双击直径直达「编辑孔径」。圆心距支持三维中心距、ΔX/ΔY/ΔZ 和法线夹角，可勾选钉住并保留第一圆连续测量。倒角测量支持直边与高密度圆孔锥面。全部 5 种测量模式均支持钉住为常驻标注，并在编辑预览期间实时显示 `旧值 → 新值 (Δ)` 及应用后自动重绑定。

![圆 A 与圆 B 的三点取样、三维中心距、坐标偏移和法线夹角示意](doc/measure-section/circle-distance.png)

### 垂直距离与悬垂坡角

锁定基准面后连续测量点到面的垂直距离。指向朝下的模型面时，可在指针旁读取相对打印平台的坡角。

![点到基准面的垂直距离与指针旁的悬垂坡角示意](doc/measure-section/vertical-and-overhang.png)

### 单平面与复合平面剖切

沿主平面剖看模型，可调位置、反转方向、切换填充，并在剖视中测量可见几何。

![单平面剖切和两个正交平面的复合剖切示意](doc/measure-section/section-views.png)

### 分级透明度与穿透选取

可按整件、实体或面调整透明度。测量和透明度工具均可透过半透明前表面拾取内部几何或底面。

![穿过半透明表面拾取内部不透明实体和半透明底面示意](doc/measure-section/pick-through.png)

### STEP 解析拓扑与侧栏特征状态树

导入 STEP 模型时保留精确平面、圆柱与圆锥解析拓扑，并随 3MF、变换和编辑步骤自动传递。对象列表下方提供特征状态树，支持单步抑制/恢复、双击步骤参数回改、失效步骤替换修复、增量缓存取消与 3D 悬停高亮；替换 STL 时可自动检测 90° 旋转与平移对齐并安全重放。

### 面编辑、独立孔编辑与孔管理器（工程基准）

「面编辑」支持沿法线或零件坐标轴偏移（提供「外缘倒角跟随移动」开关）、基准面齐平、绕直边旋转与特征平移，并提供动态范围提示。「孔编辑」作为独立入口，支持通孔/平底盲孔/锥形钻尖盲孔/沉孔/沉头孔/阶梯孔各级孔径或 `ΔØ` 批量调整、逐孔排除以及按轴手柄/基准边移孔。应用前可原位对比修改前后形状。

新增独立「孔管理器」（位于左侧「孔编辑」旁，1.0.3 起提供），支持交互定义并持久化零件工程基准坐标系（`+Z` 基准面 / 原点 / `+X` 轴，支持 3MF 与 Undo/Redo）；按不同朝向面自动分字母编号（当前基准面 `H#`，其余各面独立 `A#`/`B#`/`C#`…，支持按当前基准一键重排与重载防补位）；提供「全部孔位」总表、彩色「所在面」区分、多维筛选（所在面/直径/孔型/状态）联动 3D 孔号浮标、点击表头升降序排序、表格 ↔ 3D 双向高亮与「转到孔编辑」快捷跳转；完整展示柱形沉孔全深、锥形钻尖盲孔（如 118° 钻底）、孔口倒角与圆角明细，并支持导出带 UTF-8 BOM 的中英文双语 CSV（Excel 直接打开无乱码）。

### 倒角与圆角

支持直棱、圆柱孔口（含高细分大件小孔与 720+ 段圆孔）及一键选择贴床外底边，提供预检上限来源明细、批量限制边高亮定位与持久缓存加速；预览后批量应用，可单步撤销并保存为 3MF 或导出 STL。

![等距倒角和固定半径圆角的加工轮廓示意](doc/measure-section/chamfer-fillet.png)

### 旋转与摆放

支持单击轴手柄旋转 90°、拖动自由旋转、设置相对旋转基准，以及自动贴床居中。

![轴手柄旋转 90 度和模型贴床居中示意](doc/measure-section/rotation-placement.png)

## 使用与源码

- [完整中文使用说明](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/blob/codex/prusaslicer-2.9.7-three-point-circle/README.md)
- [修改版源码分支](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/tree/codex/prusaslicer-2.9.7-three-point-circle)
- [Windows 构建、剖切着色器和覆盖升级验证](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/actions/workflows/build_windows.yml)

`master` 分支保留上游开发代码。编译本修改版请使用上述源码分支，或下载发布页对应的源码包。

每次功能更新均在本页同步记录，完整操作说明见修改版文档。

---

![PrusaSlicer logo](/resources/icons/PrusaSlicer_128px.png)

# PrusaSlicer

PrusaSlicer enables you to take your 3D models, generate 3D printing instructions and send them to your 3D printer. It supports both FDM 3D printers and mSLA 3D printers. It is developed by [Prusa Research](https://www.prusa3d.com/) and apart from Prusa printers it supports machines from a wide variety of manufacturers.

PrusaSlicer is originally based on [Slic3r](https://github.com/Slic3r/Slic3r) by Alessandro Ranellucci and the RepRap community.

## Installation

The **recommended installation method** is to go to the [PrusaSlicer project page](https://www.prusa3d.com/prusaslicer/) and download and install the software by following the instructions there.

**Alternatively**, for Windows and macOS, you can download the software directly from the [GitHub releases page](https://github.com/prusa3d/PrusaSlicer/releases). For Linux, PrusaSlicer is currently distributed exclusively through [Flathub](https://flathub.org/en/apps/com.prusa3d.PrusaSlicer).

If you prefer, you can always build PrusaSlicer yourself from source. See the [documentation](doc/Build.md) to learn how to do it.

### Main features

* Set the **printing parameters** with precision - from settings affecting the **whole print** down to **single-layer adjustments**.
* Modify your objects before printing to best suit your needs, you can **paint**, **cut**, **arrange** and do **many more** directly in PrusaSlicer.
* Open **multiple projects** at once, each containing **multiple beds** (each with potentially **different settings**).
* Make full use of **multi-material printing**
* Use your **preferred method to send your prints to the printer**, PrusaSlicer supports a wide range of possibilities.
* **View the generated print instructions** in an advanced **3D preview**.
* You can make use of the **command-line interface** to use **PrusaSlicer without GUI** in your automation setups.
* If you want, you **can make use of the integration** with [PrusaConnect](https://connect.prusa3d.com/) and [Printables](https://www.printables.com) to greatly simplify your workflow.

### Reporting a bug

Did you find a bug? Bugs can be reported in our [GitHub issue tracker](https://github.com/prusa3d/PrusaSlicer/issues), but **first make sure your report complies with the [Issue tracker policy](https://github.com/prusa3d/PrusaSlicer?tab=contributing-ov-file#issue-tracker-policy)**. **Are you not sure?** Get in touch in our [GitHub Discussions](https://www.github.com/prusa3d/discussions), before filing a bug report in the issue tracker. You can always file a bug report later, once you have more confidence.

### How to get in touch

We maintain a [GitHub Discussions](https://www.github.com/prusa3d/discussions) page in this repository to be used for **general discussions**, **questions** and **feature requests**. Furthermore, there is an announcements category, which we use to communicate with you directly.

### Pull requests

Read our [contribution guide](.github/CONTRIBUTING.md) to get more information.

### Technical stack

All of PrusaSlicer is written in C++, using CMake as the build system. The code assumes that the compiler supports C++20.

The slicing backend heavily relies on [Clipper](https://www.angusj.com/clipper2) by Angus Johnson, which handles polygon boolean operations, offsets and similar. [Eigen](https://libeigen.gitlab.io/) library is used for basic types and linear algebra calculations.

[wxWidgets](https://wxwidgets.org) library is used to handle GUI windows and events across platforms. Most of the UI is implemented using a custom OpenGL-based UI toolkit based on the [Yoga layout engine](https://github.com/facebook/yoga) and [Dear ImGui](https://github.com/ocornut/imgui), which makes it platform-independent.

The application uses many other libraries. You can see the [deps/](deps/) and [bundled_deps/](bundled_deps/) folders in the source tree to see the complete list. We are grateful to the authors and maintainers for open-sourcing their work.

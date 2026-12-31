# PrusaSlicer Measure & Section

这是基于 PrusaSlicer **2.9.7 稳定版**的独立修改版，保留上游 AGPL-3.0-or-later 许可。

- [下载 Windows x64 安装包和便携版](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/latest)
- [修改版源码](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/tree/codex/prusaslicer-2.9.7-three-point-circle)
- [Windows 构建与安装验证](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/actions/workflows/build_windows.yml)

## [1.0.3 更新说明](https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/tag/v1.0.3.0)

本版本采用独立版本号 **1.0.3**（PE 文件版本 **1.0.3.0**，标注基于 PrusaSlicer **2.9.7**），内部预设兼容版本保持 `2.9.7`。

- **独立孔管理器与工程基准坐标系（`HoleTable` / `EngineeringDatum`）**。左侧工具栏紧邻「孔编辑」新增「孔管理器」独立浮动面板：支持按体局部坐标交互定义工程基准（`+Z` 基准面、原点、`+X` 轴及翻转/反向，随 3MF 与 Undo 持久化）；按不同朝向面自动分字母编号（当前基准面 `H#`，其余各面依次 `A#`/`B#`/`C#`…，支持「按当前基准重排编号」与重载防补位）；提供「全部孔位」总表、彩色「所在面」列、多维筛选（所在面/直径/孔型/状态）联动 3D 孔号浮标、点击表头升降序排序、表格 ↔ 3D 双向高亮与一键「转到孔编辑」。
- **全孔型尺寸细化、锥形钻尖盲孔与孔口倒角/圆角独立标注**。覆盖通孔、平底盲孔、**锥形钻尖盲孔（如 118° 钻底，孔编辑同步支持改径与移孔）**、柱形沉孔、锥形沉头孔与阶梯孔；柱形沉孔显示完整沉孔深度（不被孔口倒角/圆角截短）及实际直壁长；按径向宽度 `≤ 相邻直径 20%` 区分孔口倒角与锥形沉头并拟合相切圆角半径 `R`；修复实模圆角切线缝起伏与缝隙微三角形漏检。
- **中英文双语 CSV 导出**。「导出 CSV」默认输出带 UTF-8 BOM 的中英文双语表格（Excel 直接打开无乱码），包含双语表头、所在面、通盲、沉孔参数、倒角/圆角计数及全部 `S1…Sn` 分段明细。
- **共享几何识别核心、未命中诊断与特征树加速**。收敛 `GeometryRecognition` 共享核心与缓存；直接选边/识圆未命中时给出明确诊断与建议；特征状态树升级 8 槽 LRU 前缀缓存（`P95 ≈ 11.5 ms`）与快速取消；中文译文 `5,277` 条零漏译，8 组原生 CTest、几何门禁与实模验收全通过。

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
- **圆/圆角测量**。在「测量模式」中选择「圆/圆角测量」（原「圆测量」）。Windows FFF 默认自动识别整圆、内孔圆柱壁和圆角弧（包括无需剖切的 `R0.5` 等小圆角、3 段 90°/拆分条带圆角与 720+ 段高密度圆孔，采用 PCA 平面与几何最小二乘精修）：倒圆角后的圆孔支持分别捕捉**顶面圆角外边缘（`Ø`）**、**圆角弧面半径（`R (Ø)`）**与**内孔圆柱（`Ø`）**，同轴浮标自动避让不重叠。侧栏区分显示 STEP 圆柱、网格拟合、三点圆和剖面来源及局部径向偏差；锁定单个零件的孔口或内圆柱后，可双击面板直径或点击「编辑孔径」直达孔编辑（圆角弧、三点圆与剖切截线隐藏该入口）。识别失败时可关闭自动识别切换三点取样。
- **基准面垂直距（2.9.7.12）**。在 Windows FFF 编辑器中选择「垂直距离」，单击面锁定基准。移动鼠标实时显示目标点到基准面的垂线与悬浮距离胶囊，单击锁定读数；钉住后自动清除当前目标点并保留基准面，可继续连续选取新目标（按住 Shift 吸附可见顶点）。对于斜面，距离随取点位置而变。Esc 或退格键可依次清除目标和基准。
- **圆心距（2.9.7.12）**。在 Windows FFF 编辑器中选择「圆心距」，默认自动捕捉圆心（含圆角外缘与内孔圆柱），依次点击两个高亮圆边。识别不到圆边时，在「取圆方式」中切换到「三点取圆」。图形区标出两圆各自的 `Ø` 胶囊、三维中心距、沿打印平台坐标轴的带符号 ΔX、ΔY、ΔZ 和两圆面法线夹角 α。侧栏提供以第一圆为基准的面内投影距、轴向偏移和直径差，以及「钉住项」复选框（`3D`、`ΔX`、`ΔY`、`ΔZ`、`α`，默认勾选 `ΔX/ΔY/ΔZ`）。点击「钉住已选」在单次撤销快照内添加勾选项并保留第一圆以便连续测 A→B、A→C。用「重选第二圆」复用第一圆，用「重新测量」清空两圆。
- **倒角测量（1.0.0 / 1.0.2）**。在 Windows FFF 编辑器中选择「倒角测量」，悬停直边倒角斜面或圆孔/外圆锥面倒角（支持 720+ 段高密度圆孔锥面）即可预览高亮与三维悬浮尺寸胶囊（对称 45° 显示 `C{尺寸} (角度)`，非对称显示斜宽×退让，锥面显示 `Ø外→Ø内 (角度)`），单击锁定后仍可悬停其他倒角对比并直接切换；钉住后自动解锁继续连续测量。
- **常驻测量标注与预览联动（1.0.1 / 1.0.2）**。全部 5 种测量模式均支持将结果钉住为视口常驻标注（单次撤销、可逐条开关/删除/清空，退出测量后默认继续显示）：已钉住的圆/圆角直径以整圈圆环 + 圆心点显示，圆角弧以 `R (Ø)` 标注；圆心距 `ΔX / ΔY / ΔZ` 以红/绿/蓝正交分线段显示并支持标签重叠避让；数据随 3MF `v1/v2` 保存（仅含 `Center3D` 时保持 `v1` 兼容）。在「面编辑」「孔编辑」「倒角/圆角」预览期间，受影响的常驻标注以琥珀色实时显示 `旧值 → 新值 (Δ)`；应用倒角/圆角后，基于真实曲面采样与直接圆柱匹配自动重绑定未切割的内孔与圆角弧标注，并准确区分孔口、圆角与倒角失效提示。
- **悬垂坡角（2.9.7.12）**。在 Windows FFF 的测量面板勾选「显示悬垂坡角」，转动视角露出模型底面。指针移到朝下的模型表面时，坡角会浮现在指针旁，侧栏同时显示读数。水平悬空面为 0°，越接近竖直越接近 90°。朝上表面、竖直面和剖切填充无读数。实际支撑可在切片预览中查看。
- **单位**。长度与坐标读数及剖切偏移随英寸设置换算，单位显示为 `in` 或 `mm`。角度使用度。

2.9.7.12 的新测量功能适用于选中的一个零件实例，可在该实例内的多个体之间测量。

圆/圆角测量、圆心距、垂直距离和倒角测量都支持左键轻点取样、左键拖动旋转、右键或中键拖动平移及滚轮缩放。移动视角时保留已完成的取点和基准。

### 剖切与透明度

- **单平面和复合平面剖切**。点击左侧剖切立方体图标，选择 YZ、XZ 或 XY 主平面并调整位置和方向。复合剖切添加第二个正交平面，在视图中隐藏两平面共同限定的一角。可关闭剖切填充，点击「等轴测」恢复标准视角。反转剖切保持相机朝向。剖切只影响视图，打开切割等工具时会暂停，关闭后可恢复。
- **剖视测量**。测量模式可用在单剖和复剖。关闭填充后仍可量模型及切口边界。拖动剖切滑块时暂停拾取，普通测量在调整后需重新选取。自 2.9.7.12 起，锁定的真实几何基准在剖切移动后仍可使用，被裁掉时会显示隐藏状态，圆心距的跨圆标注也会暂时收起。依赖剖切几何的基准在切面改变后需重选。换件、变换或替换网格后也需重新选取。
- **分级透明度（2.9.7.11）**。Windows FFF 编辑器支持为整个实例、多个体、同一网格中独立的封闭实体、连通平面及识别出的圆柱孔壁设置 0–100% 透明度。细一级的设置优先。设置可随撤销及 3MF 项目保存，切片结果保持一致。自 2.9.7.14 起，替换或重新加载网格时保留体级设置，并清除失效的面与独立实体设置。2.9.7.12 的测量面板也提供「穿透透明层选取」。开启后，优先选取射线上最近的不透明面，底面也可选。射线上只有半透明面时，可选取背向视角的半透明面。100% 透明的面会被跳过。

### 网格编辑、特征树与摆放

- **STEP 解析拓扑直通与侧栏特征状态树（1.0.2）**。导入 STEP 模型时保留精确平面、圆柱与圆锥解析拓扑，在测量、面编辑、孔编辑与倒角/圆角中直接消费精确尺寸并随 3MF / 编辑步骤自动重映射传递。左侧对象列表下方新增「特征状态树」，记录面编辑、孔编辑与倒角/圆角历史并随 3MF 和 Undo/Redo 持久化：
  - 支持单步勾选抑制/恢复、悬停 3D 视口高亮对应特征、双击已启用步骤直接回改参数并增量重建（支持进度显示与随时取消）。
  - 替换 STL 时自动检测 90° 旋转与平移对齐（~50 ms），确认后保留贴床位置并按步骤重放；若某步失效，可用原工具重选同类几何后点击「修复」原位替换。
- **面编辑（2.9.7.13 / 1.0.2）**。在 Windows FFF 编辑器选中一个独立的闭合单体，打开「面编辑」。支持偏移面（法向或零件 X/Y/Z 轴向，提供「外缘倒角跟随移动」开关，默认关闭）、基准面定位/「设为齐平」、选直边作轴旋转面以及底座平面内平移/旋转特征；斜面偏移与旋转面自动显示基于邻接几何的动态范围提示。预览默认显示蓝色结果模型与橙色原轮廓，可原位切换对比修改前后形状。
- **孔管理器与工程基准（1.0.3）**。选中零件后，点击左侧「孔编辑」旁的「孔管理器」（独立浮动面板，支持拖动与缩放）。
  - **工程基准坐标系**：按体（`ModelVolume`）局部坐标随 3MF 与 Undo/Redo 持久化；未自定义时默认回退到零件坐标系并标注「默认基准（可自定义）」。支持交互拾取基准面（`+Z`）、原点（孔心 / 网格顶点 / 平面角点）、`+X` 轴（直边 / 两孔连线 / 主轴方向）以及翻转 `+Z/+X`、反向 `+Y`（保持右手系），3D 视口实时显示基准坐标轴。
  - **按面分字母编号与防补位**：垂直当前基准面的孔使用 `H#`，其余不同朝向面依次独立分配 `A#`、`B#`、`C#`…（不同面不共用字母）；拾取新基准面后可点击「按当前基准重排编号」将新基准面重编为 `H#`（单步撤销）。编号映射随 3MF 持久化，编辑/重网格保持原号，删孔标「缺失」不回收，新孔顺延新号，歧义匹配标「待复核」。
  - **全部孔总表、筛选、排序与 3D 联动**：单张自适应总表展示零件全部孔位，新增彩色「所在面」列（`基准面 (±Z)`、`侧面 (+X/-X/+Y/-Y)`、`斜面 #N`）与倾角列；提供「所在面 / 直径 / 孔型 / 状态」多维筛选与「重置筛选」并同步控制 3D 孔号浮标显示，支持点击任意表头按自然序号、所在面、孔型、主孔径、总深、坐标、倾角或状态升降序排序，支持表格 ↔ 3D 双向高亮及行内「转到孔编辑」快捷跳转。
  - **全孔型尺寸与孔口倒角/圆角/钻尖底明细**：覆盖通孔、平底盲孔、**锥形钻尖盲孔（如 118° 钻底）**、柱形沉孔、锥形沉头孔与阶梯孔。每个物理孔占一行，主孔径取最小圆柱直径，总深沿孔轴量至出口、平底或钻尖顶点；柱形沉孔显示大径 × 孔口到台肩的完整深度（不被孔口倒角或圆角截短）并单独保留实际直壁长度；锥形钻底盲孔显示钻尖深度与包含角（如 `锥形钻底 0.751 / 118.00°`）。点孔号前 `+` 可展开 `S1…Sn` 各段起止直径、距主入口起止深度、轴向长度、径向宽度、半角/包含角与圆角半径。
  - **倒角与锥形沉头判定规则**：入口、出口与内部的倒角和圆角分别标注，避免干扰主孔与沉孔尺寸。孔口锥面径向宽度（两端直径差绝对值的一半）不超过相邻直径的 20% 时初判为倒角，超过时初判为锥形沉头；连续多段相切锥面自动拟合圆角半径 `R`。
  - **中英文双语 CSV 导出**：「导出 CSV」默认输出带 UTF-8 BOM 的中英文双语表格（Excel 直接打开无乱码），保留每孔一行（尺寸 `mm`、角度 `°`），涵盖双语表头、所在面、通盲、主孔直壁长、柱形沉孔直径与深度、倒角/圆角数量，以及完整 `S1…Sn` 分段列组（含 `锥形钻底(ConicalBottom)`、`倒角(Chamfer)`、`圆角(Fillet)` 等双语标记）。
- **孔编辑（1.0.0 / 1.0.2）**。已独立拆出为左侧工具入口（也可在自动识圆测量后双击直径/点击「编辑孔径」或从孔管理器点击「转到孔编辑」直达）。支持直通孔、平底盲孔、锥形钻尖盲孔、圆柱沉孔、锥形沉头孔与台阶孔，支持各级目标孔径或 `ΔØ` 增量调整、同向/全向批量匹配与逐孔排除，以及轴手柄/方向角/基准边移孔；单级孔改径与定向移孔自动给出几何上下限提示。预览拒绝穿壁、相交、非闭合或自交结果，并在应用前提示将清除的面级涂绘。
- **STL / STEP 倒角与圆角（2.9.7.11 / 1.0.0 / 1.0.2）**。支持直接选边、两点辅助选完整直棱、自动识圆/三点辅助选完整圆柱孔口或外圆，以及**一键选择贴床外底边**（可选排除底孔口，具平面轮廓快速路径与象脚/XY 补偿叠加提示）；直接选边未命中时给出明确原因诊断（识别中 / 遮挡 / 离散度不足 `< 24` 段 / 几何不支持）及操作建议。基于共享几何识别核心（`GeometryRecognition`）、无量纲转角判据与圆柱壁追踪，支持大件高细分小孔及 720+ 段圆孔（如 Ø35 `C2` / `R0.5`–`R2`）；侧栏显示预检上限来源明细（平面余量 / 轴向壁深），批量加工时可一键高亮定位限制整批尺寸的瓶颈边；内置持久缓存、后台预识别与并行扫描，重复打开工具毫秒级复用。
- **旋转与摆放**。打开「旋转」（R），单击轴手柄正向旋转 90°，拖动可自由旋转。侧栏「旋转（相对）」使用固定基准，同一轴从 30° 改为 45° 时，最终相对基准为 45°。同实例重新选中时可恢复读数。点击「设为旋转基准」可保持姿态并归零。选中完整模型后，点击「自动朝向并居中」可用凸包最大支撑面贴底，并将模型居中放到当前打印平台。

### Windows 安装与验证

安装 `*-Setup.exe`，或解压 `*-Portable.zip` 到可写目录后运行 `prusa-slicer.exe`。安装包沿用原 AppId，支持覆盖升级并保留用户预设。已移除启动自动检查应用更新，可按需手动检查本项目 GitHub Releases。需要时通过「配置 → 配置向导」设定打印机和材料。发布页同时提供对应的完整源码 `*-Source.zip` 和三个包的 `SHA256.txt`。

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

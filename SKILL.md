---
name: bio-image-measure
description: >-
  针对带比例尺的生物医学与科研图像（如小鼠移植瘤、类器官、3D细胞球、微囊、单细胞/细胞核、菌落、组织切片、显微明场/荧光照片）进行自动比例尺标定、目标自动分割选中，并精确测量长径、短径、Feret直径、等效直径、周长、面积、圆度与多种科研体积估算公式（肿瘤体积、椭球、面积等效球、Feldman等）。当用户需要从生物/医学图片中自动测量目标尺寸、面积或估算体积，或批量分析带比例尺的实验图片时使用本技能。
---

# 生物科研图像自动测量技能（bio-image-measure）

本技能用于对带比例尺（Scale Bar）的生物科研图片进行**自动比例尺识别标定 → 自动目标分割选中 → 全指标几何与形态学测量 → 多公式 3D 体积/表面积估算 → 质控标注图与表格导出**，支持单图及批量文件夹处理，兼容跨平台（Windows / macOS / Linux）及各类主流 Agent Harness。

> 完整数学定义、13 种生物科研体积估算公式、单位换算与文献依据请参阅：[formulas.md](./references/formulas.md)。

---

## 标准执行流程（SOP）

### 第 1 步：观察原图并确认标定信息与样本类型
1. **若当前环境支持视觉/看图工具**：直接查看用户提供的原始图像（若为批量文件夹，先抽检 1~2 张代表图），读取比例尺旁标注的**物理数值与单位**（如 `100 um`、`500 um`、`10 mm`、`1 cm`）及比例尺所在角落位置。
2. **若当前模型为纯文本模型（无视觉输入）或图中无比例尺文字**：向用户询问比例尺对应的物理数值、单位及大致位置（或先以像素 `px` 输出结果，待用户补充标定参数后再换算）。
3. 根据样本视觉特征预选最佳参数：
   - **小鼠离体/皮下移植瘤（白底/垫布彩色照片）**：`--mode color --model xenograft`
   - **明场类器官 / 3D 细胞球 / 菌落（浅背景暗目标）**：`--mode dark --model sphere_area`（或 `prolate`）
   - **荧光显微镜照片（黑背景亮目标）**：`--mode bright --model sphere_area`
   - **光照不均匀的明场显微图**：`--mode adaptive`
   - **目标存在轻微粘连**：附加 `--split-touching`

### 第 2 步：定位 Python 环境并运行测量脚本
脚本位于当前技能目录的相对路径：[measure_bio_image.py](./scripts/measure_bio_image.py)（不要硬编码特定用户的绝对路径）。

1. 自动探测当前系统的 Python 解释器（优先 `python3`，其次 `python` 或系统安装目录中的 Python 3.7+）。
2. 首次运行若提示缺少 `numpy` 或 `cv2`，先安装依赖：
   ```bash
   python -m pip install -r requirements.txt
   ```
3. 运行测量脚本（单图或文件夹均可）：
   ```bash
   python "<技能目录>/scripts/measure_bio_image.py" "<输入图像或文件夹路径>" -o "<输出目录>" --scale-len <比例尺数值> --scale-unit <单位:nm|um|mm|cm> --mode <auto|dark|bright|color|adaptive> --model <xenograft|prolate|sphere_area|feldman|...>
   ```

#### 常用进阶参数速查
- `--scale-region <auto|bottom_right|bottom_left|top_right|top_left|bottom>`：指定比例尺搜索区域。
- `--scale-px <像素数>`：当比例尺不是纯色横条（例如带刻度的直尺照片）时，手动指定已知物理长度对应的像素数。
- `--px-per-unit <像素/单位>`：直接指定标定比例。
- `--roi x,y,w,h`：限定检测区域（支持像素坐标或 `0~1` 归一化比例，用于避开图中的直尺、编号标签或背景边框）。
- `--split-touching --peak-ratio 0.45`：启用距离变换 + 分水岭自动分离粘连目标。
- `--min-area-px 200 --max-area-px 500000 --top-n 10 --exclude-border`：按面积、数量及是否触边过滤噪点。
- `--axis-source <ellipse|feret|rect>`：切换体积公式中 $L, W$ 的来源（默认 `ellipse` 拟合椭圆长短轴；若需对齐游标卡尺可用 `feret`）。
- `--height <数值>` 或 `--height-ratio <比例>`：用于三轴全椭球（`triaxial`）与半椭球（`hemi`）的高度 $H$ 设定。

### 第 3 步：视觉质控复核
运行完成后，优先使用当前环境的图像查看工具打开输出目录中的 `annotated_<原图名>.png` 进行复核（若当前为纯文本模型，请明确提示用户自行打开该图片核对）：
1. **比例尺核验**：检查黄色高亮框是否精准包住比例尺横条、显示的像素长度是否合理。若误检，改用 `--scale-region` 或 `--scale-px` 重跑。
2. **目标分割核验**：检查绿色轮廓、蓝色长径线、红色短径线是否准确贴合生物目标：
   - 漏检或背景误检 → 调整 `--mode`、`--threshold`、`--min-area-px` 或 `--roi`。
   - 多个目标粘连成一个 → 增加 `--split-touching` 并微调 `--peak-ratio`（0.35~0.65）。
   - 内部反光/空泡导致面积缺失 → 默认已开启孔洞填充；若本就是环形目标才加 `--no-fill-holes`。

### 第 4 步：输出科研级测量报告
1. 读取生成的 `summary.md` 与 `measurements.json`，向用户清晰呈现：
   - 标定结果（比例尺像素长度、物理比例因子）
   - 每个编号目标的核心 2D 指标（长径 $L$、短径 $W$、等效圆直径 $D_{\text{eq}}$、最大/最小 Feret 直径、2D 面积 $A$、圆度、长宽比）
   - 针对样本类型的主推荐体积估算值（带友好单位换算，如 $\text{mm}^3$/$\text{mL}$ 或 $\mu\text{m}^3$/$\text{nL}$），并列出常用对照公式结果（如 `0.5*L*W²`、`(π/6)*L*W²`、`面积等效球`、`Feldman 2D` 等）
   - 多目标或批量样本时给出均值 ± 标准差统计
2. 提供生成文件（`annotated_*.png`、`measurements.csv`、`measurements.json`、`summary.md`）的文件路径或链接。

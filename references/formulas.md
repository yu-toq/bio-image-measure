# 生物科研图像形态学与体积估算公式参考手册

本手册整理了生物医学、肿瘤学、类器官/3D细胞球培养、微生物学及常规显微图像分析中常用的 2D 形态学指标与 3D 体积/表面积估算公式。脚本 `scripts/measure_bio_image.py` 会基于像素标定结果自动计算以下所有指标。

---

## 一、比例尺标定与单位换算

### 1. 像素-物理尺寸标定
若比例尺在图像中的像素长度为 $S_{\text{px}}$，其标注的物理长度为 $S_{\text{phys}}$（单位为 $u \in \{\text{nm}, \mu\text{m}, \text{mm}, \text{cm}\}$），则：

$$\text{比例因子 } k = \frac{S_{\text{phys}}}{S_{\text{px}}} \quad (\text{单位/像素})$$

- **长度换算**：$L_{\text{phys}} = L_{\text{px}} \times k$
- **面积换算**：$A_{\text{phys}} = A_{\text{px}} \times k^2$
- **体积换算**：$V_{\text{phys}} = V_{\text{px}} \times k^3$

### 2. 常用生物体积单位换算表

| 基础立方单位 | 等价常用体积单位 | 换算关系 | 常见研究对象 |
| :--- | :--- | :--- | :--- |
| $1\ \mu\text{m}^3$ | $10^{-3}\ \text{pL}$ ($1\ \text{fL}$) | $1\ \text{pL} = 10^3\ \mu\text{m}^3$ | 单个细胞、细胞核、亚细胞器 |
| $10^6\ \mu\text{m}^3$ | $1\ \text{nL}$ ($10^{-3}\ \text{mm}^3$) | $1\ \text{nL} = 10^6\ \mu\text{m}^3$ | 3D 细胞球 (Spheroid)、早期类器官 |
| $1\ \text{mm}^3$ | $1\ \mu\text{L}$ ($10^9\ \mu\text{m}^3$) | $1\ \text{mm}^3 = 1\ \mu\text{L}$ | 小鼠皮下移植瘤、大型类器官、离体组织 |
| $1\ \text{cm}^3$ | $1\ \text{mL}$ ($10^3\ \text{mm}^3$) | $1\ \text{cm}^3 = 1000\ \text{mm}^3$ | 大鼠肿瘤、大体积离体器官/病灶 |

---

## 二、2D 长度、直径与形态学指标（对齐 ImageJ/Fiji 标准）

设目标轮廓的 2D 投影面积为 $A$，周长为 $P$，凸包面积为 $A_{\text{convex}}$。

| 指标名称 | 符号 / 字段名 | 公式 / 定义 | 说明与适用场景 |
| :--- | :--- | :--- | :--- |
| **拟合椭圆长径** | $L$ (`major_axis`) | 最小二乘拟合椭圆的长轴全长 | 抗局部边缘毛刺能力强，默认作为体积计算的主长径 $L$ |
| **拟合椭圆短径** | $W$ (`minor_axis`) | 最小二乘拟合椭圆的短轴全长 | 与长轴正交，默认作为体积计算的主短径/宽径 $W$ |
| **最大 Feret 直径** | $D_{\text{Feret,max}}$ (`feret_max`) | 轮廓任意两点间的最大欧氏距离 | 又称最大卡尺直径，最贴近人工游标卡尺测量 |
| **最小 Feret 直径** | $D_{\text{Feret,min}}$ (`feret_min`) | 平行切线夹住轮廓的最小宽度 | 又称最小卡尺宽度，适合与最大 Feret 直径配对 |
| **最小外接矩形长/宽** | $L_{\text{rect}}, W_{\text{rect}}$ | 旋转最小外接矩形的长边与短边 | 适合矩形、柱状或规整条带目标 |
| **等效圆直径 (ESD)** | $D_{\text{eq}}$ (`equiv_diameter`) | $D_{\text{eq}} = 2\sqrt{\frac{A}{\pi}}$ | 与目标面积相等的圆的直径，高通量球体/细胞筛选常用 |
| **算术平均直径** | $D_{\text{mean}}$ (`mean_diameter`) | $D_{\text{mean}} = \frac{L + W}{2}$ | 椭圆长短径的算术均值 |
| **几何平均直径** | $D_{\text{geo}}$ (`geo_diameter`) | $D_{\text{geo}} = \sqrt{L \cdot W}$ | 用于 Feldman 等体积估算模型 |
| **圆度 (Circularity)** | $C$ (`circularity`) | $C = \frac{4\pi A}{P^2}$ | 范围 $(0, 1]$，完美圆为 1；越接近 0 越细长或边缘越锯齿 |
| **圆形度 (Roundness)** | $R$ (`roundness`) | $R = \frac{4A}{\pi L^2}$ | 对边缘毛刺不敏感，主要反映整体长扁程度 |
| **长宽比 (Aspect Ratio)** | $AR$ (`aspect_ratio`) | $AR = \frac{L}{W}$ | $\ge 1$，反映目标伸长程度 |
| **实心度 (Solidity)** | $S$ (`solidity`) | $S = \frac{A}{A_{\text{convex}}}$ | 反映边界凹陷或出芽（如肠道类器官出芽）程度 |
| **偏心率 (Eccentricity)** | $e$ (`eccentricity`) | $e = \sqrt{1 - \left(\frac{W}{L}\right)^2}$ | 圆为 0，越细长越接近 1 |

---

## 三、3D 体积估算公式大全

> **变量约定**：$L$ 为长径（Major Axis，或可通过参数切换为 $D_{\text{Feret,max}}$），$W$ 为短径/宽径（Minor Axis，或 $D_{\text{Feret,min}}$），$H$ 为第三维高度/厚度（2D 图像中若未实测，通常按几何假设推导或通过 `--height` / `--height-ratio` 指定），$A$ 为 2D 投影面积。

### 1. 肿瘤学经典公式（移植瘤 / 离体肿瘤）

| 公式键名 | 中文名称 | 数学公式 | 几何假设与参考文献 |
| :--- | :--- | :--- | :--- |
| `vol_xenograft_half` | **标准皮下瘤公式（临床前金标准）** | $V = \frac{1}{2} L W^2 = 0.5\, L W^2$ | 假设长椭球且 $H \approx W$，并将 $\pi/6 \approx 0.5236$ 简化为 $0.5$。广泛用于小鼠皮下移植瘤（Ovejera et al., 1978; Tomayko & Reynolds, 1989; Faustino-Rocha et al., 2013）。 |
| `vol_prolate_ellipsoid` | **标准长椭球公式** | $V = \frac{\pi}{6} L W^2 \approx 0.5236\, L W^2$ | 严格的长旋转椭球体（$a=L/2, b=c=W/2$），适用于橄榄球形/长卵形肿瘤与类器官。 |
| `vol_oblate_ellipsoid` | **标准扁椭球公式** | $V = \frac{\pi}{6} L^2 W \approx 0.5236\, L^2 W$ | 严格的扁旋转椭球体（$a=b=L/2, c=W/2$），适用于扁平盘状肿瘤或受压扁平球体（Faustino-Rocha et al., 2013）。 |
| `vol_feldman_2d` | **Feldman 2D 修正椭球公式** | $V = \frac{\pi}{6} (LW)^{3/2} \approx 0.5236\,(LW)^{3/2}$ | 假设缺失的第三维高度等于长短径的几何平均 $H = \sqrt{LW}$。研究表明当缺少高度测量时，对不规则肿瘤常比 $0.5\,LW^2$ 偏差更小（Feldman et al., 2009）。 |
| `vol_triaxial_ellipsoid` | **三轴全椭球公式** | $V = \frac{\pi}{6} L W H \approx 0.5236\, L W H$ | Tomayko & Reynolds (1989) 对比 19 种公式后认定当可获取三维尺寸（如超声/CT/卡尺测高/Z-stack）时最准确的模型。若 2D 图未提供 $H$，按用户指定 `height_ratio`（默认 $H = W$）计算。 |
| `vol_hemi_ellipsoid` | **半椭球 / 贴壁穹顶公式** | $V = \frac{\pi}{12} L W^2 \approx 0.2618\, L W^2$（若给定 $H$ 则为 $\frac{\pi}{12} L W H$） | 适用于贴壁生长、底部扁平呈半球/半椭球穹顶状的皮下瘤或贴壁菌落。 |

### 2. 类器官、3D 细胞球（Spheroid）与细胞常用公式

| 公式键名 | 中文名称 | 数学公式 | 几何假设与适用场景 |
| :--- | :--- | :--- | :--- |
| `vol_sphere_area` | **面积等效球体公式 (ESD Sphere)** | $V = \frac{4}{3}\pi \left(\sqrt{\frac{A}{\pi}}\right)^3 = \frac{4}{3\sqrt{\pi}} A^{3/2} \approx 0.7523\, A^{3/2}$ | **高通量类器官/细胞球显微图像推荐**。直接从 2D 投影面积 $A$ 反推等效球半径，对局部不规则轮廓更稳健。 |
| `vol_sphere_mean_d` | **平均直径球体公式** | $V = \frac{\pi}{6} \left(\frac{L+W}{2}\right)^3$ | 用长短径算术均值作为球直径，适合近似球形的悬浮细胞球。 |
| `vol_sphere_feret` | **最大 Feret 直径球体公式** | $V = \frac{\pi}{6} D_{\text{Feret,max}}^3$ | 按最大外跨径估算外接球体积（通常给出体积上限）。 |
| `vol_area_width` | **面积-短径结合椭球公式** | $V = \frac{2}{3} A W$ | 当轮廓呈椭圆形时 $A = \frac{\pi}{4}LW \Rightarrow \frac{2}{3}AW = \frac{\pi}{6}LW^2$；对于不规则 2D 轮廓，保留真实投影面积 $A$ 并以 $W$ 近似厚度，比纯椭圆拟合更贴合真实轮廓。 |

### 3. 特殊几何体公式（管状、子弹形、锥形等）

| 公式键名 | 中文名称 | 数学公式 | 几何假设与适用场景 |
| :--- | :--- | :--- | :--- |
| `vol_bullet` | **子弹形公式 (Bullet)** | $V = \frac{5\pi}{24} L W^2 \approx 0.6545\, L W^2$ | 圆柱体加半球端帽组合，常用于长条状类器官、导管结构或临床影像学前列腺/长条病灶体积估算。 |
| `vol_cylinder` | **圆柱体公式 (Cylinder)** | $V = \frac{\pi}{4} W^2 L \approx 0.7854\, W^2 L$ | 适用于线虫（如秀丽隐杆线虫）、血管段、神经纤维、柱状芽体等。 |
| `vol_cone` | **圆锥体公式 (Cone)** | $V = \frac{\pi}{12} W^2 L \approx 0.2618\, W^2 L$ | 适用于尖锥状结构（如根尖、锥形芽体）。 |

---

## 四、3D 表面积估算公式

| 字段名 | 名称 | 公式 | 说明 |
| :--- | :--- | :--- | :--- |
| `surf_sphere_area` | **等效球表面积** | $S = 4A = 4\pi r_{\text{eq}}^2$ | 由 2D 投影面积 $A$ 推出的等效球表面积 |
| `surf_ellipsoid_thomsen` | **Knud Thomsen 椭球表面积近似** | $S \approx 4\pi \left(\frac{(ab)^p + (ac)^p + (bc)^p}{3}\right)^{1/p},\ p=1.6075$ | 其中 $a=L/2, b=W/2, c=H/2$，相对误差 $< 1.06\%$，适合评估药物渗透/营养交换表面积 |

---

## 五、不同科研场景的公式选用建议

| 科研样本类型 | 推荐主公式 | 建议备选对照公式 | 备注 |
| :--- | :--- | :--- | :--- |
| **小鼠皮下移植瘤（离体/活体拍照）** | `vol_xenograft_half` ($\frac{1}{2}LW^2$) | `vol_prolate_ellipsoid`, `vol_feldman_2d` | 发文最常用 $\frac{1}{2}LW^2$，审稿人接受度最高 |
| **3D 肿瘤球 / 悬浮类器官（明场/荧光）** | `vol_sphere_area` ($\frac{4}{3\sqrt{\pi}}A^{3/2}$) | `vol_prolate_ellipsoid`, `vol_area_width` | 圆度 $C \ge 0.8$ 时优先面积等效球；若偏椭圆 ($AR > 1.3$) 改用长椭球或 $\frac{2}{3}AW$ |
| **扁平/贴壁肿瘤或菌落** | `vol_hemi_ellipsoid` ($\frac{\pi}{12}LW^2$) | `vol_oblate_ellipsoid` | 如有侧视图测得高度 $H$，优先用三轴公式 |
| **单细胞 / 细胞核** | `vol_sphere_area` 或 `vol_prolate_ellipsoid` | `vol_area_width` | 注意换算为 $\mu\text{m}^3$ 或 $\text{fL/pL}$ |
| **线虫 / 导管 / 柱状组织** | `vol_cylinder` ($\frac{\pi}{4}W^2L$) | `vol_bullet` | 弯曲目标建议注意骨架长度与外接长径的差异 |

---

## 六、主要参考文献

1. **Tomayko, M. M., & Reynolds, C. P. (1989).** Determination of subcutaneous tumor size in athymic (nude) mice. *Cancer Chemotherapy and Pharmacology*, 24(3), 148–154.
2. **Feldman, J. P., Goldwasser, R., Mark, S., Schwartz, J., & Orion, I. (2009).** A mathematical model for tumor volume evaluation using two-dimensions. *Journal of Applied Quantitative Methods*, 4(4), 455–462.
3. **Faustino-Rocha, A., Oliveira, P. A., Pinho-Oliveira, J., et al. (2013).** Estimation of rat mammary tumor volume using caliper and ultrasonography measurements. *Lab Animal*, 42(6), 217–224.
4. **Ovejera, A. A., Houchens, D. P., & Barker, A. D. (1978).** Chemotherapy of human tumor xenografts in genetically athymic mice. *Annals of Clinical & Laboratory Science*, 8(1), 50–56.
5. **Schneider, C. A., Rasband, W. S., & Eliceiri, K. W. (2012).** NIH Image to ImageJ: 25 years of image analysis. *Nature Methods*, 9(7), 671–675.

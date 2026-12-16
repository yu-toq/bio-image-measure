#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
生物科研图像自动比例尺标定、目标分割与形态学/体积测量工具
兼容 Python 3.7+，仅依赖 numpy 与 opencv-python (cv2)。
"""

from __future__ import print_function
import argparse
import csv
import json
import math
import os
import sys

try:
    import numpy as np
    import cv2
except ImportError as e:
    sys.stderr.write(
        "缺少必要依赖库: {}\n"
        "请先安装: pip install numpy opencv-python\n".format(e)
    )
    sys.exit(2)


SUPPORTED_EXTS = (".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".webp")

VOLUME_MODELS = {
    "xenograft": ("vol_xenograft_half", "标准皮下瘤公式 0.5*L*W^2"),
    "prolate": ("vol_prolate_ellipsoid", "标准长椭球 (pi/6)*L*W^2"),
    "oblate": ("vol_oblate_ellipsoid", "标准扁椭球 (pi/6)*L^2*W"),
    "feldman": ("vol_feldman_2d", "Feldman 2D修正 (pi/6)*(L*W)^(3/2)"),
    "triaxial": ("vol_triaxial_ellipsoid", "三轴全椭球 (pi/6)*L*W*H"),
    "hemi": ("vol_hemi_ellipsoid", "半椭球/贴壁穹顶 (pi/12)*L*W*H"),
    "sphere_area": ("vol_sphere_area", "面积等效球 (4/(3*sqrt(pi)))*A^(3/2)"),
    "sphere_mean": ("vol_sphere_mean_d", "平均直径球 (pi/6)*((L+W)/2)^3"),
    "sphere_feret": ("vol_sphere_feret", "最大Feret球 (pi/6)*D_feret^3"),
    "area_width": ("vol_area_width", "面积-短径结合 (2/3)*A*W"),
    "bullet": ("vol_bullet", "子弹形 (5*pi/24)*L*W^2"),
    "cylinder": ("vol_cylinder", "圆柱体 (pi/4)*W^2*L"),
    "cone": ("vol_cone", "圆锥体 (pi/12)*W^2*L"),
}


def imread_unicode(path):
    """兼容 Windows 中文路径的图像读取。"""
    data = np.fromfile(path, dtype=np.uint8)
    img = cv2.imdecode(data, cv2.IMREAD_COLOR)
    return img


def imwrite_unicode(path, img):
    """兼容 Windows 中文路径的图像保存。"""
    ext = os.path.splitext(path)[1] or ".png"
    ok, buf = cv2.imencode(ext, img)
    if not ok:
        raise IOError("无法编码输出图像: {}".format(path))
    buf.tofile(path)


def parse_roi(roi_str, width, height):
    """解析 ROI 字符串 'x,y,w,h'（支持像素整数或 0~1 归一化小数）。"""
    if not roi_str:
        return None
    parts = [float(p.strip()) for p in roi_str.split(",")]
    if len(parts) != 4:
        raise ValueError("ROI 格式应为 x,y,w,h，当前为: {}".format(roi_str))
    if all(0.0 <= v <= 1.0 for v in parts) and (parts[2] <= 1.0 and parts[3] <= 1.0):
        x = int(round(parts[0] * width))
        y = int(round(parts[1] * height))
        w = int(round(parts[2] * width))
        h = int(round(parts[3] * height))
    else:
        x, y, w, h = [int(round(v)) for v in parts]
    x = max(0, min(width - 1, x))
    y = max(0, min(height - 1, y))
    w = max(1, min(width - x, w))
    h = max(1, min(height - y, h))
    return (x, y, w, h)


def detect_scale_bar(img_bgr, region="auto"):
    """
    自动检测图像边缘/角落中的高对比度水平比例尺条。
    返回字典: {found, x, y, w, h, length_px, polarity, region, confidence} 或 None。
    """
    H, W = img_bgr.shape[:2]
    gray = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2GRAY)

    # 候选搜索区域（按生物显微图最常见位置排序）
    all_regions = {
        "bottom_right": (int(W * 0.50), int(H * 0.72), W, H),
        "bottom_left": (0, int(H * 0.72), int(W * 0.50), H),
        "top_right": (int(W * 0.50), 0, W, int(H * 0.28)),
        "top_left": (0, 0, int(W * 0.50), int(H * 0.28)),
        "bottom": (0, int(H * 0.75), W, H),
    }
    if region == "auto":
        search_order = ["bottom_right", "bottom_left", "top_right", "top_left"]
    elif region in all_regions:
        search_order = [region]
    else:
        search_order = ["bottom_right", "bottom_left", "top_right", "top_left"]

    best = None
    min_bar_w = max(18, int(W * 0.02))
    max_bar_w = int(W * 0.45)
    max_bar_h = max(25, int(H * 0.045))

    for reg_name in search_order:
        x1, y1, x2, y2 = all_regions[reg_name]
        patch = gray[y1:y2, x1:x2]
        if patch.size == 0:
            continue

        # 分别尝试检测亮色比例尺（白条）和暗色比例尺（黑条）
        candidates_masks = [
            ("bright", (patch >= 230).astype(np.uint8) * 255),
            ("bright_rel", (patch >= max(200, int(np.percentile(patch, 98)))).astype(np.uint8) * 255),
            ("dark", (patch <= 25).astype(np.uint8) * 255),
            ("dark_rel", (patch <= min(55, int(np.percentile(patch, 2)))).astype(np.uint8) * 255),
        ]

        for polarity, mask in candidates_masks:
            # 轻微水平闭运算以修复抗锯齿断裂，但不粘连旁边文字
            kernel = cv2.getStructuringElement(cv2.MORPH_RECT, (3, 1))
            clean = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel)
            num_labels, labels, stats, _ = cv2.connectedComponentsWithStats(clean, connectivity=8)

            for i in range(1, num_labels):
                bx, by, bw, bh, area = stats[i]
                if bw < min_bar_w or bw > max_bar_w:
                    continue
                if bh < 2 or bh > max_bar_h:
                    continue
                aspect = float(bw) / float(bh)
                if aspect < 4.0:
                    continue
                extent = float(area) / float(bw * bh)
                if extent < 0.82:
                    continue

                # 检查局部对比度（条带内部与紧邻上下方的灰度差）
                pad_y1 = max(0, by - max(4, bh))
                pad_y2 = min(patch.shape[0], by + bh + max(4, bh))
                bar_vals = patch[by:by + bh, bx:bx + bw]
                surround_mask = np.ones((pad_y2 - pad_y1, bw), dtype=bool)
                surround_mask[by - pad_y1:by - pad_y1 + bh, :] = False
                surround_patch = patch[pad_y1:pad_y2, bx:bx + bw]
                if np.any(surround_mask):
                    contrast = abs(float(np.mean(bar_vals)) - float(np.mean(surround_patch[surround_mask])))
                else:
                    contrast = 0.0
                if contrast < 45.0:
                    continue

                # 评分：高填充度 + 高对比度 + 合理长宽比 + 位置偏好
                score = extent * 40.0 + min(contrast, 200.0) * 0.25 + min(aspect, 40.0) * 0.8
                if reg_name == "bottom_right":
                    score += 8.0
                elif reg_name == "bottom_left":
                    score += 5.0

                if best is None or score > best["score"]:
                    best = {
                        "found": True,
                        "x": int(x1 + bx),
                        "y": int(y1 + by),
                        "w": int(bw),
                        "h": int(bh),
                        "length_px": float(bw),
                        "polarity": "bright" if polarity.startswith("bright") else "dark",
                        "region": reg_name,
                        "contrast": round(contrast, 2),
                        "extent": round(extent, 3),
                        "score": round(score, 2),
                    }

    return best


def estimate_border_background(img_bgr):
    """采样图像四周边缘像素估计背景色（BGR 与 Lab）。"""
    H, W = img_bgr.shape[:2]
    b = max(4, min(20, min(H, W) // 25))
    top = img_bgr[:b, :, :].reshape(-1, 3)
    bot = img_bgr[H - b:, :, :].reshape(-1, 3)
    left = img_bgr[:, :b, :].reshape(-1, 3)
    right = img_bgr[:, W - b:, :].reshape(-1, 3)
    border_pixels = np.vstack([top, bot, left, right])
    bg_bgr = np.median(border_pixels, axis=0).astype(np.uint8)
    bg_lab = cv2.cvtColor(bg_bgr.reshape(1, 1, 3), cv2.COLOR_BGR2LAB)[0, 0].astype(np.float32)
    bg_gray = float(cv2.cvtColor(bg_bgr.reshape(1, 1, 3), cv2.COLOR_BGR2GRAY)[0, 0])
    return bg_bgr, bg_lab, bg_gray


def fill_holes(binary_mask):
    """填充二值前景掩膜内部的孔洞。"""
    h, w = binary_mask.shape[:2]
    flood = binary_mask.copy()
    mask = np.zeros((h + 2, w + 2), np.uint8)
    cv2.floodFill(flood, mask, (0, 0), 255)
    flood_inv = cv2.bitwise_not(flood)
    return cv2.bitwise_or(binary_mask, flood_inv)


def split_touching_objects(binary_mask, peak_ratio=0.45):
    """使用距离变换 + 分水岭算法分离粘连目标，返回标签图。"""
    dist = cv2.distanceTransform(binary_mask, cv2.DIST_L2, 5)
    max_val = float(dist.max())
    if max_val <= 0:
        _, labels = cv2.connectedComponents(binary_mask)
        return labels
    _, sure_fg = cv2.threshold(dist, peak_ratio * max_val, 255, cv2.THRESH_BINARY)
    sure_fg = np.uint8(sure_fg)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    sure_bg = cv2.dilate(binary_mask, kernel, iterations=2)
    unknown = cv2.subtract(sure_bg, sure_fg)

    num_markers, markers = cv2.connectedComponents(sure_fg)
    markers = markers + 1
    markers[unknown == 255] = 0

    dummy_bgr = cv2.cvtColor(binary_mask, cv2.COLOR_GRAY2BGR)
    markers = cv2.watershed(dummy_bgr, markers)
    # markers <= 1 为背景或边界，>= 2 为分离后的前景目标
    out = np.zeros_like(markers, dtype=np.int32)
    out[markers >= 2] = markers[markers >= 2] - 1
    return out


def segment_objects(
    img_bgr,
    mode="auto",
    threshold=None,
    blur_ksize=5,
    morph_ksize=5,
    do_fill_holes=True,
    split_touching=False,
    peak_ratio=0.45,
    scale_bar_info=None,
    roi=None,
):
    """
    自动分割图像中的生物目标，返回:
      - binary_mask (uint8, 0/255)
      - label_map (int32, 0为背景，1..N为各独立目标)
      - resolved_mode (实际使用的分割模式)
    """
    H, W = img_bgr.shape[:2]
    gray = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2GRAY)
    bg_bgr, bg_lab, bg_gray = estimate_border_background(img_bgr)

    k_blur = blur_ksize if blur_ksize % 2 == 1 else blur_ksize + 1
    if k_blur >= 3:
        gray_blur = cv2.GaussianBlur(gray, (k_blur, k_blur), 0)
        img_blur = cv2.GaussianBlur(img_bgr, (k_blur, k_blur), 0)
    else:
        gray_blur = gray
        img_blur = img_bgr

    # 自动判定分割模式
    resolved_mode = mode
    if mode == "auto":
        lab_img = cv2.cvtColor(img_blur, cv2.COLOR_BGR2LAB).astype(np.float32)
        chroma_std = float(np.std(lab_img[:, :, 1]) + np.std(lab_img[:, :, 2]))
        if bg_gray < 85.0:
            resolved_mode = "bright"
        elif chroma_std > 18.0:
            resolved_mode = "color"
        else:
            resolved_mode = "dark"

    if resolved_mode == "dark":
        if threshold is not None:
            _, binary = cv2.threshold(gray_blur, int(threshold), 255, cv2.THRESH_BINARY_INV)
        else:
            _, binary = cv2.threshold(gray_blur, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    elif resolved_mode == "bright":
        if threshold is not None:
            _, binary = cv2.threshold(gray_blur, int(threshold), 255, cv2.THRESH_BINARY)
        else:
            _, binary = cv2.threshold(gray_blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    elif resolved_mode == "color":
        lab_img = cv2.cvtColor(img_blur, cv2.COLOR_BGR2LAB).astype(np.float32)
        diff = lab_img - bg_lab.reshape(1, 1, 3)
        delta_e = np.sqrt(np.sum(diff * diff, axis=2))
        de_u8 = np.clip(delta_e * (255.0 / max(1.0, float(np.percentile(delta_e, 99.5)))), 0, 255).astype(np.uint8)
        if threshold is not None:
            _, binary = cv2.threshold(de_u8, int(threshold), 255, cv2.THRESH_BINARY)
        else:
            _, binary = cv2.threshold(de_u8, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    elif resolved_mode == "adaptive":
        block = max(31, (min(H, W) // 12) | 1)
        if bg_gray >= 127:
            binary = cv2.adaptiveThreshold(
                gray_blur, 255, cv2.ADAPTIVE_THRESH_GAUSSIAN_C, cv2.THRESH_BINARY_INV, block, 8
            )
        else:
            binary = cv2.adaptiveThreshold(
                gray_blur, 255, cv2.ADAPTIVE_THRESH_GAUSSIAN_C, cv2.THRESH_BINARY, block, -8
            )
    else:
        raise ValueError("不支持的分割模式: {}".format(mode))

    # 屏蔽比例尺及其周边标注文字区域，避免误检为目标
    if scale_bar_info and scale_bar_info.get("found"):
        sx = scale_bar_info["x"]
        sy = scale_bar_info["y"]
        sw = scale_bar_info["w"]
        sh = scale_bar_info["h"]
        pad_x = max(20, int(sw * 0.25))
        pad_y_top = max(35, sh * 5)
        pad_y_bot = max(35, sh * 5)
        x1 = max(0, sx - pad_x)
        y1 = max(0, sy - pad_y_top)
        x2 = min(W, sx + sw + pad_x)
        y2 = min(H, sy + sh + pad_y_bot)
        binary[y1:y2, x1:x2] = 0

    # 若指定了 ROI，屏蔽 ROI 之外区域
    if roi is not None:
        rx, ry, rw, rh = roi
        roi_mask = np.zeros_like(binary)
        roi_mask[ry:ry + rh, rx:rx + rw] = 255
        binary = cv2.bitwise_and(binary, roi_mask)

    # 形态学清理
    if morph_ksize >= 3:
        mk = morph_ksize if morph_ksize % 2 == 1 else morph_ksize + 1
        kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (mk, mk))
        binary = cv2.morphologyEx(binary, cv2.MORPH_OPEN, kernel)
        binary = cv2.morphologyEx(binary, cv2.MORPH_CLOSE, kernel)

    if do_fill_holes:
        binary = fill_holes(binary)

    if split_touching:
        label_map = split_touching_objects(binary, peak_ratio=peak_ratio)
    else:
        _, label_map = cv2.connectedComponents(binary, connectivity=8)

    return binary, label_map, resolved_mode


def compute_feret_diameters(contour):
    """
    基于轮廓凸包精确计算：
      - max_feret (最大卡尺直径及其端点 p1, p2)
      - min_feret (最小卡尺宽度，通过遍历凸包每条边的法向投影精确求得)
    """
    hull = cv2.convexHull(contour).reshape(-1, 2).astype(np.float64)
    n = len(hull)
    if n < 2:
        p = (float(hull[0][0]), float(hull[0][1])) if n == 1 else (0.0, 0.0)
        return 0.0, 0.0, p, p

    # 最大 Feret 直径（凸包顶点间最大欧氏距离）
    diff = hull[:, None, :] - hull[None, :, :]
    dist_mat = np.sqrt(np.sum(diff * diff, axis=2))
    idx = int(np.argmax(dist_mat))
    i_max, j_max = divmod(idx, n)
    feret_max = float(dist_mat[i_max, j_max])
    p1 = (float(hull[i_max, 0]), float(hull[i_max, 1]))
    p2 = (float(hull[j_max, 0]), float(hull[j_max, 1]))

    # 最小 Feret 直径（最小平行切线间距）
    feret_min = float("inf")
    for k in range(n):
        edge = hull[(k + 1) % n] - hull[k]
        edge_len = math.hypot(edge[0], edge[1])
        if edge_len < 1e-9:
            continue
        # 法向量
        nx, ny = -edge[1] / edge_len, edge[0] / edge_len
        proj = hull[:, 0] * nx + hull[:, 1] * ny
        span = float(proj.max() - proj.min())
        if span < feret_min:
            feret_min = span

    if not math.isfinite(feret_min):
        feret_min = 0.0

    return feret_max, feret_min, p1, p2


def compute_volumes_and_surface(L, W, H, A, feret_max):
    """
    依据生物科研常用公式，计算 13 种体积估算值与 2 种表面积估算值。
    所有输入均为同一物理长度单位（A 为其平方）。
    """
    pi = math.pi
    v_xeno = 0.5 * L * (W ** 2)
    v_prolate = (pi / 6.0) * L * (W ** 2)
    v_oblate = (pi / 6.0) * (L ** 2) * W
    v_feldman = (pi / 6.0) * ((L * W) ** 1.5)
    v_triaxial = (pi / 6.0) * L * W * H
    v_hemi = (pi / 12.0) * L * W * H
    v_sphere_area = (4.0 / (3.0 * math.sqrt(pi))) * (A ** 1.5) if A > 0 else 0.0
    d_mean = 0.5 * (L + W)
    v_sphere_mean = (pi / 6.0) * (d_mean ** 3)
    v_sphere_feret = (pi / 6.0) * (feret_max ** 3)
    v_area_width = (2.0 / 3.0) * A * W
    v_bullet = (5.0 * pi / 24.0) * L * (W ** 2)
    v_cylinder = (pi / 4.0) * (W ** 2) * L
    v_cone = (pi / 12.0) * (W ** 2) * L

    # 表面积估算
    s_sphere_area = 4.0 * A
    a, b, c = L / 2.0, W / 2.0, H / 2.0
    p = 1.6075
    if a > 0 and b > 0 and c > 0:
        s_ellipsoid = 4.0 * pi * ((((a * b) ** p) + ((a * c) ** p) + ((b * c) ** p)) / 3.0) ** (1.0 / p)
    else:
        s_ellipsoid = 0.0

    return {
        "vol_xenograft_half": v_xeno,
        "vol_prolate_ellipsoid": v_prolate,
        "vol_oblate_ellipsoid": v_oblate,
        "vol_feldman_2d": v_feldman,
        "vol_triaxial_ellipsoid": v_triaxial,
        "vol_hemi_ellipsoid": v_hemi,
        "vol_sphere_area": v_sphere_area,
        "vol_sphere_mean_d": v_sphere_mean,
        "vol_sphere_feret": v_sphere_feret,
        "vol_area_width": v_area_width,
        "vol_bullet": v_bullet,
        "vol_cylinder": v_cylinder,
        "vol_cone": v_cone,
        "surf_sphere_area": s_sphere_area,
        "surf_ellipsoid_thomsen": s_ellipsoid,
    }


def convert_volume_friendly(vol, unit):
    """将立方长度单位转换为生物科研常用体液/体积单位。"""
    u = unit.lower().replace("µ", "u").replace("μ", "u")
    if u == "um":
        if vol >= 1e6:
            return round(vol / 1e6, 4), "nL"
        return round(vol / 1e3, 4), "pL"
    if u == "mm":
        if vol >= 1000.0:
            return round(vol / 1000.0, 4), "mL (cm^3)"
        return round(vol, 4), "mm^3 (uL)"
    if u == "cm":
        return round(vol, 4), "mL (cm^3)"
    if u == "nm":
        return round(vol / 1e9, 4), "um^3"
    return round(vol, 4), "{}^3".format(unit)


def extract_measurements(
    img_bgr,
    label_map,
    um_per_px,
    unit,
    min_area_px=100,
    max_area_px=None,
    exclude_border=False,
    top_n=None,
    axis_source="ellipse",
    height_fixed=None,
    height_ratio=1.0,
    primary_model="xenograft",
):
    """从标签图中提取每个目标的完整几何、形态学与体积指标。"""
    H_img, W_img = img_bgr.shape[:2]
    max_label = int(label_map.max())
    raw_items = []

    for lbl in range(1, max_label + 1):
        mask = (label_map == lbl).astype(np.uint8) * 255
        contours, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        if not contours:
            continue
        cnt = max(contours, key=cv2.contourArea)
        area_px = float(cv2.contourArea(cnt))
        if area_px < min_area_px:
            continue
        if max_area_px is not None and area_px > max_area_px:
            continue

        x, y, bw, bh = cv2.boundingRect(cnt)
        if exclude_border and (x <= 1 or y <= 1 or x + bw >= W_img - 1 or y + bh >= H_img - 1):
            continue

        perim_px = float(cv2.arcLength(cnt, True))
        hull = cv2.convexHull(cnt)
        convex_area_px = float(cv2.contourArea(hull))
        feret_max_px, feret_min_px, fp1, fp2 = compute_feret_diameters(cnt)

        # 最小外接矩形
        rect = cv2.minAreaRect(cnt)
        rect_w_raw, rect_h_raw = rect[1]
        rect_len_px = float(max(rect_w_raw, rect_h_raw))
        rect_wid_px = float(min(rect_w_raw, rect_h_raw))

        # 拟合椭圆
        if len(cnt) >= 5:
            ellipse = cv2.fitEllipse(cnt)
            (ecx, ecy), (ea, eb), eangle = ellipse
            major_px = float(max(ea, eb))
            minor_px = float(min(ea, eb))
            # OpenCV fitEllipse: ea 为宽轴(对应 angle 方向旋转90度)，统一求长轴方向角
            if ea >= eb:
                major_angle_deg = float(eangle)
            else:
                major_angle_deg = float(eangle + 90.0)
        else:
            ecx, ecy = float(x + bw / 2.0), float(y + bh / 2.0)
            major_px, minor_px = rect_len_px, rect_wid_px
            major_angle_deg = float(rect[2])
            ellipse = ((ecx, ecy), (major_px, minor_px), major_angle_deg)

        # 物理单位换算
        k = float(um_per_px)
        area = area_px * (k ** 2)
        perim = perim_px * k
        convex_area = convex_area_px * (k ** 2)
        major = major_px * k
        minor = minor_px * k
        feret_max = feret_max_px * k
        feret_min = feret_min_px * k
        rect_len = rect_len_px * k
        rect_wid = rect_wid_px * k

        equiv_d = 2.0 * math.sqrt(area / math.pi) if area > 0 else 0.0

        # 根据 axis_source 选择用于体积公式的主长径 L 与短径 W
        if axis_source == "feret":
            L, W = feret_max, feret_min
        elif axis_source == "rect":
            L, W = rect_len, rect_wid
        else:
            L, W = major, minor

        mean_d = 0.5 * (L + W)
        geo_d = math.sqrt(max(0.0, L * W))
        H_val = float(height_fixed) if height_fixed is not None else (W * float(height_ratio))

        # 形态学无量纲指标
        circularity = (4.0 * math.pi * area_px / (perim_px ** 2)) if perim_px > 0 else 0.0
        roundness = (4.0 * area_px / (math.pi * (major_px ** 2))) if major_px > 0 else 0.0
        aspect_ratio = (L / W) if W > 0 else 0.0
        solidity = (area_px / convex_area_px) if convex_area_px > 0 else 0.0
        eccentricity = math.sqrt(max(0.0, 1.0 - (W / L) ** 2)) if L > 0 else 0.0

        vols = compute_volumes_and_surface(L, W, H_val, area, feret_max)
        primary_key = VOLUME_MODELS.get(primary_model, VOLUME_MODELS["xenograft"])[0]
        primary_vol = vols[primary_key]
        friendly_val, friendly_unit = convert_volume_friendly(primary_vol, unit)

        raw_items.append({
            "contour": cnt,
            "ellipse": ellipse,
            "center_px": (ecx, ecy),
            "major_angle_deg": major_angle_deg,
            "major_px": major_px,
            "minor_px": minor_px,
            "feret_p1": fp1,
            "feret_p2": fp2,
            "bbox": (x, y, bw, bh),
            "metrics": {
                "unit": unit,
                "area_px": round(area_px, 2),
                "perimeter_px": round(perim_px, 2),
                "major_axis_px": round(major_px, 2),
                "minor_axis_px": round(minor_px, 2),
                "feret_max_px": round(feret_max_px, 2),
                "feret_min_px": round(feret_min_px, 2),
                "length_L": round(L, 4),
                "width_W": round(W, 4),
                "height_H_assumed": round(H_val, 4),
                "major_axis": round(major, 4),
                "minor_axis": round(minor, 4),
                "feret_max": round(feret_max, 4),
                "feret_min": round(feret_min, 4),
                "rect_length": round(rect_len, 4),
                "rect_width": round(rect_wid, 4),
                "equiv_diameter": round(equiv_d, 4),
                "mean_diameter": round(mean_d, 4),
                "geo_diameter": round(geo_d, 4),
                "perimeter": round(perim, 4),
                "area": round(area, 4),
                "convex_area": round(convex_area, 4),
                "circularity": round(min(1.0, circularity), 4),
                "roundness": round(min(1.0, roundness), 4),
                "aspect_ratio": round(aspect_ratio, 4),
                "solidity": round(min(1.0, solidity), 4),
                "eccentricity": round(eccentricity, 4),
                "primary_volume_model": primary_key,
                "primary_volume": round(primary_vol, 4),
                "primary_volume_friendly": "{} {}".format(friendly_val, friendly_unit),
                "vol_xenograft_half": round(vols["vol_xenograft_half"], 4),
                "vol_prolate_ellipsoid": round(vols["vol_prolate_ellipsoid"], 4),
                "vol_oblate_ellipsoid": round(vols["vol_oblate_ellipsoid"], 4),
                "vol_feldman_2d": round(vols["vol_feldman_2d"], 4),
                "vol_triaxial_ellipsoid": round(vols["vol_triaxial_ellipsoid"], 4),
                "vol_hemi_ellipsoid": round(vols["vol_hemi_ellipsoid"], 4),
                "vol_sphere_area": round(vols["vol_sphere_area"], 4),
                "vol_sphere_mean_d": round(vols["vol_sphere_mean_d"], 4),
                "vol_sphere_feret": round(vols["vol_sphere_feret"], 4),
                "vol_area_width": round(vols["vol_area_width"], 4),
                "vol_bullet": round(vols["vol_bullet"], 4),
                "vol_cylinder": round(vols["vol_cylinder"], 4),
                "vol_cone": round(vols["vol_cone"], 4),
                "surf_sphere_area": round(vols["surf_sphere_area"], 4),
                "surf_ellipsoid_thomsen": round(vols["surf_ellipsoid_thomsen"], 4),
            },
        })

    # 按面积从大到小排序，并赋予连续编号 #1, #2, ...
    raw_items.sort(key=lambda d: d["metrics"]["area_px"], reverse=True)
    if top_n is not None and top_n > 0:
        raw_items = raw_items[:top_n]

    for idx, item in enumerate(raw_items, start=1):
        item["id"] = idx
        item["metrics"]["object_id"] = idx

    return raw_items


def draw_annotated_image(img_bgr, items, scale_info, scale_len, unit, um_per_px, resolved_mode, primary_model):
    """生成用于科研质控与复核的高清晰度标注图。"""
    H, W = img_bgr.shape[:2]
    vis = img_bgr.copy()
    overlay = img_bgr.copy()

    # 1. 绘制半透明目标掩膜、轮廓、拟合长短径与编号
    palette = [
        (80, 220, 100),
        (240, 170, 50),
        (220, 100, 220),
        (60, 200, 230),
        (120, 140, 255),
    ]
    for idx, item in enumerate(items):
        color = palette[idx % len(palette)]
        cv2.drawContours(overlay, [item["contour"]], -1, color, -1)

    vis = cv2.addWeighted(overlay, 0.25, vis, 0.75, 0)

    thickness = max(2, int(round(min(H, W) / 400.0)))
    font_scale = max(0.45, min(1.0, min(H, W) / 1100.0))

    for item in items:
        oid = item["id"]
        cnt = item["contour"]
        m = item["metrics"]
        cx, cy = item["center_px"]
        ang = math.radians(item["major_angle_deg"])
        half_L = item["major_px"] / 2.0
        half_W = item["minor_px"] / 2.0

        # 绿色外轮廓
        cv2.drawContours(vis, [cnt], -1, (0, 230, 0), thickness)

        # 蓝色长径连线
        lx1 = int(round(cx - half_L * math.cos(ang)))
        ly1 = int(round(cy - half_L * math.sin(ang)))
        lx2 = int(round(cx + half_L * math.cos(ang)))
        ly2 = int(round(cy + half_L * math.sin(ang)))
        cv2.line(vis, (lx1, ly1), (lx2, ly2), (255, 110, 0), thickness)

        # 红色短径连线（正交）
        ang_w = ang + math.pi / 2.0
        wx1 = int(round(cx - half_W * math.cos(ang_w)))
        wy1 = int(round(cy - half_W * math.sin(ang_w)))
        wx2 = int(round(cx + half_W * math.cos(ang_w)))
        wy2 = int(round(cy + half_W * math.sin(ang_w)))
        cv2.line(vis, (wx1, wy1), (wx2, wy2), (0, 60, 255), thickness)

        # 目标编号与关键尺寸文字（带深色底框保证清晰）
        label_txt = "#{} L:{:.2f} W:{:.2f} {}".format(oid, m["length_L"], m["width_W"], unit)
        (tw, th), _ = cv2.getTextSize(label_txt, cv2.FONT_HERSHEY_SIMPLEX, font_scale, 1)
        tx = max(4, min(W - tw - 8, int(cx - tw / 2)))
        ty = max(th + 8, min(H - 6, int(cy)))
        cv2.rectangle(vis, (tx - 3, ty - th - 4), (tx + tw + 3, ty + 4), (20, 20, 20), -1)
        cv2.putText(vis, label_txt, (tx, ty), cv2.FONT_HERSHEY_SIMPLEX, font_scale, (255, 255, 255), 1, cv2.LINE_AA)

    # 2. 高亮标出比例尺检测框（带深色底框并防越界）
    if scale_info and scale_info.get("found"):
        sx, sy, sw, sh = scale_info["x"], scale_info["y"], scale_info["w"], scale_info["h"]
        cv2.rectangle(vis, (sx - 3, sy - 3), (sx + sw + 3, sy + sh + 3), (0, 220, 255), max(2, thickness))
        s_txt = "Scale: {}px = {}{}".format(sw, scale_len, unit)
        (stw, sth), _ = cv2.getTextSize(s_txt, cv2.FONT_HERSHEY_SIMPLEX, font_scale, 1)
        stx = max(4, min(W - stw - 8, sx))
        # 优先放在比例尺下方，若空间不够则放上方更远处
        if sy + sh + sth + 14 < H:
            sty = sy + sh + sth + 10
        else:
            sty = max(sth + 8, sy - 28)
        cv2.rectangle(vis, (stx - 3, sty - sth - 4), (stx + stw + 3, sty + 4), (20, 20, 20), -1)
        cv2.putText(vis, s_txt, (stx, sty), cv2.FONT_HERSHEY_SIMPLEX, font_scale, (0, 230, 255), 1, cv2.LINE_AA)

    # 3. 顶部添加质控信息栏（自动适配图像宽度防截断）
    bar_h = 36
    banner = np.zeros((bar_h, W, 3), dtype=np.uint8)
    banner[:] = (28, 32, 38)
    info_line = (
        "N={} | Mode={} | {:.4f} {}/px | "
        "Blue=L Red=W Green=Mask | Vol={}"
    ).format(len(items), resolved_mode, um_per_px, unit, primary_model)
    b_scale = 0.50
    (bw_txt, _), _ = cv2.getTextSize(info_line, cv2.FONT_HERSHEY_SIMPLEX, b_scale, 1)
    if bw_txt > W - 20 and bw_txt > 0:
        b_scale = max(0.32, b_scale * float(W - 20) / float(bw_txt))
    cv2.putText(banner, info_line, (10, 24), cv2.FONT_HERSHEY_SIMPLEX, b_scale, (235, 240, 245), 1, cv2.LINE_AA)
    return np.vstack([banner, vis])


def process_single_image(img_path, out_dir, args):
    """处理单张图像并返回结构化结果字典。"""
    img_bgr = imread_unicode(img_path)
    if img_bgr is None:
        raise IOError("无法读取图像文件: {}".format(img_path))

    H, W = img_bgr.shape[:2]
    roi = parse_roi(args.roi, W, H)

    # 1. 比例尺标定
    scale_info = None
    if args.px_per_unit is not None:
        um_per_px = 1.0 / float(args.px_per_unit)
        scale_px_used = float(args.scale_len) * float(args.px_per_unit) if args.scale_len else None
        calib_source = "manual_px_per_unit"
    elif args.scale_px is not None:
        if args.scale_len is None:
            raise ValueError("指定 --scale-px 时必须同时指定 --scale-len（比例尺物理长度）")
        scale_px_used = float(args.scale_px)
        um_per_px = float(args.scale_len) / scale_px_used
        calib_source = "manual_scale_px"
    else:
        scale_info = detect_scale_bar(img_bgr, region=args.scale_region)
        if scale_info and scale_info.get("found"):
            scale_px_used = scale_info["length_px"]
            if args.scale_len is not None:
                um_per_px = float(args.scale_len) / scale_px_used
                calib_source = "auto_bar_with_user_len"
            else:
                um_per_px = 1.0
                calib_source = "auto_bar_pixel_only"
        else:
            scale_px_used = None
            um_per_px = 1.0
            calib_source = "uncalibrated_pixel_only"

    unit_used = args.scale_unit if (args.scale_len is not None or args.px_per_unit is not None) else "px"

    # 2. 自动目标分割
    _, label_map, resolved_mode = segment_objects(
        img_bgr,
        mode=args.mode,
        threshold=args.threshold,
        blur_ksize=args.blur,
        morph_ksize=args.morph,
        do_fill_holes=(not args.no_fill_holes),
        split_touching=args.split_touching,
        peak_ratio=args.peak_ratio,
        scale_bar_info=scale_info,
        roi=roi,
    )

    # 3. 提取全套指标与体积
    items = extract_measurements(
        img_bgr,
        label_map,
        um_per_px=um_per_px,
        unit=unit_used,
        min_area_px=args.min_area_px,
        max_area_px=args.max_area_px,
        exclude_border=args.exclude_border,
        top_n=args.top_n,
        axis_source=args.axis_source,
        height_fixed=args.height,
        height_ratio=args.height_ratio,
        primary_model=args.model,
    )

    # 4. 保存质控标注图
    base_name = os.path.splitext(os.path.basename(img_path))[0]
    annotated_path = os.path.join(out_dir, "annotated_{}.png".format(base_name))
    vis = draw_annotated_image(
        img_bgr,
        items,
        scale_info,
        args.scale_len if args.scale_len is not None else "?",
        unit_used,
        um_per_px,
        resolved_mode,
        args.model,
    )
    imwrite_unicode(annotated_path, vis)

    records = []
    for item in items:
        rec = {"image": os.path.basename(img_path)}
        rec.update(item["metrics"])
        records.append(rec)

    return {
        "image": os.path.basename(img_path),
        "image_path": os.path.abspath(img_path),
        "image_size_px": [W, H],
        "calibration": {
            "source": calib_source,
            "scale_bar_detected": scale_info,
            "scale_bar_px": scale_px_used,
            "scale_len": args.scale_len,
            "unit": unit_used,
            "unit_per_px": round(um_per_px, 6),
        },
        "segmentation": {
            "requested_mode": args.mode,
            "resolved_mode": resolved_mode,
            "split_touching": args.split_touching,
            "roi": roi,
        },
        "annotated_image": os.path.abspath(annotated_path),
        "object_count": len(records),
        "objects": records,
    }


def write_summary_markdown(out_path, all_results, all_records, primary_model):
    """生成科研汇报就绪的 Markdown 汇总报告。"""
    model_key, model_desc = VOLUME_MODELS.get(primary_model, VOLUME_MODELS["xenograft"])
    lines = [
        "# 生物图像自动测量汇总报告",
        "",
        "- **处理图像数**：{}".format(len(all_results)),
        "- **检测目标总数**：{}".format(len(all_records)),
        "- **主推荐体积模型**：`{}`（{}）".format(model_key, model_desc),
        "",
        "## 1. 标定与分割概览",
        "",
        "| 图像 | 尺寸 (px) | 标定方式 | 比例尺 (px) | 比例因子 | 分割模式 | 目标数 | 质控标注图 |",
        "| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |",
    ]
    for r in all_results:
        c = r["calibration"]
        s = r["segmentation"]
        sp = "{:.1f}".format(c["scale_bar_px"]) if c["scale_bar_px"] else "未检测到"
        lines.append(
            "| {} | {}x{} | {} | {} | {:.5f} {}/px | {} | {} | {} |".format(
                r["image"],
                r["image_size_px"][0],
                r["image_size_px"][1],
                c["source"],
                sp,
                c["unit_per_px"],
                c["unit"],
                s["resolved_mode"],
                r["object_count"],
                os.path.basename(r["annotated_image"]),
            )
        )

    lines.extend([
        "",
        "## 2. 目标核心测量数据表",
        "",
        "| 图像 | 编号 | 长径 L | 短径 W | 等效直径 Deq | 最大Feret | 面积 A | 圆度 | 长宽比 | 标准皮下瘤 V (0.5LW²) | 长椭球 V (π/6 LW²) | 面积等效球 V | Feldman 2D V | 推荐主体积 |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for rec in all_records:
        u = rec["unit"]
        lines.append(
            "| {img} | #{oid} | {L} {u} | {W} {u} | {deq} {u} | {fmax} {u} | {area} {u}² | {circ} | {ar} | {vx} {u}³ | {vp} {u}³ | {vs} {u}³ | {vf} {u}³ | **{pv}** |".format(
                img=rec["image"],
                oid=rec["object_id"],
                L=rec["length_L"],
                W=rec["width_W"],
                deq=rec["equiv_diameter"],
                fmax=rec["feret_max"],
                area=rec["area"],
                circ=rec["circularity"],
                ar=rec["aspect_ratio"],
                vx=rec["vol_xenograft_half"],
                vp=rec["vol_prolate_ellipsoid"],
                vs=rec["vol_sphere_area"],
                vf=rec["vol_feldman_2d"],
                pv=rec["primary_volume_friendly"],
                u=u,
            )
        )

    if len(all_records) >= 2:
        units = set(r["unit"] for r in all_records)
        if len(units) == 1:
            u = list(units)[0]
            def mean_std(key):
                vals = np.array([r[key] for r in all_records], dtype=np.float64)
                return float(np.mean(vals)), float(np.std(vals, ddof=1))

            L_m, L_s = mean_std("length_L")
            W_m, W_s = mean_std("width_W")
            D_m, D_s = mean_std("equiv_diameter")
            A_m, A_s = mean_std("area")
            V_m, V_s = mean_std("primary_volume")
            lines.extend([
                "",
                "## 3. 群体统计摘要（均值 ± 标准差, n={}）".format(len(all_records)),
                "",
                "- **长径 L**：{:.4f} ± {:.4f} {}".format(L_m, L_s, u),
                "- **短径 W**：{:.4f} ± {:.4f} {}".format(W_m, W_s, u),
                "- **等效圆直径 Deq**：{:.4f} ± {:.4f} {}".format(D_m, D_s, u),
                "- **2D 投影面积 A**：{:.4f} ± {:.4f} {}²".format(A_m, A_s, u),
                "- **主推荐体积 ({})**：{:.4f} ± {:.4f} {}³".format(model_key, V_m, V_s, u),
            ])

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="生物科研图像自动比例尺标定、目标检测与长径/短径/面积/多公式体积测量工具"
    )
    parser.add_argument("input", help="输入单张图像路径或包含多张图像的文件夹路径")
    parser.add_argument("-o", "--output", default="./bio_measure_output", help="输出目录（默认 ./bio_measure_output）")

    # 比例尺标定参数
    parser.add_argument("--scale-len", type=float, default=None, help="比例尺对应的物理长度数值（如 100, 10, 500）")
    parser.add_argument("--scale-unit", default="um", help="比例尺物理单位（如 nm, um, mm, cm；默认 um）")
    parser.add_argument("--scale-px", type=float, default=None, help="手动指定比例尺像素长度（覆盖自动检测）")
    parser.add_argument("--px-per-unit", type=float, default=None, help="直接指定每物理单位对应的像素数")
    parser.add_argument(
        "--scale-region",
        default="auto",
        choices=["auto", "bottom_right", "bottom_left", "top_right", "top_left", "bottom"],
        help="比例尺自动搜索区域（默认 auto）",
    )

    # 分割与过滤参数
    parser.add_argument(
        "--mode",
        default="auto",
        choices=["auto", "dark", "bright", "color", "adaptive"],
        help="目标分割模式：auto(自动判定)/dark(明场暗目标)/bright(荧光亮目标)/color(彩色色差)/adaptive(自适应)",
    )
    parser.add_argument("--threshold", type=int, default=None, help="手动二值化阈值 (0-255)，不填则自动 Otsu")
    parser.add_argument("--blur", type=int, default=5, help="高斯平滑核大小（奇数，默认 5，设为 0 关闭）")
    parser.add_argument("--morph", type=int, default=5, help="形态学去噪核大小（奇数，默认 5，设为 0 关闭）")
    parser.add_argument("--no-fill-holes", action="store_true", help="关闭目标内部孔洞填充")
    parser.add_argument("--split-touching", action="store_true", help="启用距离变换+分水岭分离粘连目标")
    parser.add_argument("--peak-ratio", type=float, default=0.45, help="分水岭前景峰值阈值比例 (0.2~0.8，默认 0.45)")
    parser.add_argument("--min-area-px", type=float, default=150.0, help="最小目标像素面积过滤（默认 150）")
    parser.add_argument("--max-area-px", type=float, default=None, help="最大目标像素面积过滤")
    parser.add_argument("--exclude-border", action="store_true", help="排除接触图像边界的不完整目标")
    parser.add_argument("--top-n", type=int, default=None, help="仅保留面积最大的前 N 个目标")
    parser.add_argument("--roi", default=None, help="限定检测区域 x,y,w,h（像素或0~1归一化比例）")

    # 几何与体积公式参数
    parser.add_argument(
        "--axis-source",
        default="ellipse",
        choices=["ellipse", "feret", "rect"],
        help="体积公式中 L/W 来源：ellipse(拟合椭圆，默认)/feret(最大最小Feret)/rect(最小外接矩形)",
    )
    parser.add_argument(
        "--model",
        default="xenograft",
        choices=list(VOLUME_MODELS.keys()),
        help="主推荐体积模型（默认 xenograft；脚本仍会输出全部 13 种公式结果）",
    )
    parser.add_argument("--height", type=float, default=None, help="手动指定第三维高度 H（与比例尺同单位）")
    parser.add_argument("--height-ratio", type=float, default=1.0, help="未指定 --height 时的 H/W 比例（默认 1.0）")

    args = parser.parse_args()

    if not os.path.exists(args.input):
        sys.stderr.write("输入路径不存在: {}\n".format(args.input))
        sys.exit(1)

    if not os.path.exists(args.output):
        os.makedirs(args.output)

    if os.path.isdir(args.input):
        image_files = [
            os.path.join(args.input, fn)
            for fn in sorted(os.listdir(args.input))
            if fn.lower().endswith(SUPPORTED_EXTS) and not fn.startswith("annotated_")
        ]
    else:
        image_files = [args.input]

    if not image_files:
        sys.stderr.write("未找到支持的图像文件 ({})\n".format(", ".join(SUPPORTED_EXTS)))
        sys.exit(1)

    all_results = []
    all_records = []
    for img_path in image_files:
        res = process_single_image(img_path, args.output, args)
        all_results.append(res)
        all_records.extend(res["objects"])

    # 保存 JSON
    json_path = os.path.join(args.output, "measurements.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump({"results": all_results}, f, ensure_ascii=False, indent=2)

    # 保存 CSV（UTF-8-SIG，兼容 Excel 直接打开）
    csv_path = os.path.join(args.output, "measurements.csv")
    if all_records:
        fieldnames = list(all_records[0].keys())
        with open(csv_path, "w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_records)

    # 保存 Markdown 汇总报告
    md_path = os.path.join(args.output, "summary.md")
    write_summary_markdown(md_path, all_results, all_records, args.model)

    print(json.dumps({
        "status": "ok",
        "images_processed": len(all_results),
        "total_objects": len(all_records),
        "output_dir": os.path.abspath(args.output),
        "csv": os.path.abspath(csv_path),
        "json": os.path.abspath(json_path),
        "summary_md": os.path.abspath(md_path),
        "annotated_images": [r["annotated_image"] for r in all_results],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

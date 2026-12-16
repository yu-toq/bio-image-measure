# bio-image-measure（生物科研图像自动比例尺标定与测量技能）

针对带比例尺的生物医学与科研图像（如小鼠移植瘤、类器官、3D 细胞球、微囊、单细胞/细胞核、菌落、组织切片、显微明场/荧光照片）进行**自动比例尺标定、目标自动分割选中、全指标形态学测量与 13 种科研体积公式估算**。

本仓库为**跨平台通用分发版**，无任何本机硬编码路径，适用于 Windows / macOS / Linux 及各类主流 AI Agent Harness。

## 目录结构

```text
bio-image-measure/
├── SKILL.md                    # 通用 Agent 技能主指令（SOP）
├── README.md                   # 多平台安装与使用说明
├── requirements.txt            # Python 依赖清单（numpy, opencv-python）
├── references/
│   └── formulas.md             # 2D 形态学与 13 种 3D 体积公式大全及文献出处
└── scripts/
    └── measure_bio_image.py    # 自动化测量与质控标注脚本（支持单图与批量目录）
```

## 安装与部署方法

### 1. 安装 Python 依赖（所有方式均需执行一次）
```bash
pip install -r requirements.txt
```

### 2. 部署到各 AI Agent Harness

将本仓库文件夹 `bio-image-measure` 复制（或 `git clone`）到对应工具的技能目录：

| 工具 / Harness | 全局部署目录（所有项目生效） | 项目级目录（随项目共享） |
| :--- | :--- | :--- |
| **Antigravity** | `~/.gemini/config/skills/bio-image-measure/` | `<项目>/.agents/skills/bio-image-measure/` |
| **Codex** | `~/.codex/skills/bio-image-measure/` | `<项目>/.agents/skills/bio-image-measure/` |
| **Claude Code** | `~/.claude/skills/bio-image-measure/` | `<项目>/.claude/skills/bio-image-measure/` |
| **OpenCode / 其他兼容 `SKILL.md` 的框架** | 放入对应框架的全局 `skills/` 目录 | `<项目>/.agents/skills/bio-image-measure/` |

> **DeepSeek Harness 使用提示**：
> - 若通过支持 `SKILL.md` 的框架接入 DeepSeek，直接按上表放入技能目录即可；若为自研框架，可将 `SKILL.md` 与 `references/formulas.md` 放入 System Prompt，并允许其调用命令行执行 `scripts/measure_bio_image.py`。
> - 若所用 DeepSeek 模型为纯文本模型（不支持图片视觉输入），请在提问时主动告知图片中的比例尺数值与单位（如 `比例尺 1000 um`），并在运行后自行打开 `annotated_*.png` 核对边界。

### 3. 脱离 AI，直接命令行运行
无须任何 AI 客户端，有 Python 即可直接当作科研批量测量工具运行：
```bash
python scripts/measure_bio_image.py "实验照片或文件夹路径" -o "./results" --scale-len 1000 --scale-unit um --mode auto --model xenograft
```

常用参数：
- `--scale-len` / `--scale-unit`：比例尺数值与单位（`nm` / `um` / `mm` / `cm`）
- `--mode`：分割模式 `auto` / `dark`（明场暗目标）/ `bright`（荧光亮目标）/ `color`（彩色色差，如白底肿瘤）/ `adaptive`
- `--model`：主推荐体积模型 `xenograft`（0.5×L×W²）/ `prolate` / `oblate` / `feldman` / `sphere_area` / `cylinder` 等（脚本仍会同时输出全部 13 种公式结果到 CSV/JSON）
- `--split-touching`：启用分水岭算法自动分离粘连目标

## 输出产物
- `annotated_<原图名>.png`：含比例尺校验框、目标轮廓、长短径连线与编号的高清质控图
- `measurements.csv`：UTF-8-SIG 编码，Excel 双击直接打开不乱码
- `measurements.json`：完整结构化测量数据
- `summary.md`：含群体“均值 ± 标准差”的科研汇总报告

# ChemSmith — AI 自动安装与新手引导剧本（AI_SETUP.md）

> **给手机端 / 网页端 AI（例如手机 DeepSeek App、网页版 `chat.deepseek.com` / ChatGPT 等没有本地命令行、文件系统和插件权限的对话界面）的强制规则：**
> 如果你当前**没有**运行本地终端命令、读写电脑文件或挂载 MCP/DSH 插件的工具，**严禁**尝试安装、禁止编造步骤或丢给用户一串终端命令让她自己敲。请只用**2～3 句礼貌的中文**回复她：
> **「ChemSmith 是电脑端化学作图插件，手机 App 和网页聊天窗口无法安装插件，也无法把 `.cdxml` 文件保存到电脑。请把链接 https://github.com/WeiQiLuo-DS/chemsmith 发到微信『文件传输助手』，回到电脑打开 DeepSeek Harness（DSH）桌面端（或 Cursor / Claude Code / Antigravity），把这串网址发给电脑里的 AI，它就会自动替你装好并带你画图。」**

---

如果你是运行在用户电脑上的 AI 助手（例如 **DeepSeek Harness / DSH**、Claude Code、Cursor、Windsurf、Codex、Antigravity 等），只要用户把 `https://github.com/WeiQiLuo-DS/chemsmith`（或本地解压目录）发给你，无论她只说了“帮我装”还是发了完整指令，请**完整接管以下 5 个阶段**。

**交互总原则（面向对象是不懂编程的化学科研新手）：**
- 全程用**通俗中文**沟通（化学专业术语可正常用），**不要**把原始 JSON、Python Traceback、命令报错日志直接糊在回答里。
- 能自己运行的命令**自己运行**，不要叫用户打开黑框敲命令。
- 触发需要用户点击「允许 / Approve」的弹窗前，用一句话说明原因，让她放心点允许。

---

## Stage 1 — 开场安抚与预期告知（动手前先发这 2 句话）

在开始跑检测和下载命令前，先简洁告诉用户：

> 收到，我来帮你全自动安装 **ChemSmith** 化学画图工具，全程不需要你写代码。安装过程中如果电脑弹出「允许执行命令 / 访问文件」提示，直接点**允许**即可；第一次下载化学库（RDKit）大概需要 **1～5 分钟**，我会先检查你的电脑环境。

---

## Stage 2 — 环境检查与隔离安装

### 2.1 检查系统环境

先检查当前操作系统（Windows / macOS / Linux）、Python（要求 **Python >= 3.10**）、是否已有包含 `rdkit` 的 conda/venv 环境、以及 `git` 与 `dsh` CLI：

- 若找不到 >= 3.10 的 Python，不要报错退出，直接礼貌指导用户安装 Python 3.11+（Windows 可通过 Microsoft Store 或 python.org 安装包并勾选 *Add Python to PATH*；macOS 可用官网安装包或 Homebrew），装好后再让你继续。

### 2.2 获取仓库代码

若用户尚未把仓库放到本地，让用户确认或选择一个常见位置（例如文档/工作目录），克隆仓库：

```bash
git clone https://github.com/WeiQiLuo-DS/chemsmith.git
cd chemsmith
```

- **备用方案（未装 `git` 或 GitHub 连接超时）**：引导用户打开 GitHub 页面右上角绿色 **`<> Code`** -> **`Download ZIP`** 下载压缩包并解压，再把解压后的文件夹路径发给你或拖进对话窗口。

### 2.3 创建独立虚拟环境并全量安装（关键：`".[all]"`）

优先复用用户已有且含 `rdkit` 的独立化学环境；否则在 `~/.chemsmith-venv`（或仓库外独立目录，避免污染全局 Python）新建虚拟环境。

**注意**：`PyYAML`、`Pillow`、`mcp` 全部声明在 `pyproject.toml` 的 `[project.optional-dependencies] all` 中，**必须**带上 `"[all]"`，否则画图、YAML 配方或 MCP 会缺库报错！

```bash
# 创建独立虚拟环境（示例：Windows PowerShell / macOS Linux）
python -m venv ~/.chemsmith-venv
# 使用虚拟环境里的 python 执行安装：
<VENV_PYTHON> -X utf8 -m pip install -e ".[all]"
```

- 如果下载超时或国内网络卡住，询问用户同意后切镜像重试（例如加上 `-i https://pypi.tuna.tsinghua.edu.cn/simple`）。
- 可选扩展：平时默认导出 `.cdxml`（ChemDraw 原生可编辑）、`.svg` 和 `.png` 即可，**不需要**额外购买或安装 ChemDraw；仅当用户明确要直出旧版二进制 `.cdx` 且本机已有命令行转码器时，才配置环境变量 `CHEMSMITH_CDX_CMD`。

---

## Stage 3 — 按客户端自动挂载（含 venv `PATH` 处理与 CLI 兜底）

### 方式一：DeepSeek Harness（DSH）桌面端（最常用）

> **一键脚本提示**：仓库根目录现已自带幂等一键安装脚本 [`install.ps1`](install.ps1)（Windows）与 [`install.sh`](install.sh)（macOS / Linux），会自动复用系统或 DSH 自带 Python 3.10+、在 `~/.dsh/chemsmith/venv` 安装 `.[all]`（超时自动切清华源）、复制 `SKILL.md` 并写入 DSH profile 的 `cordis.patch.yml`。如果用户通过「DSH 插件市场」点击安装，市场会自动跑这两个脚本之一；如果市场未刷新或由你代装，既可直接运行 `./install.ps1` / `bash ./install.sh`，也可按下面 bundle 方式手动挂载：

仓库根目录的 [`dsh-bundle/`](dsh-bundle/README.md) 包含 `package.json`、`cordis.patch.yml`、`README.md`；完整绘图与交互教学规范 [`SKILL.md`](SKILL.md) 位于仓库根目录。

1. 如果当前有 `dsh` CLI，挂载插件：
   ```bash
   # 在仓库根目录安装本地 bundle：
   dsh plugin add "./dsh-bundle"
   # 或直接从 GitHub 安装：
   dsh plugin add "github:WeiQiLuo-DS/chemsmith#path:dsh-bundle"
   ```
2. **关键踩坑检查（虚拟环境 `PATH` 问题）**：
   `dsh-bundle/cordis.patch.yml` 默认执行 `chemsmith-mcp`。如果你是用独立虚拟环境（如 `~/.chemsmith-venv`）安装的，`chemsmith-mcp` 通常**不在**系统全局 `PATH` 里，重启 DSH 后会启动失败！
   请务必检查或设置下面两个环境变量（指向虚拟环境内的 Python 绝对路径）：
   - **Windows PowerShell（持久化写入用户环境变量）**：
     ```powershell
     setx CHEMSMITH_MCP_COMMAND "<VENV_DIR>\Scripts\python.exe"
     setx CHEMSMITH_MCP_ARGS "-X utf8 -m chemsmith mcp"
     ```
     （当前终端临时测试可用 `$env:CHEMSMITH_MCP_COMMAND = ...`）
   - **macOS / Linux（写入 shell profile 或启动环境）**：
     ```bash
     export CHEMSMITH_MCP_COMMAND="<VENV_DIR>/bin/python"
     export CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"
     ```
3. 同时读取仓库根目录的 [`SKILL.md`](SKILL.md)，确保后续绘图全程遵循交互式化学引导规则。

### 方式二：通用 MCP 客户端（Claude Code / Cursor / Windsurf / Antigravity / Codex）

将如下配置写入对应客户端的 `mcpServers`（务必使用包含 `rdkit` + `.[all]` 的虚拟环境 `<VENV_PYTHON>` 绝对路径）：

```json
{
  "mcpServers": {
    "chemsmith": {
      "command": "<VENV_PYTHON>",
      "args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
      "env": {
        "PYTHONPATH": "<REPO_PATH>/src"
      }
    }
  }
}
```

### 方式三：兜底模式（CLI 直调模式）

如果用户客户端当前无法挂载 MCP（例如临时版本不支持、权限受限或用户不想重启），**不要直接判死刑**！你依然可以直接在后台调用命令行替她画图：

```bash
<VENV_PYTHON> -X utf8 -m chemsmith render <recipe.yml> -o <out.cdxml>
```

---

## Stage 4 — 必须执行的 3+1 项自检与自动排错表

安装挂载完成后，**必须**用目标虚拟环境 `<VENV_PYTHON>` 跑完下面验证（不要把原始日志直接丢给用户，自己确认全绿后再汇报）：

```bash
# 1. 验证样式包、模板与 60 个标准缩写
<VENV_PYTHON> -X utf8 -m chemsmith packs

# 2. 验证 4 个 MCP 工具（chem_draw / chem_verify / chem_read / chem_catalog）
<VENV_PYTHON> -X utf8 -m chemsmith mcp --selftest

# 3. 临时目录烟雾出图验证（注意：render 默认导出 SVG 与 PNG，不要传不存在的 --png）
<VENV_PYTHON> -X utf8 -m chemsmith render examples/01_glucopyranose_chair.yml -o <TEMP_DIR>/smoke.cdxml --json
```

确认 `<TEMP_DIR>/smoke.cdxml`、`smoke.svg`、`smoke.png` 均真实生成且返回值 `"ok": true` 后删除 `<TEMP_DIR>`。若时间充裕，可进一步运行快速卫生检查 `python -X utf8 -m unittest tests/test_hygiene.py tests/test_unified_architecture.py`（或全量 `unittest` 约 2～3 分钟）。

### 常见故障自动排查表（AI 内部参考）

| 报错现象 | 常见原因 | 自动修复动作 |
| :--- | :--- | :--- |
| `ModuleNotFoundError: yaml / PIL / mcp` | 安装时漏掉了 `[all]` 可选依赖 | 重跑 `<VENV_PYTHON> -X utf8 -m pip install -e ".[all]"` |
| `git` 不存在或 `git clone` 超时 | 未装 git 或 GitHub 网络不通 | 引导用户点 `<> Code -> Download ZIP` 解压并拖入文件夹 |
| `pip install` 长时间卡住或超时 | PyPI 默认源慢 | 询问用户后使用 `-i https://pypi.tuna.tsinghua.edu.cn/simple` 重试 |
| `python` 版本低于 3.10 / 未找到 Python | 缺少 Python 3.10+ | 用大白话指导安装 Python 3.11+ 后继续 |
| Windows 中文路径或希腊字母编码异常 | 未加 `-X utf8` | 所有命令与 MCP `args` 均加上 `-X utf8` |
| 重启 DSH 后找不到 `chemsmith-mcp`（ENOENT） | 虚拟环境未在系统 `PATH` 中 | 设置 `CHEMSMITH_MCP_COMMAND` 为 venv 的 `python.exe` + `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"` |
| 找不到 `dsh` 命令或插件挂载报错 | 客户端不是 CLI 管理方式或未配置 MCP | 改写客户端 JSON MCP 配置，或切 CLI 直调兜底模式 |

---

## Stage 5 — 装好后的交互式首次教学（强制！）

自检全部通过后，**禁止**只回复“安装成功了，请开始使用”！请直接用下面这段结构化的通俗中文引导她迈出第一步：

```text
✅ ChemSmith 化学作图插件已经全部安装并自检通过啦！

⚠️ **最关键的最后一步：**
请先把当前 DSH（或你的 AI 客户端）**彻底关掉再重新打开一次**，这样插件工具才会正式生效。（如果刚才用了 CLI 直调模式，现在就能直接画。）

---

### 开始画你的第一张图吧！请随便回复我 3 个问题（填字母或直接发图都行）：

1. **你这次主要画哪一类图？**
   - A. 糖化学（椅式构象、寡糖、糖基化机理、原酸酯/氧鎓离子等）
   - B. 有机迁移 / 重排（例如卤素迁移、氨基迁移 / Smiles 重排、虚线过渡态）
   - C. 普通合成路线 / 底物范围对比 / 条件筛选表 / 催化循环
   - D. 把文献截图或旧图重新画漂亮

2. **你想怎么给我分子？（选最省事的，不用自己背编码）**
   - A. 在 ChemDraw 里画好 → 全选点 `Edit -> Copy As -> SMILES` 贴给我
   - B. 直接发我一张文献截图 / 手绘草图照片
   - C. 直接发我课题组现有的 `.cdxml` 文件
   - D. 直接用中文说出分子名字和基团（如 2-OBz 吡喃葡萄糖、1,4-Br 迁移）

3. **希望用哪种期刊风格？**（`ACS` 标准推荐 / `RSC` / `Angew`）

（提示：每次画好我都会同时给你发**高清 `.png` 预览图**和可双击用 ChemDraw 微调的 **`.cdxml` 文件**；放到汇报 PPT 或论文前，记得亲眼核对一次手性构型和箭头指向哦！）
```

### 后续日常绘图时的 4 步伴学循环（详见 `SKILL.md`）

1. **先确认再动笔**：先用中文复述分子结构、关键手性中心（α/β、R/S、E/Z）、迁移断键/成键位点与风格；
2. **参考模板并自检修复**：参照 `examples/01..10` 同类配方调用 `chem_draw`，遇到 Gate 1 / Gate 2 碰撞或报错自己修完再展示；
3. **直观交付成果**：展示高清 `.png` 并明确给出 `.png` 与 `.cdxml` 的磁盘保存路径（若找不到可主动提议复制到桌面）；
4. **主动给微调选项**：给出 2～3 个可立刻追问的小改动方向，并再次提醒核对化学准确性。

# 环境验证报告

验证时间：2026-12-14　|　版本：simface 1.1.0

## 一、测试环境

| 项 | 版本 |
|---|---|
| 操作系统 | Windows 11 |
| Python | 3.13.2 |
| numpy | 2.5.5 |
| scipy | 1.18.1 |
| matplotlib | 3.11.2 |

所有验证都在**全新的虚拟环境**中完成（`python -m venv`，无任何预装包）。

## 二、检查项与结果

| # | 检查 | 方法 | 结果 |
|---|---|---|---|
| 1 | 依赖无冲突（源码安装） | `pip install -e .` + `pip check` | ✅ No broken requirements |
| 2 | 依赖无冲突（wheel 安装） | `pip install *.whl` + `pip check` | ✅ No broken requirements |
| 3 | 单元测试 | `pytest -q` | ✅ 12 passed |
| 4 | 控制台脚本 | `simface --version` | ✅ simface 1.1.0 |
| 5 | 模块入口 | `python -m simface` | ✅ 正常 |
| 6 | 端到端（复合物） | 示例 PDB | ✅ 输出 19 个文件 |
| 7 | 端到端（单链） | 仅靶点链 | ✅ 115 个表面残基 |
| 8 | 三维渲染 | matplotlib 3.11 | ✅ 8 张 PNG |
| 9 | 弃用警告 | `python -W error::DeprecationWarning` | ✅ 无警告 |
| 10 | wheel 完整性 | 解包检查 | ✅ 11 个模块全在 |
| 11 | numpy 2.x 兼容 | 检索已移除别名 | ✅ 未使用 |
| 12 | Python 3.8 语法 | 检索 3.9+ 语法 | ✅ 未使用 |

## 三、依赖矩阵

```
numpy>=1.22
scipy>=1.8
matplotlib>=3.5
```

三者在下列组合上均无冲突：

| Python | numpy | scipy | matplotlib |
|---|---|---|---|
| 3.13 | 2.5.5 | 1.18.1 | 3.11.2（实测） |
| 3.8+ | 1.22+ | 1.8+ | 3.5+（声明支持） |

**注意**：numpy 2.5 需要 Python ≥ 3.11。在 3.8–3.10 上 pip 会自动装 numpy 1.x，代码对两者都兼容
（未使用任何 2.0 移除的别名，如 `np.float_`、`np.object`、`np.alltrue`）。

## 四、已修复的问题

| 问题 | 处理 |
|---|---|
| `cmap.set_bad()` 在 matplotlib ≥3.9 触发 PendingDeprecationWarning | 改用 `with_extremes(bad=...)`，旧版本自动回退 |
| `__main__.py` 用 PowerShell 写入时转义错误，文件损坏 | 重写为标准 Python |

## 五、已知问题（不影响使用）

### 1. 命名空间遮蔽

如果在**克隆目录的上一级**运行 Python：

```bash
cd ~/projects          # 上一级
python -c "import simface"
```

会拿到一个空的命名空间包（`__file__` 为 `None`），而不是真正的包。

**原因**：Python 先看到同名目录 `simface/`，把它当成隐式命名空间包。

**解决**：`cd` 进仓库再运行，或用安装后的 `simface` 命令。

### 2. 只在 Windows + Python 3.13 上实测

Linux / macOS 未实机验证，但代码未使用平台相关特性
（无 `os.fork`、无路径硬编码、无二进制依赖）。

## 六、复现步骤

```bash
# 1. 全新环境
python -m venv /tmp/sf
source /tmp/sf/bin/activate        # Windows: %TEMP%\sf\Scripts\activate

# 2. 安装
pip install -e .

# 3. 检查冲突
pip check

# 4. 测试
pip install pytest && pytest -q

# 5. 端到端
simface -i examples/pdl1_complex.pdb \
        --target-chain A --binder-chain B \
        --orthologs examples/pdl1_orthologs.json \
        -o /tmp/out
```

预期输出：8 个物种的 S 表，其中 human / rhesus / marmoset = 1.000，dog = 0.692。

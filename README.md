# ncRNA Deduplication

使用 MMseqs2 对 ncRNA 数据进行序列去重的脚本和数据文件。

## 文件说明

### 去重脚本

| 文件 | 说明 |
|------|------|
| `mmseqs_deduplication.py` | 纯序列与配对数据交叉去重脚本 |
| `dedup_internal.py` | 序列内部自我去重脚本 |

### 去重数据

| 文件 | 说明 | 阈值参数 |
|------|------|---------|
| `d_seq_11.txt` | 内部去重结果（90%一致性，80%覆盖度） | 一致性90%, 覆盖度80% |
| `d_seq_22.txt` | 内部去重结果（85%一致性，80%覆盖度） | 一致性85%, 覆盖度80% |

## 使用方法

### 1. 交叉去重（纯序列 vs 配对数据）

```bash
python mmseqs_deduplication.py
```

### 2. 内部去重

```bash
# 90%一致性阈值
python dedup_internal.py

# 85%一致性阈值
python dedup_internal_2.py
```

## 参数说明

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--min-seq-id` | 0.90 | 最小序列一致性阈值 |
| `--search-type` | 3 | 核苷酸搜索模式 |

## 依赖

- Python 3
- MMseqs2

## 安装MMseqs2

```bash
# 使用conda安装
conda install -c conda-forge -c bioconda mmseqs2

# 或使用brew安装（macOS）
brew install mmseqs2
```
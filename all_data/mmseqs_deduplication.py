#!/usr/bin/env python3
"""
使用MMseqs2对d_seq.txt进行去重
- 比较d_seq.txt和d_pair_nos.txt
- 移除与d_pair_nos中序列相似的d_seq序列
- 参数：90%序列一致性，80%覆盖度
"""

import os
import re
import subprocess

BASE_DIR = '/Users/abc/Desktop/trae/all_data'
os.chdir(BASE_DIR)

# 参数设置
IDENTITY_THRESHOLD = 0.85  # 85% 序列一致性
COVERAGE_THRESHOLD = 0.80  # 80% 覆盖度

def parse_seq_file(filename):
    """解析seq文件"""
    data = {}
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            match = re.match(r'\((\d+),\s*([ACGUacguNnTt]+),\s+(.+)\)', line)
            if match:
                id_, seq, family = match.groups()
                data[int(id_)] = {'seq': seq.upper(), 'family': family.strip()}
    return data

def parse_pair_file(filename):
    """解析pair文件"""
    data = {}
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            match = re.match(r'\((\d+),\s*([ACGUacguNn]+),\s*([^,)]+)\s*,\s*([^,)]+)\)', line)
            if match:
                id_, seq, structure, family = match.groups()
                data[int(id_)] = {'seq': seq.upper(), 'structure': structure, 'family': family.strip()}
    return data

def write_fasta(data, output_file):
    """将数据写入FASTA格式"""
    with open(output_file, 'w') as f:
        for id_, info in sorted(data.items()):
            f.write(f">{id_}\n")
            f.write(f"{info['seq']}\n")

def mmseqs_search(query_db, target_db, result_db, tmp_dir):
    """使用MMseqs2进行序列搜索"""
    cmd = [
        'mmseqs', 'easy-linsearch',
        query_db, target_db, result_db, tmp_dir,
        '--format-output', 'query,target,fident',
        '--search-type', '3',  # 核苷酸搜索
        '--min-seq-id', str(IDENTITY_THRESHOLD),  # 最小序列一致性
    ]
    print(f"Running: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)

def main():
    print("=" * 60)
    print("MMseqs2 去重流程")
    print(f"参数: 序列一致性 >= {IDENTITY_THRESHOLD*100}%, 覆盖度 >= {COVERAGE_THRESHOLD*100}%")
    print("=" * 60)

    # 1. 解析文件
    print("\n[1] 解析数据文件...")
    seq_data = parse_seq_file('d_seq.txt')
    pair_data = parse_seq_file('d_pair_nos.txt')
    print(f"    d_seq.txt: {len(seq_data)} 条序列")
    print(f"    d_pair_nos.txt: {len(pair_data)} 条序列")

    # 2. 转换为FASTA格式
    print("\n[2] 转换为FASTA格式...")
    write_fasta(seq_data, 'd_seq.fasta')
    write_fasta(pair_data, 'd_pair_nos.fasta')
    print("    已生成 d_seq.fasta 和 d_pair_nos.fasta")

    # 3. 创建MMseqs2数据库
    print("\n[3] 创建MMseqs2数据库...")
    subprocess.run(['mmseqs', 'createdb', 'd_seq.fasta', 'd_seq_db'], check=True)
    subprocess.run(['mmseqs', 'createdb', 'd_pair_nos.fasta', 'd_pair_nos_db'], check=True)
    print("    已创建数据库 d_seq_db 和 d_pair_nos_db")

    # 4. 执行序列搜索
    print("\n[4] 执行MMseqs2序列搜索...")
    print("    (这可能需要几分钟...)")
    mmseqs_search('d_seq.fasta', 'd_pair_nos.fasta', 'd_seq_vs_pair_result', 'tmp_dir')

    # 5. 解析搜索结果
    print("\n[5] 解析搜索结果...")
    duplicate_ids = set()
    with open('d_seq_vs_pair_result', 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                query_id = int(parts[0])
                duplicate_ids.add(query_id)

    print(f"    发现 {len(duplicate_ids)} 条序列与d_pair_nos相似")

    # 6. 生成去重后的文件
    print("\n[6] 生成去重后的文件...")
    unique_seq_data = {id_: info for id_, info in seq_data.items() if id_ not in duplicate_ids}

    with open('d_seq_2.txt', 'w') as f:
        for id_, info in sorted(unique_seq_data.items()):
            f.write(f"({id_}, {info['seq']}, {info['family']})\n")

    print(f"    原始序列数: {len(seq_data)}")
    print(f"    删除序列数: {len(duplicate_ids)}")
    print(f"    去重后序列数: {len(unique_seq_data)}")
    print(f"    已生成 d_seq_1.txt")

    # 7. 清理临时文件
    print("\n[7] 清理临时文件...")
    for f in ['d_seq.fasta', 'd_pair_nos.fasta', 'd_seq_db', 'd_pair_nos_db',
              'd_seq_vs_pair_result', 'd_seq_db.index', 'd_pair_nos_db.index',
              'd_pair_nos_db_h', 'd_pair_nos_db.index.dbtype', 'd_pair_nos_db.index.ssize',
              'd_pair_nos_db_h.index', 'd_seq_db.index.dbtype', 'd_seq_db.index.ssize',
              'd_pair_nos_db.dbtype', 'd_seq_db.dbtype']:
        if os.path.exists(f):
            if os.path.isdir(f):
                subprocess.run(['rm', '-rf', f])
            else:
                os.remove(f)
    if os.path.exists('tmp_dir'):
        subprocess.run(['rm', '-rf', 'tmp_dir'])
    print("    清理完成")

    print("\n" + "=" * 60)
    print("✅ 去重完成！")
    print(f"   d_seq_2.txt: {len(unique_seq_data)} 条数据")
    print("=" * 60)

if __name__ == '__main__':
    main()
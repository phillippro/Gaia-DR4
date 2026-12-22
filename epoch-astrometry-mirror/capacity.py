#!/usr/bin/env python3
"""只读估算 Gaia DR4 下载时长和暗星表体积。网络估算只需要 Python 标准库。"""
import argparse
import csv
import json
import math
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent / 'capacity'
N_TRANSITS = 129_625_750_708
TOTAL_TB = 62 + 586 / 1000  # ESA Table 18.19, rounded input values in SI units


def estimate():
    with (BASE / 'sample24.csv').open(encoding='utf8') as f:
        q = list(csv.DictReader(f))
    with (BASE / 'encoding4.csv').open(encoding='utf8') as f:
        z = list(csv.DictReader(f))
    # One random file in each nearly equal stratum. Within each file,
    # select a row group with probability proportional to its row count.
    weights = [int(a['full_rows']) * int(a['files_in_stratum']) for a in q]
    fraction = sum(w * int(a['faint']) / int(a['rows']) for w, a in zip(weights, q)) / sum(weights)
    rows = fraction * N_TRANSITS
    print(f'分层样本 {len(q)} 个天区，暗星过境占比约 {fraction:.2%}，推算全天 {rows / 1e8:.1f} 亿行')
    for label, field in [('select_faint.py', 'pa_bytes'), ('DuckDB', 'db_bytes')]:
        bpr = sum(int(a[field]) for a in z) / sum(int(a['n']) for a in z)
        tb = rows * bpr / 1e12
        print(f'{label} 样本均值 {bpr:.1f} 字节/行，暗星副本约 {tb:.1f} TB，连同原始文件约 {tb + TOTAL_TB:.1f} TB')
    print('以上为预估文件净体积。索引、缓存、空闲余量及其他任务另计。')


def check_region(root, rid):
    """复核已验收的一个分区，不复制逐历元表。"""
    import duckdb
    if not re.fullmatch('[0-9AB][0-3]{2,6}', rid):
        raise ValueError('请输入分区标签，如 801032')
    folder = root / 'reports' / rid
    ref = json.loads((folder / 'summary.json').read_text(encoding='utf8'))
    index = folder / 'sources.parquet'
    files = sorted((root / 'Astrometry/EpochAstrometry/data' / ('region=' + rid)).rglob('*.parquet'))
    if ref['region'] != rid or len(files) != ref['epoch_files'] or not index.is_file():
        raise ValueError('原始分片或索引不完整，请先 verify --export-sources')
    with duckdb.connect() as db:
        db.execute("SET threads=2")
        db.execute("SET memory_limit='2GB'")
        result = db.execute("""
          SELECT count(DISTINCT e.source_id), count(*)
          FROM read_parquet(?, hive_partitioning=false) e
          SEMI JOIN (SELECT source_id FROM read_parquet(?, hive_partitioning=false)
                     WHERE isfinite(phot_g_mean_mag) AND phot_g_mean_mag>16) s
          USING(source_id)
        """, [[str(p) for p in files], str(index)]).fetchone()
    if result != (ref['g_gt_16'], ref['g_gt_16_transit_rows']):
        raise ValueError('分区计数与 summary.json 不同，请重新校验')
    print(f'分区 {rid} 索引查询一致，{result[0]:,} 个暗星源，{result[1]:,} 条过境。未导出副本。')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument('--gbps', type=float, help='任务可用的标称带宽，单位 Gbit/s，默认 1')
    modes.add_argument('--MBps', type=float, help='实测平均有效速度，单位 MB/s，已包含效率损失')
    p.add_argument('--eff', type=float, help='标称带宽利用率 (0,1]，默认 0.7')
    p.add_argument('--reuse-tb', type=float, default=0, help='已校验且可复用的两表原始文件合计 TB')
    p.add_argument('--root', type=Path, help='可选，与 --check-region 一起使用，读取一个完整分区')
    p.add_argument('--check-region', help='可选，以源索引复核某分区的暗星数和过境数')
    a = p.parse_args()
    if not 0 <= a.reuse_tb <= TOTAL_TB:
        p.error('--reuse-tb 应介于 0 和 62.586 之间')
    if (a.root is None) != (a.check_region is None):
        p.error('--root 和 --check-region 须同时使用')
    if (a.check_region and a.MBps is None and a.gbps is None
            and a.eff is None and a.reuse_tb == 0):
        check_region(a.root.expanduser().resolve(), a.check_region)
        return
    if a.MBps is not None:
        if a.eff is not None:
            p.error('实测速率不能再次折算利用率')
        rate = a.MBps
    else:
        eff = 0.7 if a.eff is None else a.eff
        if not 0 < eff <= 1:
            p.error('--eff 应大于 0 且不超过 1')
        rate = (1 if a.gbps is None else a.gbps) * 125 * eff
    if not math.isfinite(rate) or rate <= 0:
        p.error('速度必须是有限正数')
    remaining = TOTAL_TB - a.reuse_tb
    hours = remaining * 1e6 / rate / 3600
    estimate()
    print(f'剩余约 {remaining:.3f} TB，按 {rate:.2f} MB/s 连续传输，约需 {hours:.1f} 小时或 {hours/24:.2f} 天。')
    print('不含独立的排队、校验和导出耗时。未自动抵扣硬盘上的文件。')
    if a.check_region:
        check_region(a.root.expanduser().resolve(), a.check_region)


if __name__ == '__main__':
    main()

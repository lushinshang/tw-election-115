#!/usr/bin/env python3
"""中選會「各投票所結果下載」xls/xlsx → CSV，並產生檔案清單 data/manifest.json

用法（在專案根目錄）：
    uv run --with xlrd --with openpyxl python3 scripts/build.py

輸入：全國投開票所一覽表/計票/*/*.xls、全國投開票所一覽表/公投/*/*.xlsx（原檔不修改）
輸出：
    data/csv/...          原始表逐分頁轉成的 CSV（資料夾結構同原檔，內容不做任何計算）
    data/manifest.json    CSV 清單，供 index.html 讀取；所有加總與比率都由 index.html 的 JS 計算
"""
import csv
import glob
import json
import os
import re
import warnings

import openpyxl
import xlrd

warnings.filterwarnings("ignore", message="Workbook contains no default style")

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(BASE, "全國投開票所一覽表")
CSV_DIR = os.path.join(BASE, "data", "csv")


def rel(p):
    return os.path.relpath(p, BASE).replace(os.sep, "/")


def write_csv(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        csv.writer(f).writerows(rows)


def cell(v):
    if v is None:
        return ""
    if isinstance(v, float) and v.is_integer():
        return int(v)
    return v


files = []
for p in sorted(glob.glob(os.path.join(SRC, "計票", "*", "*.xls"))):
    wb = xlrd.open_workbook(p)
    stem = os.path.splitext(os.path.basename(p))[0]
    folder = os.path.basename(os.path.dirname(p))  # 例：63000臺北市
    for sh in wb.sheets():
        name = stem + (".csv" if wb.nsheets == 1 else "__" + sh.name.replace("/", "_") + ".csv")
        out = os.path.join(CSV_DIR, "計票", folder, name)
        write_csv(out, [[cell(v) for v in sh.row_values(r)] for r in range(sh.nrows)])
        files.append({"group": "計票", "table": re.match(r"縣表(3-\d)", stem).group(1),
                      "county": folder[5:], "sheet": sh.name, "csv": rel(out), "original": rel(p)})

for p in sorted(glob.glob(os.path.join(SRC, "公投", "*", "*.xlsx"))):
    wb = openpyxl.load_workbook(p, read_only=True)
    stem = os.path.splitext(os.path.basename(p))[0]
    folder = os.path.basename(os.path.dirname(p))  # 例：公投-臺北市
    for ws in wb.worksheets:
        name = stem + (".csv" if len(wb.worksheets) == 1 else "__" + ws.title.replace("/", "_") + ".csv")
        out = os.path.join(CSV_DIR, "公投", folder, name)
        write_csv(out, [[cell(v) for v in row] for row in ws.iter_rows(values_only=True)])
        files.append({"group": "公投", "table": ws.title, "county": folder[3:], "sheet": ws.title,
                      "csv": rel(out), "original": rel(p)})

manifest = {"source": "https://vote.cec.gov.tw/home/zh-TW/", "files": files}
with open(os.path.join(BASE, "data", "manifest.json"), "w", encoding="utf-8") as f:
    json.dump(manifest, f, ensure_ascii=False, indent=1)

print(f"原檔 {len(set(x['original'] for x in files))} 個 → CSV {len(files)} 個")

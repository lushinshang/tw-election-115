#!/usr/bin/env python3
"""內政部鄉鎮市區界線 → 簡化的 TopoJSON（data/geo/towns.topo.json）

用法（在專案根目錄）：
    uv run --with pyshp --with shapely --with topojson python3 scripts/build_geo.py

來源：內政部國土測繪中心「鄉鎮市區界線（TWD97經緯度）」114/03/18 版
      https://data.gov.tw/dataset/7441 ，政府資料開放授權條款第 1 版
輸出：一個 TopoJSON，物件 towns 含 368 個鄉鎮市區（properties：county、town、code）
      縣市層級由頁面以鄉鎮的共用邊界推得，不另存縣市形狀，確保縣市界與鄉鎮界完全對齊
處理：
      - 只保留 TOWN_MOI_1140318.*，原始 zip 下載到暫存資料夾，不進 repo
      - 不畫遠離本島與金馬澎的島嶼：東沙、南沙（中心點在東經 118 度以西或北緯 21.5 度以南）、
        釣魚臺列嶼（中心點在東經 122.5 度以東）
      - 以共用邊界的拓撲簡化，相鄰鄉鎮之間不會出現縫隙
"""
import json
import os
import sys
import tempfile
import urllib.parse
import urllib.request
import zipfile

import shapefile
import topojson
from shapely.geometry import MultiPolygon, mapping, shape

URL = ("https://www.tgos.tw/tgos/VirtualDir/Product/3fe61d4a-ca23-4f45-8aca-4a536f40f290/"
       + urllib.parse.quote("鄉(鎮、市、區)界線1140318.zip"))
STEM = "TOWN_MOI_1140318"
EPSILON = float(os.environ.get("GEO_EPSILON", "0.0006"))  # 簡化容許誤差（度），約 60 公尺

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "data", "geo", "towns.topo.json")


def keep(poly):
    c = poly.centroid
    return 118.0 <= c.x <= 122.5 and c.y >= 21.5


with tempfile.TemporaryDirectory() as tmp:
    zpath = os.path.join(tmp, "town.zip")
    print("下載", URL)
    urllib.request.urlretrieve(URL, zpath)
    with zipfile.ZipFile(zpath) as z:
        for name in z.namelist():
            if name.startswith(STEM + "."):
                z.extract(name, tmp)
    sf = shapefile.Reader(os.path.join(tmp, STEM), encoding="utf-8")
    towns, dropped = [], []
    for sr in sf.iterShapeRecords():
        rec = sr.record.as_dict()
        geom = shape(sr.shape.__geo_interface__)
        parts = list(geom.geoms) if isinstance(geom, MultiPolygon) else [geom]
        kept = [p for p in parts if keep(p)]
        if len(kept) < len(parts):
            dropped.append(f"{rec['COUNTYNAME']}{rec['TOWNNAME']}：{len(parts) - len(kept)} 塊")
        if not kept:
            sys.exit(f"整個鄉鎮被排除：{rec}")
        g = kept[0] if len(kept) == 1 else MultiPolygon(kept)
        towns.append({"type": "Feature", "geometry": mapping(g),
                      "properties": {"county": rec["COUNTYNAME"], "town": rec["TOWNNAME"], "code": rec["TOWNCODE"]}})

topo = topojson.Topology(
    {"type": "FeatureCollection", "features": towns},
    object_name="towns",
    toposimplify=EPSILON, prequantize=1e5, topology=True,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
data = json.loads(topo.to_json())
# 套件會把輸入的原始座標原封留在每個 geometry 的 "geometry" 欄位，只保留 TopoJSON 需要的 type／arcs／properties
for obj in data["objects"].values():
    obj["geometries"] = [{"type": g["geometry"]["type"] if "geometry" in g else g["type"],
                          "arcs": g["arcs"], "properties": g["properties"]}
                         for g in obj["geometries"]]
with open(OUT, "w", encoding="utf-8") as f:
    json.dump(data, f, ensure_ascii=False, separators=(",", ":"))

print("排除的離島：", "；".join(dropped) or "無")
print(f"鄉鎮 {len(towns)}、輸出 {os.path.getsize(OUT) / 1024:.0f} KB → {os.path.relpath(OUT, BASE)}")

#!/usr/bin/env python3
"""六角格地圖版面：data/geo/towns.topo.json → data/geo/hex.json

用法（在專案根目錄）：
    uv run --with numpy --with scipy python3 scripts/build_hex.py

做法（每個地區一格、面積相同）：
  1. 以各鄉鎮的面積中心點（經度乘 cos 23.7° 的等距投影）為位置；金門、連江平移到本島左側（同地圖插圖框的做法）
  2. 縣市優先：每個縣市從自己的中心開始，同時往相鄰的空格擴張，直到格數等於鄉鎮數 → 每個縣市必然連成一塊
  3. 縣市內以最佳指派（scipy linear_sum_assignment）把鄉鎮放到最近的格子，再做縣市內兩兩交換，提高相鄰保留率
  4. 縣市層級（22 格）手工排定（COUNTY_HAND）
格子座標為「奇數列右移半格」的六角格：x = col + (row 為奇數 ? 0.5 : 0)，y = row × 0.866（y 向下）
腳本最後自我檢查，未達標準就以非零狀態結束：
  - 368／22 個地區各一格、不重複
  - 每個縣市的格子連成一塊
  - 鄉鎮層級：原本相鄰的鄉鎮在六角格上仍相鄰的比例 ≥ 60%（本島）；平均位移 ≤ 1.5 格（本島）
"""
import heapq
import json
import math
import os
import random
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(BASE, "data", "geo", "towns.topo.json")
OUT = os.path.join(BASE, "data", "geo", "hex.json")
K = math.cos(math.radians(23.7))
MOVED = {"連江縣", "金門縣"}          # 平移到本島左側
OUTER = {"連江縣", "金門縣", "澎湖縣"}  # 不計入本島指標
random.seed(7)

d = json.load(open(SRC, encoding="utf-8"))
sx, sy = d["transform"]["scale"]; tx, ty = d["transform"]["translate"]
arcs = []
for a in d["arcs"]:
    x = y = 0; pts = []
    for dx, dy in a:
        x += dx; y += dy; pts.append(((x * sx + tx) * K, -(y * sy + ty)))  # y 向下，與螢幕一致
    arcs.append(pts)
T = d["objects"]["towns"]["geometries"]
polys = lambda g: g["arcs"] if g["type"] == "MultiPolygon" else [g["arcs"]]
ring_pts = lambda r: [p for i in r for p in (arcs[i] if i >= 0 else arcs[~i][::-1])]


def centroid(pts):
    A = cx = cy = 0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]):
        c = x0 * y1 - x1 * y0; A += c; cx += (x0 + x1) * c; cy += (y0 + y1) * c
    return (abs(A) / 2, cx / (3 * A), cy / (3 * A)) if A else (0, pts[0][0], pts[0][1])


towns = []
for g in T:
    parts = [centroid(ring_pts(p[0])) for p in polys(g)]
    area = sum(a for a, _, _ in parts)
    big = max(parts)  # 取面積最大的那一塊當位置（避免離島拉偏中心）
    towns.append({"county": g["properties"]["county"], "town": g["properties"]["town"], "x": big[1], "y": big[2], "area": area})
n_all = len(towns)

# 鄉鎮相鄰（共用邊界）
owner = {}
for k, g in enumerate(T):
    for p in polys(g):
        for r in p:
            for i in r:
                owner.setdefault(i if i >= 0 else ~i, set()).add(k)
ADJ = sorted({tuple(sorted(s)) for s in owner.values() if len(s) == 2})

# 金門、連江平移到本島左側：以本島最西點為準，留 2 格左右的空隙（格距之後才知道，先用鄉鎮平均間距估）
main_idx = [k for k, t in enumerate(towns) if t["county"] not in OUTER]
mx = np.array([[towns[k]["x"], towns[k]["y"]] for k in main_idx])
spacing = math.sqrt((np.ptp(mx[:, 0]) * np.ptp(mx[:, 1])) / len(main_idx))
west = mx[:, 0].min()
for cty, ty_frac in (("連江縣", .05), ("金門縣", .45)):
    ks = [k for k, t in enumerate(towns) if t["county"] == cty]
    cx = np.mean([towns[k]["x"] for k in ks]); cy = np.mean([towns[k]["y"] for k in ks])
    # 縮小離島內部間距（金門本島與烏坵相距約 130 公里，原比例會拉得很開）
    tgt_x = west - 2.5 * spacing; tgt_y = mx[:, 1].min() + ty_frac * np.ptp(mx[:, 1])
    for k in ks:
        dx, dy = towns[k]["x"] - cx, towns[k]["y"] - cy
        r = math.hypot(dx, dy); f = min(1, 1.2 * spacing / r) if r else 1
        towns[k]["x"] = tgt_x + dx * f; towns[k]["y"] = tgt_y + dy * f


def nbrs(r, c):
    return [(r, c - 1), (r, c + 1)] + ([(r - 1, c), (r - 1, c + 1), (r + 1, c), (r + 1, c + 1)] if r % 2 else [(r - 1, c - 1), (r - 1, c), (r + 1, c - 1), (r + 1, c)])


def is_nb(a, b):
    return b in nbrs(*a)


def layout(items, groups, adj, ratio, iters, reach=1.3, order=None):
    """items: [(x,y)]；groups: 每個 item 所屬群組（縣市）；回傳 {item: (row,col)}、格距 s。群組優先擴張保證連通。
    order：給定時依序讓每個群組擴張完才換下一個（人口密、面積小的縣市先拿格子，避免被鄰縣包圍）；否則同時擴張。"""
    P = np.array(items, dtype=float); n = len(P)
    xmin, ymin = P.min(0); xmax, ymax = P.max(0)
    area = (xmax - xmin) * (ymax - ymin)
    s = math.sqrt(area / (n * 1.9)) if n > 30 else max(np.ptp(P[:, 0]), np.ptp(P[:, 1])) / math.sqrt(n) / 1.1
    for _ in range(60):  # 調格距，使「中心點附近 1.3 格內」的候選格約為 ratio × n
        cells = {}
        for r in range(int((ymax - ymin) / (s * .866)) + 6):
            for c in range(int((xmax - xmin) / s) + 6):
                x = xmin + (c + (.5 if r % 2 else 0)) * s - 2.5 * s; y = ymin + r * s * .866 - 2.5 * s
                if np.sqrt(((P - [x, y]) ** 2).sum(1)).min() < reach * s: cells[(r, c)] = (x, y)
        if len(cells) > ratio * n * 1.03: s *= 1.03
        elif len(cells) < ratio * n * .97: s /= 1.03
        else: break
    gids = sorted(set(groups)); mem = {g: [i for i in range(n) if groups[i] == g] for g in gids}
    cap = {g: len(mem[g]) for g in gids}
    dist_g = {g: (lambda pts: (lambda cell: min(math.hypot(cells[cell][0] - p[0], cells[cell][1] - p[1]) for p in pts)))(P[mem[g]]) for g in gids}
    # 1) 縣市同時擴張：每次從所有縣市的邊界候選中，取離該縣市鄉鎮最近的一格
    owner_c, got = {}, {g: [] for g in gids}
    def grow(batch):
        heap = []
        for g in batch:
            cen = P[mem[g]].mean(0)
            free = [c for c in cells if c not in owner_c]
            if not free: return
            seed = min(free, key=lambda c: math.hypot(cells[c][0] - cen[0], cells[c][1] - cen[1]))
            heapq.heappush(heap, (0.0, g, seed))
        while heap:
            cost, g, cell = heapq.heappop(heap)
            if cell in owner_c or len(got[g]) >= cap[g]: continue
            owner_c[cell] = g; got[g].append(cell)
            if len(got[g]) < cap[g]:
                for q in nbrs(*cell):
                    if q in cells and q not in owner_c: heapq.heappush(heap, (dist_g[g](q) / s, g, q))
    if order: [grow([g]) for g in order]
    else: grow(gids)
    short = [g for g in gids if len(got[g]) < cap[g]]
    if short: return None, s, f"縣市被包圍、格子不足：{short}"
    # 2) 縣市內最佳指派
    pos = {}
    for g in gids:
        cs = got[g]; C = np.array([cells[c] for c in cs]); idx = mem[g]
        cost = ((P[idx][:, None, :] - C[None, :, :]) ** 2).sum(-1)
        ri, ci = linear_sum_assignment(cost)
        for i, j in zip(ri, ci): pos[idx[i]] = cs[j]
    # 3) 縣市內兩兩交換：提高相鄰保留，兼顧位移
    adj_of = {i: [] for i in range(n)}
    for a, b in adj: adj_of[a].append(b); adj_of[b].append(a)
    def local(i, cell): return sum(is_nb(cell, pos[j]) for j in adj_of[i]) - .5 * math.hypot(cells[cell][0] - P[i][0], cells[cell][1] - P[i][1]) / s
    multi = [g for g in gids if len(mem[g]) >= 2]
    for it in range(iters):  # 模擬退火：溫度由 0.6 降到 0.005，前期允許少量變差的交換以跳出局部最佳
        if not multi: break
        temp = .6 * (.005 / .6) ** (it / iters)
        g = random.choice(multi)
        a, b = random.sample(mem[g], 2)
        ca, cb = pos[a], pos[b]
        before = local(a, ca) + local(b, cb)
        pos[a], pos[b] = cb, ca
        after = local(a, cb) + local(b, ca)
        if after < before and random.random() >= math.exp((after - before) / temp): pos[a], pos[b] = ca, cb
    return pos, s, None


def contiguous(pos, groups):
    bad = []
    for g in sorted(set(groups)):
        cs = {pos[i] for i in range(len(groups)) if groups[i] == g}
        start = next(iter(cs)); seen = {start}; st = [start]
        while st:
            u = st.pop()
            for q in nbrs(*u):
                if q in cs and q not in seen: seen.add(q); st.append(q)
        if len(seen) != len(cs): bad.append(g)
    return bad


def normalize(pos):
    rmin = min(r for r, _ in pos.values()); cmin = min(c for _, c in pos.values())
    if rmin % 2: rmin -= 1  # 保持奇偶列不變（奇數列右移）
    return {k: (r - rmin, c - cmin) for k, (r, c) in pos.items()}


# ---- 鄉鎮層級 ----
items = [(t["x"], t["y"]) for t in towns]; groups = [t["county"] for t in towns]
best = None
# 擴張順序：每個鄉鎮平均面積越小（越密）越先擴張
dens = {c: np.mean([t["area"] for t in towns if t["county"] == c]) for c in set(groups)}
ORDER = sorted(dens, key=dens.get)
# ratio＝候選格數÷鄉鎮數。1.9 位移最小但版面有空洞、花東與西部之間有空格斷帶；1.7 兩項門檻都過且較緊湊（2026-11-29 決定）
for ratio, reach, seed in [(1.7, re, sd) for re in (1.5, 1.6) for sd in (1, 2, 3, 4, 5)]:
    random.seed(seed)
    pos, s, err = layout(items, groups, ADJ, ratio, 200000, reach, ORDER)
    if err: print(f"ratio {ratio} reach {reach} seed {seed}: {err}"); continue
    main_adj = [(a, b) for a, b in ADJ if groups[a] not in OUTER and groups[b] not in OUTER]
    kept = sum(is_nb(pos[a], pos[b]) for a, b in main_adj) / len(main_adj)
    # 位移：格子中心與原位置的距離（格），只算本島
    def cxy(rc): r, c = rc; return (c + (.5 if r % 2 else 0)), r * .866
    # 用最小平方對齊（平移＋等比縮放）「格座標」與原座標，量平均位移
    M = np.array([cxy(pos[k]) for k in main_idx]); Q = np.array([items[k] for k in main_idx]) / s
    M0 = M - M.mean(0); Q0 = Q - Q.mean(0)
    Q0 = Q0 * (float((M0 * Q0).sum()) / float((Q0 * Q0).sum()))  # 比例也對齊（六角格本身是另一個比例尺），再量位移
    disp = float(np.sqrt(((M0 - Q0) ** 2).sum(1)).mean())
    frag = contiguous(pos, groups)
    print(f"ratio {ratio} reach {reach} seed {seed}: 相鄰保留 {kept:.1%}、平均位移 {disp:.2f} 格、不連續縣市 {frag or '無'}")
    ok = not frag and kept >= .60 and disp <= 1.5
    score = (ok, kept - .1 * disp)
    if not frag and (best is None or score > best[0]):
        best = (score, ratio, pos, kept, disp)
if not best: sys.exit("鄉鎮層級：所有嘗試都有縣市不連續")
_, t_ratio, tpos, t_kept, t_disp = best
tpos = normalize(tpos)

# ---- 縣市層級：22 格手工排定（演算法排出的方位不自然，例如新竹市跑到新竹縣北邊） ----
# 每列寫「縣市: 橫向位置 x」；奇數列的 x 為 .5 結尾（奇數列右移半格）
COUNTY_HAND = [
    {"連江縣": 0, "臺北市": 5, "基隆市": 6},
    {"桃園市": 4.5, "新北市": 5.5},
    {"新竹市": 3, "新竹縣": 4, "宜蘭縣": 5},
    {"金門縣": 0.5, "苗栗縣": 3.5, "臺中市": 4.5, "花蓮縣": 5.5},
    {"彰化縣": 4, "南投縣": 5, "臺東縣": 6},
    {"澎湖縣": 1.5, "雲林縣": 3.5, "嘉義縣": 4.5, "高雄市": 5.5},
    {"嘉義市": 4, "臺南市": 5, "屏東縣": 6},
]
cnames = sorted(set(groups))
hand = {c: (r, x - (.5 if r % 2 else 0)) for r, row in enumerate(COUNTY_HAND) for c, x in row.items()}
assert sorted(hand) == cnames, f"手工版面縣市不符：{set(cnames) ^ set(hand)}"
assert all(c == int(c) for _, c in hand.values()), "奇偶列的 x 寫錯（偶數列整數、奇數列 .5）"
cpos = {i: (hand[c][0], int(hand[c][1])) for i, c in enumerate(cnames)}
cadj = sorted({tuple(sorted((cnames.index(groups[a]), cnames.index(groups[b])))) for a, b in ADJ if groups[a] != groups[b]})
c_kept = sum(is_nb(cpos[a], cpos[b]) for a, b in cadj) / len(cadj)
cpos = normalize(cpos)

# ---- 自我檢查與輸出 ----
assert len(tpos) == n_all == len(set(tpos.values())), "鄉鎮格子數或重複"
assert len(cpos) == len(cnames) == len(set(cpos.values())), "縣市格子數或重複"
frag = contiguous(tpos, groups)
problems = []
if frag: problems.append(f"縣市不連續：{frag}")
if t_kept < .60: problems.append(f"相鄰保留 {t_kept:.1%} < 60%")
if t_disp > 1.5: problems.append(f"平均位移 {t_disp:.2f} > 1.5 格")
out = {
    "note": "六角格（奇數列右移半格）：x = col + (row 為奇數 ? 0.5 : 0)，y = row × 0.866。由 scripts/build_hex.py 自 towns.topo.json 產生；金門、連江已平移到本島左側",
    "town": [{"county": towns[k]["county"], "town": towns[k]["town"], "row": tpos[k][0], "col": tpos[k][1]} for k in range(n_all)],
    "county": [{"county": c, "row": cpos[i][0], "col": cpos[i][1]} for i, c in enumerate(cnames)],
    "metrics": {"town_adjacency_kept": round(t_kept, 3), "town_mean_displacement": round(t_disp, 2), "county_adjacency_kept": round(c_kept, 3), "grid_ratio": t_ratio},
}
print(f"鄉鎮 {n_all} 格、縣市 {len(cnames)} 格；鄉鎮相鄰保留 {t_kept:.1%}、平均位移 {t_disp:.2f} 格；縣市相鄰保留 {c_kept:.1%}")
if problems:  # 未通過就不寫檔，保留既有的 hex.json
    sys.exit("未通過檢查（未寫入 " + os.path.relpath(OUT, BASE) + "）：" + "；".join(problems))
with open(OUT, "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, separators=(",", ":"))
print(f"檢查通過，輸出 {os.path.relpath(OUT, BASE)}（{os.path.getsize(OUT) / 1024:.0f} KB）")

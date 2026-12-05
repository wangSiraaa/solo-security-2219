"""实装与量测：用补修单在模型上真正恢复缺段，然后验证接缝、限位器与
旧教具继续演示的权利。

实装只动补修单准许的体素：缺段由单内分层件还原（采样起点 z0 对齐，
合法的非零起高材料保留真实层段），逐体素核对可改区后并入在役件；
随后在可改区内回填封闭空腔（接缝贴实，自包含、不依赖设计室模型）。
量测全部实测，不采信声明：
  接缝   —— 成品闭合、单连通（补丁与旧料长成一体）、无封闭空腔，
            接缝带逐层轮廓与获准轮廓 IoU；
  限位器 —— 保留榫段各孔插销过程仿真（插入/就位/卡持/取出）；
  权利   —— 新件号走验件台全流程，放行方可继续演示。
"""
from __future__ import annotations

import json
import os

from geom.grid import Grid, mesh_from_grid
from geom.mesh import (component_count, edge_report, read_stl, sha256_file,
                       write_stl_binary)
from geom.slicer import Bitmap, MeshSlicer, grid_from_mesh
from workshop import diagnose, fixture, station

APPLY_PITCH = diagnose.DIAG_PITCH   # 实装体素步长与诊断一致
SEAM_LAYER_H = 0.4                  # 接缝带复切层厚 (mm)
SEAM_BAND = 1                       # 接缝带：缺口上下各放宽的层数
IOU_MIN = 0.90
SCAN_PITCH = 0.5                    # 空腔洪泛审计步长 (mm)


def _in_box(c, box, eps=1e-6):
    return (box[0] - eps <= c[0] <= box[3] + eps
            and box[1] - eps <= c[1] <= box[4] + eps
            and box[2] - eps <= c[2] <= box[5] + eps)


def _backfill_enclosed(grid, box):
    """回填可改区内的封闭空腔（接缝贴实）。返回回填体素数。"""
    from collections import deque
    nx, ny, nz = grid.nx, grid.ny, grid.nz
    n = nx * ny * nz
    f = grid.field
    seen = bytearray(n)
    dq = deque()
    for k in range(nz):
        for j in range(ny):
            for i in (0, nx - 1):
                idx = i + nx * (j + ny * k)
                if f[idx] > 0 and not seen[idx]:
                    seen[idx] = 1
                    dq.append(idx)
    for k in range(nz):
        for i in range(nx):
            for j in (0, ny - 1):
                idx = i + nx * (j + ny * k)
                if f[idx] > 0 and not seen[idx]:
                    seen[idx] = 1
                    dq.append(idx)
    for j in range(ny):
        for i in range(nx):
            for k in (0, nz - 1):
                idx = i + nx * (j + ny * k)
                if f[idx] > 0 and not seen[idx]:
                    seen[idx] = 1
                    dq.append(idx)
    nxy = nx * ny
    while dq:
        idx = dq.popleft()
        for nb in (idx - 1, idx + 1, idx - nx, idx + nx, idx - nxy, idx + nxy):
            if 0 <= nb < n and not seen[nb] and f[nb] > 0:
                seen[nb] = 1
                dq.append(nb)
    filled = 0
    for idx in range(n):
        if f[idx] > 0 and not seen[idx]:
            c = diagnose._voxel_center(grid, idx)
            if _in_box(c, box):
                f[idx] = -1.0
                filled += 1
    return filled


def apply_order(order_path, out_dir, verbose=True):
    """按补修单恢复缺段 -> 新件号 STL。只写入准许改动的体素。"""
    with open(order_path, "r", encoding="utf-8") as fh:
        order = json.load(fh)
    if order["verdict"] != "ok":
        raise RuntimeError("补修单 %s 未开（%s），不得实装"
                           % (order["order_id"], order.get("reason", "?")))
    new_part = order["new_part"]

    def log(msg):
        if verbose:
            print(msg)

    log("[实装] %s：缺段由单内分层件还原（z0=%.2f，%d 层）"
        % (order["order_id"], order["segment"]["z0"],
           order["segment"]["layers"]))
    with open(order["segment"]["layerpack"], "r", encoding="utf-8") as fh:
        pack = json.load(fh)
    if pack.get("part") != new_part + ".seg" \
            or station.sha256_file(order["segment"]["layerpack"]) \
            != order["segment"]["pack_sha256"]:
        raise RuntimeError("分层件与补修单不符")
    seg_mesh, _style = station.restore_layerpack(pack)
    actual = read_stl(order["actual"]["stl"])

    # ---- 在役件 + 缺段 -> 同一体素场；缺段逐体素核对可改区后并入
    (ax0, ay0, az0), (ax1, ay1, az1) = actual.bounds()
    (sx0, sy0, sz0), (sx1, sy1, sz1) = seg_mesh.bounds()
    lo = (min(ax0, sx0), min(ay0, sy0), min(az0, sz0))
    hi = (max(ax1, sx1), max(ay1, sy1), max(az1, sz1))
    grid = Grid.for_bounds(lo, hi, APPLY_PITCH, pad=1.5)
    diagnose.fill_mesh_into_grid(grid, actual)
    g_seg = diagnose.same_geometry(grid)
    diagnose.fill_mesh_into_grid(g_seg, seg_mesh)
    box = order["modifiable_box"]
    n_add = n_blocked = 0
    f, f_seg = grid.field, g_seg.field
    for idx in range(len(f)):
        if f_seg[idx] < 0.0 <= f[idx]:
            if _in_box(diagnose._voxel_center(grid, idx), box):
                f[idx] = -1.0
                n_add += 1
            else:
                n_blocked += 1
    if n_blocked:
        raise RuntimeError("缺段 %d 体素越出可改区，实装中止" % n_blocked)
    log("  并入缺段 %d 体素（全部在可改区内）" % n_add)

    # ---- 接缝贴实：回填可改区内的封闭空腔（自包含，不读设计室模型）
    n_fill = _backfill_enclosed(grid, box)
    log("  接缝贴实：回填可改区内封闭空腔 %d 体素" % n_fill)

    mesh, style = mesh_from_grid(grid)
    os.makedirs(out_dir, exist_ok=True)
    stl_path = os.path.join(out_dir, "%s.stl" % new_part)
    write_stl_binary(mesh, stl_path)
    log("  新件号 %s -> %s（%d 面，%s）"
        % (new_part, stl_path, len(mesh.tris), style))
    return {"part": new_part, "stl": stl_path, "sha256": sha256_file(stl_path),
            "voxels_added": n_add, "voxels_backfilled": n_fill, "style": style,
            "triangles": len(mesh.tris)}


def _seam_band_iou(repaired, shell, z_lo, z_hi):
    """接缝带（缺口上下各放宽 SEAM_BAND 层）逐层轮廓 IoU 的最小值。"""
    sl_r = MeshSlicer(repaired, SEAM_LAYER_H, z0=0.0)
    sl_a = MeshSlicer(shell, SEAM_LAYER_H, z0=0.0)
    (x0, y0, _z0), (x1, y1, _z1) = shell.bounds()
    ox, oy = x0 - 1.0, y0 - 1.0
    nx = int((x1 - x0 + 2.0) / station.RASTER) + 1
    ny = int((y1 - y0 + 2.0) / station.RASTER) + 1
    k_lo = max(0, int((z_lo - 0.5) / SEAM_LAYER_H) - SEAM_BAND)
    k_hi = min(sl_a.nz - 1, int((z_hi + 0.5) / SEAM_LAYER_H) + SEAM_BAND)
    worst, worst_k = 1.0, -1
    for k in range(k_lo, k_hi + 1):
        loops_a, _d = sl_a.loops_at(k)
        loops_r, _d = sl_r.loops_at(k)
        bm_a = Bitmap.from_loops(loops_a, ox, oy, station.RASTER, nx, ny)
        bm_r = Bitmap.from_loops(loops_r, ox, oy, station.RASTER, nx, ny)
        inter = bm_a.intersect(bm_r).count()
        union = bm_a.union(bm_r).count()
        iou = inter / union if union else 1.0
        if iou < worst:
            worst, worst_k = iou, k
    return {"min_iou": round(worst, 4), "worst_layer": worst_k,
            "layers": [k_lo, k_hi]}


def verify_order(order_path, repaired_stl, out_dir="out/jobs", verbose=True):
    """量测：接缝 / 限位器 / 旧教具继续演示的权利。全部实测。"""
    with open(order_path, "r", encoding="utf-8") as fh:
        order = json.load(fh)
    with open(order["approved"]["spec"], "r", encoding="utf-8") as fh:
        spec = json.load(fh)
    rep = {"order": order["order_id"], "part": order["new_part"], "ok": True}

    def log(msg):
        if verbose:
            print(msg)

    log("[量测] %s（新件号 %s）" % (order["order_id"], order["new_part"]))
    mesh = read_stl(repaired_stl)

    # ---- 接缝：闭合、单连通（补丁与旧料长成一体）、无封闭空腔
    closed, _bad = edge_report(mesh)
    comps = component_count(mesh)
    voids = grid_from_mesh(mesh, SCAN_PITCH, pad=1.0).enclosed_void_count()
    rep["seam"] = {"closed": closed, "components": comps,
                   "enclosed_void_voxels": voids,
                   "ok": closed and comps == 1 and voids == 0}
    log("  接缝：闭合=%s 连通分量=%d 封闭空腔体素=%d"
        % (closed, comps, voids))

    # ---- 接缝带：逐层轮廓与获准轮廓比对
    shell, _dropped, _loose = diagnose.load_approved_shell(
        {"approved_obj": order["approved"]["obj"]}, spec)
    (gx0, gy0, gz0, gx1, gy1, gz1) = order["gap"]["bbox_mm"]
    band = _seam_band_iou(mesh, shell, gz0, gz1)
    band["ok"] = band["min_iou"] >= IOU_MIN
    rep["seam_band"] = band
    log("  接缝带：第 %d..%d 层轮廓最小 IoU=%.3f"
        % (band["layers"][0], band["layers"][1], band["min_iou"]))

    # ---- 限位器：保留榫段各孔插销过程仿真（实测，不读声明公差）
    base_job_path = order["base_job"]
    with open(base_job_path, "r", encoding="utf-8") as fh:
        base_job = json.load(fh)
    holes = {h["id"]: h for h in spec["interfaces"]["holes"]}
    slicer = MeshSlicer(mesh, base_job["layer_mm"], z0=0.0)
    all_loops = []
    for k in range(slicer.nz):
        loops, _d = slicer.loops_at(k)
        all_loops.append(loops)
    pins = []
    for pin_decl in base_job["pins"]:
        hole = holes[pin_decl["hole"]]
        gx = round(hole["at"][0] / fixture.GRID_PITCH) * fixture.GRID_PITCH
        gy = round(hole["at"][1] / fixture.GRID_PITCH) * fixture.GRID_PITCH
        pr = fixture.simulate_pin(all_loops, base_job["layer_mm"],
                                  gx, gy, pin_decl["type"])
        pr["hole"] = pin_decl["hole"]
        pins.append(pr)
        log("  限位器 插销 %s(%s)：插入 %.2f / 就位 %.2f / 取出 %.2f -> %s"
            % (pin_decl["hole"], pin_decl["type"], pr["insert_max_violation"],
               pr["seated_max_violation"], pr["remove_max_violation"],
               "合格" if pr["ok"] else "不合格"))
    rep["pins"] = pins
    rep["limiters_ok"] = all(p["ok"] for p in pins)

    # ---- 权利：新件号走验件台全流程（沿用基准任务参数，只换件号与来料）
    job = dict(base_job)
    job["part"] = order["new_part"]
    job["stl"] = repaired_stl
    os.makedirs(out_dir, exist_ok=True)
    job_path = os.path.join(out_dir, "%s.job.json" % order["new_part"])
    with open(job_path, "w", encoding="utf-8") as fh:
        json.dump(job, fh, ensure_ascii=False, indent=2, sort_keys=True)
    job_rep = station.run_job(job_path, verbose=verbose)
    rep["job"] = {"path": job_path, "decision": job_rep["decision"],
                  "reasons": job_rep["reasons"]}
    rep["demo_right_ok"] = job_rep["decision"] == "SHIP"
    log("  继续演示的权利：新件号验件 -> %s" % job_rep["decision"])

    rep["ok"] = (rep["seam"]["ok"] and band["ok"] and rep["limiters_ok"]
                 and rep["demo_right_ok"])
    return rep


if __name__ == "__main__":
    import sys
    applied = apply_order(sys.argv[1], "out/repair")
    print(json.dumps(verify_order(sys.argv[1], applied["stl"]),
                     ensure_ascii=False, indent=2, sort_keys=True))

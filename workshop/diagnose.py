"""诊断席：从保管员认可的旧件可检区域与真实轮廓，确定局部缺口、准许改动的
体素与须保留的公共榫段，给出补修单。

补修单的两条硬约束：
  * 可核短段 —— 缺段以带采样起点 z0 的分层件交付（合法的非零起高材料保留
    真实层段），工坊可独立还原复切核验，不依赖设计室模型；
  * 不带出原教具内部 —— 诊断只读取许可中声明的壳体对象与公开规格，私有对象、
    未引用顶点在进入前即被丢弃；缺段 = 获准区域 ∧ ¬实测，是公开输入的确定
    函数，成品段另做一次独立泄漏扫描。

在役件经"体素化->提面->再体素化"带来 ±1 体素表皮噪声，故判定分两层：
  缺口核 = 获准 ∧ ¬膨胀(实测)   —— 抗表皮噪声，用于可改区越界裁决；
  短段   = (获准 ∧ ¬实测) ∩ 可改区 ∩ 膨胀(缺口核) —— 只取真实缺口邻域内
    的表皮：既贴住实测面（核整体内缩 1 体素，单用会悬空），又剔除外表面
    噪声被许可区边界切出的孤立细条（与缺口核隔着实测材料，膨胀核够不到）。
缺口核伸出可改区 -> 判定 refuse，不开单。
"""
from __future__ import annotations

import json
import math
import os

from geom.grid import Grid, mesh_from_grid
from geom.mesh import (component_count, edge_report, read_obj, read_stl,
                       sha256_file, write_stl_binary)
from geom.slicer import MeshSlicer, fill_grid_rows
from studio import leakscan
from workshop import station

DIAG_PITCH = 0.35   # 诊断体素步长 (mm)
SEG_LAYER_H = DIAG_PITCH  # 缺段分层件层厚对齐诊断体素：每片体素层恰好落一层档
IOU_MIN = 0.90      # 短段还原复切比对下限


def fill_mesh_into_grid(grid, mesh):
    """把闭合网格填入既有体素栅格（逐层切片 + 行跨度填充）。"""
    slicer = MeshSlicer(mesh, grid.dz, z0=grid.oz, nz=grid.nz)
    for k in range(grid.nz):
        loops, _d = slicer.loops_at(k)
        if loops:
            fill_grid_rows(grid, k, loops)


def same_geometry(grid):
    """与给定栅格同几何（原点/步长/尺寸）的空栅格。"""
    return Grid(grid.nx, grid.ny, grid.nz,
                (grid.ox, grid.oy, grid.oz), (grid.dx, grid.dy, grid.dz))


def _voxel_center(grid, idx):
    k, rem = divmod(idx, grid.nx * grid.ny)
    j, i = divmod(rem, grid.nx)
    return (grid.ox + (i + 0.5) * grid.dx,
            grid.oy + (j + 0.5) * grid.dy,
            grid.oz + (k + 0.5) * grid.dz)


# ---------------------------------------------------------------- 行整数掩码（C 速度形态学）

def _solid_rows(grid):
    """实体掩码 -> 每 (k,j) 行一个大整数（bit i = 体素 i 为实体）。"""
    nx, ny, nz = grid.nx, grid.ny, grid.nz
    f = grid.field
    rows = []
    for k in range(nz):
        for j in range(ny):
            base = nx * (j + ny * k)
            v = 0
            for i in range(nx):
                if f[base + i] < 0.0:
                    v |= 1 << i
            rows.append(v)
    return rows


def _dilate_rows(rows, ny, nz, nx_mask):
    """26 邻域膨胀 1 体素（x/y/z 三趟可分离）。"""
    out = [(v | (v << 1) | (v >> 1)) & nx_mask for v in rows]   # x 向
    cur = out
    out = []
    for k in range(nz):                                          # y 向
        for j in range(ny):
            idx = k * ny + j
            acc = cur[idx]
            if j > 0:
                acc |= cur[idx - 1]
            if j < ny - 1:
                acc |= cur[idx + 1]
            out.append(acc)
    cur = out
    out = list(cur)
    nxy = ny
    for k in range(nz):                                          # z 向
        for j in range(ny):
            idx = k * ny + j
            acc = cur[idx]
            if k > 0:
                acc |= cur[idx - nxy]
            if k < nz - 1:
                acc |= cur[idx + nxy]
            out[idx] = acc
    return out


def _iter_bits(v):
    while v:
        lsb = v & -v
        yield lsb.bit_length() - 1
        v ^= lsb


def load_approved_shell(permit, spec):
    """保管员认可的可检区域：只取许可 OBJ 中声明的壳体对象，其余不进入。"""
    objects, loose = read_obj(permit["approved_obj"])
    shell = None
    dropped = 0
    for name, mesh in objects:
        if name == spec["shell_object"]:
            shell = mesh
        else:
            dropped += 1
    if shell is None:
        raise RuntimeError("声明壳体对象 %s 不在许可模型中" % spec["shell_object"])
    return shell, dropped, loose


def diagnose(permit_path, actual_stl, out_dir, verbose=True):
    """诊断并（合法时）开具补修单。返回补修单 dict（同时写 JSON）。"""
    with open(permit_path, "r", encoding="utf-8") as fh:
        permit = json.load(fh)
    gap_id = permit["gap_id"]
    new_part = permit["new_part"]
    box = permit["modifiable_box"]
    (bx0, by0, bz0, bx1, by1, bz1) = box
    os.makedirs(out_dir, exist_ok=True)

    def log(msg):
        if verbose:
            print(msg)

    log("[诊断] 缺口 %s -> 新件号 %s" % (gap_id, new_part))

    with open(permit["spec"], "r", encoding="utf-8") as fh:
        spec = json.load(fh)
    itf = spec["interfaces"]
    shell, dropped, loose = load_approved_shell(permit, spec)
    log("  可检区域：声明壳体 %d 面；私有对象 %d 个、未引用顶点 %d 个不进入诊断"
        % (len(shell.tris), dropped, loose))

    # ---- 真实轮廓：实测在役旧件
    actual = read_stl(actual_stl)
    lo, hi = shell.bounds()
    g_app = Grid.for_bounds(lo, hi, DIAG_PITCH, pad=1.5)
    fill_mesh_into_grid(g_app, shell)
    g_act = same_geometry(g_app)
    fill_mesh_into_grid(g_act, actual)

    # ---- 缺口核 = 获准 ∧ ¬膨胀(实测)（抗 ±1 体素表皮噪声）
    nx, ny, nz = g_app.nx, g_app.ny, g_app.nz
    nx_mask = (1 << nx) - 1
    app_rows = _solid_rows(g_app)
    act_rows = _solid_rows(g_act)
    dil_rows = _dilate_rows(act_rows, ny, nz, nx_mask)
    core_rows = [(a & ~d) & nx_mask for a, d in zip(app_rows, dil_rows)]

    eps = 1e-6
    n_core = n_out = 0
    gmin = [float("inf")] * 3
    gmax = [float("-inf")] * 3
    for k in range(nz):
        cz = g_app.oz + (k + 0.5) * g_app.dz
        for j in range(ny):
            v = core_rows[k * ny + j]
            if not v:
                continue
            cy = g_app.oy + (j + 0.5) * g_app.dy
            for i in _iter_bits(v):
                cx = g_app.ox + (i + 0.5) * g_app.dx
                n_core += 1
                for a, c in enumerate((cx, cy, cz)):
                    gmin[a] = min(gmin[a], c)
                    gmax[a] = max(gmax[a], c)
                if not (bx0 - eps <= cx <= bx1 + eps
                        and by0 - eps <= cy <= by1 + eps
                        and bz0 - eps <= cz <= bz1 + eps):
                    n_out += 1
    log("  局部缺口核：%d 体素（获准 ∧ ¬膨胀实测；越界 %d）" % (n_core, n_out))

    order = {
        "order_id": "ORD-%s" % gap_id,
        "gap_id": gap_id,
        "new_part": new_part,
        "approved": {"obj": permit["approved_obj"],
                     "shell_object": spec["shell_object"],
                     "spec": permit["spec"],
                     "spec_sha256": sha256_file(permit["spec"]),
                     "private_objects_dropped": dropped,
                     "loose_vertices_dropped": loose},
        "actual": {"stl": actual_stl, "sha256": sha256_file(actual_stl)},
        "modifiable_box": box,
        "preserved_interfaces": {
            "holes": [h["id"] for h in itf.get("holes", [])],
            "grooves": [g["id"] for g in itf.get("grooves", [])],
            "mounts": [m["id"] for m in itf.get("mounts", [])],
            "service_holes": [h["id"] for h in itf.get("service_holes", [])]},
        "maintenance": permit.get("maintenance", {}),
        "base_job": permit.get("base_job"),
    }
    order_path = os.path.join(out_dir, "%s.order.json" % gap_id)

    if n_core == 0:
        order["verdict"] = "no_gap"
        order["reason"] = "可检区域内未发现缺口"
        log("  [诊断] 未发现缺口，不开单")
    elif n_out > 0:
        # 缺口伸出可改区：不得做，不开单（恢复原补修单由服务层处理）
        order["verdict"] = "refuse"
        order["reason"] = "缺口伸出可改区"
        order["gap"] = {"core_voxels": n_core, "outside_voxels": n_out,
                        "bbox_mm": [round(v, 3) for v in gmin + gmax]}
        log("  [拒单] 缺口伸出可改区：%d/%d 体素越界（缺口核范围 %s，可改区 %s）"
            % (n_out, n_core, order["gap"]["bbox_mm"], box))
    else:
        # ---- 短段 = (获准 ∧ ¬实测) ∩ 可改区 ∩ 膨胀(缺口核,1)：
        # 贴住实测面，且不含与核隔着实测材料的孤立噪声细条
        dil_core = _dilate_rows(core_rows, ny, nz, nx_mask)
        g_seg = same_geometry(g_app)
        f_app, f_act, f_seg = g_app.field, g_act.field, g_seg.field
        i0, i1 = g_seg._irange(bx0, bx1, g_seg.ox, g_seg.dx)
        j0, j1 = g_seg._irange(by0, by1, g_seg.oy, g_seg.dy)
        k0, k1 = g_seg._irange(bz0, bz1, g_seg.oz, g_seg.dz)
        i0, i1 = max(0, i0), min(nx - 1, i1)
        j0, j1 = max(0, j0), min(ny - 1, j1)
        k0, k1 = max(0, k0), min(nz - 1, k1)
        n_seg = 0
        for k in range(k0, k1 + 1):
            for j in range(j0, j1 + 1):
                keep = dil_core[k * ny + j]
                if not keep:
                    continue
                base = nx * (j + ny * k)
                for i in _iter_bits(keep):
                    if i < i0 or i > i1:
                        continue
                    idx = base + i
                    if f_app[idx] < 0.0 and f_act[idx] > 0.0:
                        f_seg[idx] = -1.0
                        n_seg += 1
        order["gap"] = {"core_voxels": n_core, "segment_voxels": n_seg,
                        "outside_voxels": 0,
                        "bbox_mm": [round(v, 3) for v in gmin + gmax]}

        # ---- 缺段成品：短段 STL + 带采样起点 z0 的分层件（可核短段）
        seg_mesh, style = mesh_from_grid(g_seg)
        comps = component_count(seg_mesh)
        seg_stl = os.path.join(out_dir, "%s.segment.stl" % gap_id)
        write_stl_binary(seg_mesh, seg_stl)
        (_x0, _y0, sz0), (_x1, _y1, sz1) = seg_mesh.bounds()
        # 采样起点对齐诊断层网格的非零起高：层档每层恰好落一片体素层，
        # 短段真实层段（含亚体素薄翼）自 z0 起可忠实往返
        z0 = g_app.oz + math.floor((sz0 - g_app.oz) / g_app.dz - 0.5) * g_app.dz
        slicer = MeshSlicer(seg_mesh, SEG_LAYER_H, z0=z0)
        pack_path = os.path.join(out_dir, "%s.segment.layers.json" % gap_id)
        pack = station.write_layerpack(pack_path, new_part + ".seg", seg_stl,
                                       sha256_file(seg_stl), "I",
                                       SEG_LAYER_H, slicer)
        restored, _style = station.restore_layerpack(pack)
        rclosed, _rb = edge_report(restored)
        iou = station.restore_iou(pack, restored)
        scan = leakscan.scan(seg_stl)
        order["segment"] = {
            "stl": seg_stl, "sha256": sha256_file(seg_stl),
            "style": style, "components": comps,
            "bbox_mm": [round(v, 3) for v in
                        ((_x0, _y0, sz0) + (_x1, _y1, sz1))],
            "layerpack": pack_path, "pack_sha256": sha256_file(pack_path),
            "z0": pack["z0"], "layer_mm": SEG_LAYER_H,
            "layers": len(pack["layers"]),
            "restore": {"closed": rclosed, "min_iou": round(iou, 4)}}
        order["leak_scan"] = {"clean": scan["clean"], "leaks": scan["leaks"]}
        ok = (rclosed and iou >= IOU_MIN and scan["clean"] and comps == 1
              and n_seg > 0)
        order["verdict"] = "ok" if ok else "refuse"
        if not ok:
            order["reason"] = "短段不可核或泄漏扫描未过"
        log("  补段 %d 体素 -> 短段 %d 面，z0=%.2f 起 %d 层；"
            "还原闭合=%s IoU=%.3f；泄漏扫描=%s"
            % (n_seg, len(seg_mesh.tris), pack["z0"], len(pack["layers"]),
               rclosed, iou, "干净" if scan["clean"] else scan["leaks"]))
        log("  [开单] 补修单 %s（保留公共榫段：%s）"
            % (order["order_id"],
               ",".join(order["preserved_interfaces"]["holes"]
                        + order["preserved_interfaces"]["grooves"]
                        + order["preserved_interfaces"]["mounts"]) or "无"))

    with open(order_path, "w", encoding="utf-8") as fh:
        json.dump(order, fh, ensure_ascii=False, indent=2, sort_keys=True)
    order["order_path"] = order_path
    return order


if __name__ == "__main__":
    import sys
    diagnose(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3
             else "out/repair")

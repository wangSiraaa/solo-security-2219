"""演练场景生成器：造在役受损旧件、保管员许可与场次会话文件。

同一服务换缺口编号与可维护时段即可重开一场（成品 Git 工作树重跑用）：
  python3 -m workshop.scenario --gap-id GAP-2 --new-part aid1s --seam 3 \
      --session SES-2
"""
from __future__ import annotations

import argparse
import json
import os

from geom.grid import Grid, mesh_from_grid
from geom.mesh import read_obj, write_stl_binary
from workshop import diagnose

DRILL_PITCH = 0.35          # 在役件造形体素步长 (mm)
# 默认损伤：旧教具框顶角缺掉一截（避开全部公共榫段）
DAMAGE_BOX = (50.0, 28.0, 18.0, 60.0, 40.0, 30.0)
# 保管员准许改动的体素（比缺口略大一圈）
PERMIT_BOX = (49.0, 27.0, 17.0, 61.0, 41.0, 31.0)


def build_damaged_actual(out_root, base_part, damage_box, out_stl):
    """从获准壳体造在役受损旧件：壳体体素化后挖去损伤盒，提取网格。"""
    model_dir = os.path.join(out_root, "models", base_part)
    obj_path = os.path.join(model_dir, "full_model.obj")
    with open(os.path.join(model_dir, "public_spec.json"),
              "r", encoding="utf-8") as fh:
        spec = json.load(fh)
    objects, _loose = read_obj(obj_path)
    shell = next(m for n, m in objects if n == spec["shell_object"])
    lo, hi = shell.bounds()
    grid = Grid.for_bounds(lo, hi, DRILL_PITCH, pad=1.0)
    diagnose.fill_mesh_into_grid(grid, shell)
    grid.fill_box(damage_box, solid=False)
    mesh, style = mesh_from_grid(grid)
    os.makedirs(os.path.dirname(out_stl), exist_ok=True)
    write_stl_binary(mesh, out_stl)
    return {"stl": out_stl, "style": style, "triangles": len(mesh.tris)}


def build_drill(out_root="out", gap_id="GAP-1", new_part="aid1r",
                seam_beats=(4,), deadline_beat=5, session_id="SES-1",
                damage_box=DAMAGE_BOX, permit_box=PERMIT_BOX,
                base_part="aid1", verbose=True):
    """生成一场补修的全部输入：在役受损件、保管员许可、场次会话。"""
    model_dir = os.path.join(out_root, "models", base_part)
    if not os.path.exists(os.path.join(model_dir, "full_model.obj")):
        from studio import modeler
        modeler.build_all(out_root)
    rep_dir = os.path.join(out_root, "repair")
    os.makedirs(rep_dir, exist_ok=True)

    actual = build_damaged_actual(out_root, base_part, damage_box,
                                  os.path.join(rep_dir,
                                               "%s.actual.stl" % gap_id))
    if verbose:
        print("[场景] 在役受损件 %s（%d 面）：缺掉盒 %s"
              % (actual["stl"], actual["triangles"], damage_box))

    permit = {
        "permit_id": "PERMIT-%s" % gap_id,
        "issuer": "保管员",
        "base_part": base_part,
        "gap_id": gap_id,
        "new_part": new_part,
        "approved_obj": os.path.join(model_dir, "full_model.obj"),
        "spec": os.path.join(model_dir, "public_spec.json"),
        "modifiable_box": list(permit_box),
        "maintenance": {"seam_open_beats": list(seam_beats),
                        "deadline_beat": deadline_beat},
        "base_job": os.path.join(out_root, "jobs", "%s.job.json" % base_part),
    }
    permit_path = os.path.join(rep_dir, "%s.permit.json" % gap_id)
    with open(permit_path, "w", encoding="utf-8") as fh:
        json.dump(permit, fh, ensure_ascii=False, indent=2, sort_keys=True)

    session = {
        "session": session_id,
        "beats": deadline_beat,
        "resources": {"fixture": 1, "small_table": 1},
        "frame": {
            "id": "甲", "locked_on": "long_table",
            "note": "原框整天锁在长台上；到第 %d 拍末已售课堂必须开始"
                    % deadline_beat,
            "seam_beats": list(seam_beats),
            "deadline_beat": deadline_beat,
            "routes": {
                "R1_in_situ": [{"resource": "fixture", "beat": max(seam_beats),
                                "exclusive": True}],
                "R2_inlay": [{"resource": "small_table", "beat": 2}],
            },
        },
        "bookings": [
            {"id": "乙", "kind": "相邻演示架已准局部维修",
             "needs": [{"resource": "fixture", "beat": max(seam_beats)}],
             "on_miss": "next_shift"},
            {"id": "丙", "kind": "已准独立替换短段",
             "needs": [{"resource": "small_table", "beat": 2}],
             "on_miss": "next_shift"},
        ],
        "pipeline": {"permit": permit_path, "actual_stl": actual["stl"],
                     "out_dir": rep_dir, "new_part": new_part},
    }
    session_path = os.path.join(rep_dir, "%s.session.json" % session_id)
    with open(session_path, "w", encoding="utf-8") as fh:
        json.dump(session, fh, ensure_ascii=False, indent=2, sort_keys=True)
    if verbose:
        print("[场景] 许可 %s；会话 %s（接缝拍 %s）"
              % (permit_path, session_path, list(seam_beats)))
    return session_path


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="生成补修演练场景")
    ap.add_argument("--out", default="out")
    ap.add_argument("--gap-id", default="GAP-1")
    ap.add_argument("--new-part", default="aid1r")
    ap.add_argument("--seam", type=int, nargs="+", default=[4])
    ap.add_argument("--deadline", type=int, default=5)
    ap.add_argument("--session", default="SES-1")
    args = ap.parse_args()
    path = build_drill(out_root=args.out, gap_id=args.gap_id,
                       new_part=args.new_part, seam_beats=tuple(args.seam),
                       deadline_beat=args.deadline, session_id=args.session)
    print(path)

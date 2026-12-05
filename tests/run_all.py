#!/usr/bin/env python3
"""端到端场景测试：外发重建 + 独立验件 全流程。

场景覆盖：
  S1 完整模型四类藏匿渠道全部检出（内部薄壳/反向面/组件名/未引用顶点）
  S2 外发件审计全过且泄漏扫描干净
  S3 公开外形一致、私有夹具不同的两份输入 -> 外发材料逐字节相同
  S4 内部通道改为获准对外服务孔 -> 外发件与切片轮廓随之改变
  S5 教具1：能印能装（SHIP）；超差变体被检具拒收（不采信声明公差）
  S6 教具2：薄壁让一个安装方向失效；还原件仅转动摆放方向，另一座照常交付
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

from geom.mesh import ray_intersections, read_stl, sha256_file
from geom.slicer import MeshSlicer
from studio import leakscan, modeler, rebuilder
from workshop import station

OUT = "out"
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond), detail))
    mark = "PASS" if cond else "FAIL"
    print("  [%s] %s %s" % (mark, name, ("-- " + detail) if detail else ""))


def main():
    # ---------------------------------------------------------- S1 建模 + 输入泄漏扫描
    print("=" * 70)
    print("S1 设计室建模；扫描完整模型（应检出全部四类藏匿渠道）")
    print("=" * 70)
    modeler.build_all(OUT)

    scan_in = leakscan.scan(os.path.join(OUT, "models", "aid1", "full_model.obj"))
    print(leakscan.report_str(scan_in))
    check("S1 输入含内部薄壳", scan_in["internal_shells"])
    check("S1 输入含同坐标反向面", scan_in["coincident_reversed_pairs"] > 0)
    check("S1 输入含组件名字", len(scan_in["object_names"]) > 1)
    check("S1 输入含未引用顶点", scan_in["unreferenced_vertices"] > 0)

    # ---------------------------------------------------------- S2 外发重建
    print("=" * 70)
    print("S2 离线外发重建（仅依据获准外壳与接口）")
    print("=" * 70)
    audits = rebuilder.rebuild_all(os.path.join(OUT, "models"),
                                   os.path.join(OUT, "outbound"))
    for part, au in sorted(audits.items()):
        check("S2 外发件审计通过: %s" % part, au["ok"])
        check("S2 外发件泄漏扫描干净: %s" % part, au["leak_scan"]["clean"])

    # ---------------------------------------------------------- S3 外发材料比对
    print("=" * 70)
    print("S3 公开一致/私有不同 -> 外发材料逐字节相同")
    print("=" * 70)
    sha_a = sha256_file(os.path.join(OUT, "outbound", "aid1.stl"))
    sha_b = sha256_file(os.path.join(OUT, "outbound", "aid1b.stl"))
    sha_c = sha256_file(os.path.join(OUT, "outbound", "aid1c.stl"))
    spec_a = json.load(open(os.path.join(OUT, "models", "aid1", "public_spec.json")))
    spec_b = json.load(open(os.path.join(OUT, "models", "aid1b", "public_spec.json")))
    spec_a.pop("part")
    spec_b.pop("part")
    check("S3 两输入公开规格一致", spec_a == spec_b)
    check("S3 外发 STL 逐字节相同", sha_a == sha_b, "sha256=%s..." % sha_a[:16])
    check("S3 服务孔变体外发件不同", sha_a != sha_c)

    # ---------------------------------------------------------- S4 服务孔改变切片所见
    print("=" * 70)
    print("S4 内部通道改为获准对外服务孔 -> 切片所见应变")
    print("=" * 70)
    mesh_a = read_stl(os.path.join(OUT, "outbound", "aid1.stl"))
    mesh_c = read_stl(os.path.join(OUT, "outbound", "aid1c.stl"))
    # 射线沿服务孔轴线：A 应被实体截停（2 次交点），C 应贯通（0 次）
    hits_a = ray_intersections(mesh_a, (-5.0, 36.0, 15.0), (1, 0, 0), t_max=100)
    hits_c = ray_intersections(mesh_c, (-5.0, 36.0, 15.0), (1, 0, 0), t_max=100)
    check("S4 基准件通道被填实", len(hits_a) == 2, "交点 %d 个" % len(hits_a))
    check("S4 服务孔变体贯通", len(hits_c) == 0, "交点 %d 个" % len(hits_c))
    # z=15 层轮廓面积对比
    sa = MeshSlicer(mesh_a, 0.4, z0=0.0)
    sc = MeshSlicer(mesh_c, 0.4, z0=0.0)
    k = int(15.0 / 0.4 - 0.5)
    area_a = sum(abs(a) for _p, a in sa.loops_at(k)[0])
    area_c = sum(abs(a) for _p, a in sc.loops_at(k)[0])
    check("S4 z=15 层轮廓面积显著变化", abs(area_a - area_c) > 150.0,
          "Δ=%.1fmm²" % abs(area_a - area_c))

    # ---------------------------------------------------------- S5 教具1 验件
    print("=" * 70)
    print("S5 工坊验件：教具1 应放行；卡销孔超差变体应拒收")
    print("=" * 70)
    rep1 = station.run_job(os.path.join(OUT, "jobs", "aid1.job.json"))
    check("S5 教具1 放行", rep1["decision"] == "SHIP",
          "；".join(rep1["reasons"]))
    rep1e = station.run_job(os.path.join(OUT, "jobs", "aid1e.job.json"))
    check("S5 超差变体拒收", rep1e["decision"] == "REJECT")
    snap_bad = [p for p in rep1e.get("pins", []) if p["type"] == "snap"]
    check("S5 拒收原因为插销实测干涉",
          bool(snap_bad) and not snap_bad[0]["ok"]
          and snap_bad[0]["insert_max_violation"] > 0)

    # ---------------------------------------------------------- S6 教具2 定向失效
    print("=" * 70)
    print("S6 教具2：薄壁使一个安装方向失效；还原件转向后另一座照常交付")
    print("=" * 70)
    rep2m1 = station.run_job(os.path.join(OUT, "jobs", "aid2_m1.job.json"))
    check("S6 M1 方向因薄壁拒收", rep2m1["decision"] == "REJECT"
          and not rep2m1["wall"]["ok"],
          "薄壁层数 %d" % rep2m1["wall"]["n_flagged"])
    check("S6 M1 分层件仍可复原", rep2m1["restore"]["closed"]
          and rep2m1["restore"]["min_iou"] >= 0.9)
    rep2m2 = station.run_job(os.path.join(OUT, "jobs", "aid2_m2.job.json"))
    check("S6 还原件转向 M2 后放行", rep2m2["decision"] == "SHIP",
          "；".join(rep2m2["reasons"]))

    # ---------------------------------------------------------- S7 层档非零起高
    print("=" * 70)
    print("S7 层档修订：小块与采样起点同抬 5mm——标高保持、成品可还原；旧零点文件照常验")
    print("=" * 70)
    from geom.mesh import edge_report, write_stl_binary
    from studio.modeler import box_mesh
    os.makedirs(os.path.join(OUT, "repair"), exist_ok=True)
    # 小块 12x9x7mm，材料自 z=5 起（抬 5mm），采样起点 z0 同抬 5mm
    block = box_mesh(3.0, 4.0, 5.0, 15.0, 13.0, 12.0)
    blk_stl = os.path.join(OUT, "repair", "s7_block.stl")
    write_stl_binary(block, blk_stl)
    sl = MeshSlicer(block, 0.4, z0=5.0)
    pack = station.write_layerpack(
        os.path.join(OUT, "repair", "s7_block.layers.json"),
        "s7block", blk_stl, sha256_file(blk_stl), "I", 0.4, sl)
    zs = [la["z"] for la in pack["layers"]]
    exp = [round(5.0 + (k + 0.5) * 0.4, 4) for k in range(sl.nz)]
    check("S7 分层件记录采样起点 z0", pack.get("z0") == 5.0)
    check("S7 各层标高 = z0+(k+0.5)h", zs == exp,
          "首层 %.2f 末层 %.2f" % (zs[0], zs[-1]))
    rst, _style = station.restore_layerpack(pack)
    rclosed, _ = edge_report(rst)
    (_x0, _y0, rz0), (_x1, _y1, rz1) = rst.bounds()
    check("S7 还原件闭合", rclosed)
    check("S7 非零起高材料保留真实层段（z 5..12，未回零）",
          abs(rz0 - 5.0) <= 0.5 and abs(rz1 - 12.0) <= 0.5,
          "z范围 %.2f..%.2f" % (rz0, rz1))
    iou = station.restore_iou(pack, rst)
    check("S7 非零起高可重新取样（复切 IoU）", iou >= 0.9, "IoU=%.3f" % iou)
    # 旧零点文件：无 "z0" 键的分层件照常还原验证（向后兼容）
    pack0 = station.write_layerpack(
        os.path.join(OUT, "repair", "s7_zero.layers.json"),
        "s7zero", blk_stl, sha256_file(blk_stl), "I", 0.4,
        MeshSlicer(box_mesh(3.0, 4.0, 0.0, 15.0, 13.0, 7.0), 0.4, z0=0.0))
    pack0.pop("z0")  # 旧格式没有该键
    rst0, _ = station.restore_layerpack(pack0)
    c0, _ = edge_report(rst0)
    iou0 = station.restore_iou(pack0, rst0)
    check("S7 旧零点文件照常还原验证", c0 and iou0 >= 0.9, "IoU=%.3f" % iou0)

    # ---------------------------------------------------------- S8 补修单与实装
    print("=" * 70)
    print("S8 诊断开单 -> 实装 -> 量测：旧框缺掉那一截这样补（新件号重开）")
    print("=" * 70)
    from workshop import scenario, service
    ses1 = scenario.build_drill(OUT, gap_id="GAP-1", new_part="aid1r",
                                seam_beats=(4,), session_id="SES-1")
    res1 = service.run_session_file(ses1)
    order = json.load(open(os.path.join(OUT, "repair", "GAP-1.order.json")))
    check("S8 诊断开单（缺口在可改区内）", order["verdict"] == "ok")
    check("S8 补修单不带出原教具内部", order["leak_scan"]["clean"]
          and order["approved"]["private_objects_dropped"] > 0)
    seg = order["segment"]
    check("S8 短段可核（分层件还原复切）", seg["restore"]["closed"]
          and seg["restore"]["min_iou"] >= 0.9,
          "IoU=%.3f" % seg["restore"]["min_iou"])
    zb = seg["bbox_mm"][2]
    check("S8 短段为合法非零起高材料",
          seg["z0"] > 0 and seg["z0"] <= zb < seg["z0"] + seg["layer_mm"] + 0.01,
          "z0=%.2f 段底=%.2f" % (seg["z0"], zb))
    ver = res1["repair"]["verify"]
    check("S8 接缝：闭合单连通无夹空", ver["seam"]["ok"])
    check("S8 接缝带轮廓吻合", ver["seam_band"]["ok"],
          "minIoU=%.3f" % ver["seam_band"]["min_iou"])
    check("S8 限位器：保留榫段插销合格", ver["limiters_ok"])
    check("S8 新件号放行（旧教具继续演示的权利）", ver["demo_right_ok"])
    rep1_again = station.run_job(os.path.join(OUT, "jobs", "aid1.job.json"),
                                 verbose=False)
    check("S8 原教具基准任务仍放行", rep1_again["decision"] == "SHIP")

    # ---------------------------------------------------------- S9 场次补修服务
    print("=" * 70)
    print("S9 场次服务：甲乙丙同台；两种合法后果；工程师保基准、处停工")
    print("=" * 70)
    ses = json.load(open(ses1))
    res = service.run_session(ses, execute=False, verbose=False)
    check("S9 两种交付后果都合法", res["plans"]["R1_in_situ"]["legal"]
          and res["plans"]["R2_inlay"]["legal"])
    check("S9 R1 独占定位夹则乙让位", res["plans"]["R1_in_situ"]["bumps"] == ["乙"])
    check("S9 R2 占用小台则丙让位", res["plans"]["R2_inlay"]["bumps"] == ["丙"])
    check("S9 工程师选 R2（保原框基准+停工可续）", res["chosen"] == "R2_inlay")
    check("S9 乙的演示架本班办成", res["bookings_outcome"]["乙"] == "runs")
    check("S9 丙的短段次班再约", res["bookings_outcome"]["丙"] == "next_shift")
    check("S9 旧借用/接缝/限位器续用", res["continuity"]["旧借用"]["乙"] == "续用"
          and "第4拍" in res["continuity"]["接缝"]
          and "乙" in res["continuity"]["限位器"])
    # 中途停工：教师撤掉接缝可开时间，已核范围照旧但安排须变
    res_w = service.run_session(ses, events={"seam_withdrawn": [4]},
                                execute=False, verbose=False)
    check("S9 停工后已核范围照旧", res_w["status"] == "deferred"
          and res_w["order_unchanged"])
    check("S9 安排须变且预制嵌片保留", res_w["schedule_changed"]
          and res_w["inlay_preserved"])
    check("S9 原框基准未动", res_w["frame_datum"] == "untouched")
    # 拒单：缺口伸出可改区，旧借用和台位不变也不得做
    ses_x = scenario.build_drill(OUT, gap_id="GAP-1X", new_part="aid1x",
                                 seam_beats=(4,), session_id="SES-1X",
                                 damage_box=(46.0, 28.0, 18.0, 60.0, 40.0, 30.0),
                                 verbose=False)
    res_x = service.run_session_file(ses_x, verbose=False)
    check("S9 缺口伸出可改区则拒单", res_x["status"] == "refused"
          and res_x["diagnosis"]["reason"] == "缺口伸出可改区")
    check("S9 拒单恢复原补修单，旧借用和台位不变",
          res_x["order_restored"]
          and all(v == "unchanged" for v in res_x["bookings_outcome"].values()))
    check("S9 拒单不出新件",
          not os.path.exists(os.path.join(OUT, "repair", "aid1x.stl")))
    # 可重放：同一会话重跑，操作序列一致
    ops_a = service.run_session(ses, execute=False, verbose=False)["ops"]
    ops_b = service.run_session(ses, execute=False, verbose=False)["ops"]
    check("S9 操作可重放", ops_a == ops_b)

    # ---------------------------------------------------------- 汇总
    print("=" * 70)
    n_pass = sum(1 for _n, ok, _d in RESULTS if ok)
    print("汇总：%d/%d 项通过" % (n_pass, len(RESULTS)))
    for name, ok, detail in RESULTS:
        if not ok:
            print("  未过：%s %s" % (name, detail))
    print("=" * 70)
    return 0 if n_pass == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())

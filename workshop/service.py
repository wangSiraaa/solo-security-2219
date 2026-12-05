"""场次补修服务：按场次受理补修单与旧借用，管原框在役状态、师生借用时间、
许可打开的接缝与可用打印台。

资源：定位夹 x1、小台 x1（手持检规既有，不占资源；长台被甲全天占用，不参与
分配）。甲（在役原框，先保课堂可开）两条路线都合法：
  R1 现场成形 —— 接缝拍独占定位夹整拍（乙的已准预约让位次班）
  R2 嵌片复装 —— 第 2 拍占小台预制嵌片（丙的已准预约让位次班）；
                接缝开启时手持检规核验，不占定位夹（乙照常）
两种交付后果都允许时，工程师按"保住原框基准 + 中途停工可续"定路线：
  R2 不上定位夹、原框基准不动；嵌片第 2 拍即成，接缝窗口若被撤，
  只重约接缝、预制件保留——停工不毁件。

事件：
  diagnosis=refuse   缺口伸出可改区：恢复原补修单，旧借用和台位不变，不得做
  seam_withdrawn=[]  教师撤掉接缝可开时间：已核范围照旧，安排须变

同一服务重跑层档（诊断开单）、实装、量测：session["pipeline"] 给出许可与
在役件，execute=True 时随场次执行；ops 为可重放操作序列。
"""
from __future__ import annotations

import json
import os

from workshop import diagnose, repair

ENGINEER_REASONS = ["R2 不上定位夹，原框基准不动",
                    "嵌片第 2 拍预制，接缝窗口若失守只重约接缝（停工不毁件）"]


def _route_check(session, route_needs, seam_beats):
    """一条路线的合法性：接缝有窗、末拍不晚于课堂截止；返回(合法, 让位预约)。"""
    frame = session["frame"]
    bumped = []
    for need in route_needs:
        for b in session["bookings"]:
            for bn in b["needs"]:
                if bn["resource"] == need["resource"] and bn["beat"] == need["beat"]:
                    bumped.append(b["id"])
    done_beat = max([n["beat"] for n in route_needs] + list(seam_beats or [0]))
    legal = bool(seam_beats) and done_beat <= frame["deadline_beat"]
    return legal, sorted(set(bumped)), done_beat


def run_session(session, events=None, execute=True, verbose=True):
    """受理一个场次。events: {"diagnosis": "refuse"} / {"seam_withdrawn": [4]}。"""
    events = events or {}
    frame = session["frame"]
    out_dir = session.get("pipeline", {}).get("out_dir", "out/repair")
    os.makedirs(out_dir, exist_ok=True)
    ops = []

    def log(msg):
        if verbose:
            print(msg)

    def op(beat, kind, **kw):
        ops.append(dict({"seq": len(ops) + 1, "beat": beat, "op": kind}, **kw))
        log("  [拍%s] %s %s" % (beat if beat is not None else "-",
                              kind, kw.get("note", "")))

    result = {"session": session["session"], "events": events,
              "status": "planned", "ops": ops}

    # ---- 0) 诊断（层档）：有 pipeline 即真实诊断；否则按事件强制
    order = None
    refused = events.get("diagnosis") == "refuse"
    if execute and session.get("pipeline"):
        pipe = session["pipeline"]
        order = diagnose.diagnose(pipe["permit"], pipe["actual_stl"], out_dir)
        refused = order["verdict"] != "ok"
        result["diagnosis"] = {"verdict": order["verdict"],
                               "order": order.get("order_path"),
                               "reason": order.get("reason")}
    if refused:
        # 缺口伸出可改区：恢复原补修单，旧借用和台位不变，不得做
        reason = (order or {}).get("reason") or "诊断未过"
        op(None, "diagnose_refuse", note=reason)
        op(None, "restore_original_order", note="恢复原补修单；不开新单")
        for b in session["bookings"]:
            op(b["needs"][0]["beat"], "booking_kept", job=b["id"],
               resource=b["needs"][0]["resource"], note="旧借用和台位不变")
        result["status"] = "refused"
        result["order_restored"] = True
        result["bookings_outcome"] = {b["id"]: "unchanged"
                                      for b in session["bookings"]}
        _finish(result, out_dir)
        return result

    # ---- 1) 合法方案枚举（两种交付后果都算出）
    withdrawn = set(events.get("seam_withdrawn", []))
    seam_beats = [b for b in frame["seam_beats"] if b not in withdrawn]
    plans = {}
    for route, needs in frame["routes"].items():
        legal, bumped, done_beat = _route_check(session, needs, seam_beats)
        plans[route] = {"legal": legal, "bumps": bumped, "done_beat": done_beat}
    result["plans"] = plans
    log("[场次] %s：合法方案 %s"
        % (session["session"],
           {r: ("合法" if p["legal"] else "非法") for r, p in plans.items()}))

    # ---- 2) 工程师定路线：两种合法后果都允许时，保住原框基准 + 停工可续
    legal_routes = [r for r, p in plans.items() if p["legal"]]
    chosen = None
    if "R2_inlay" in legal_routes:
        chosen = "R2_inlay"
        result["choice_reasons"] = list(ENGINEER_REASONS)
    elif legal_routes:
        chosen = legal_routes[0]
        result["choice_reasons"] = ["R2 不可用，退选 %s" % chosen]
    result["chosen"] = chosen

    bookings_outcome = {b["id"]: "runs" for b in session["bookings"]}

    if chosen is None:
        # ---- 中途停工：接缝可开时间被撤，本班无合法路线
        op(None, "seam_withdrawn", note="教师撤掉接缝可开时间")
        made = [n for n in frame["routes"].get("R2_inlay", [])
                if n["resource"] == "small_table"]
        for n in made:
            op(n["beat"], "fabricate_inlay", job=frame["id"],
               resource="small_table", note="嵌片已预制（停工不毁件）")
            bookings_outcome.update(_bump(session, n))
        op(None, "hold_inlay", note="预制嵌片保留，待次班接缝窗")
        op(None, "defer_seam", job=frame["id"],
           note="已核范围照旧，安排须变：接缝与复装转次班")
        for b in session["bookings"]:
            if bookings_outcome[b["id"]] == "runs":
                op(b["needs"][0]["beat"], "booking_runs", job=b["id"],
                   resource=b["needs"][0]["resource"])
        result["status"] = "deferred"
        result["order_unchanged"] = True     # 已核范围照旧
        result["schedule_changed"] = True    # 安排须变
        result["inlay_preserved"] = True     # 停工处理：预制件保留
        result["frame_datum"] = "untouched"  # 原框基准未动
    else:
        # ---- 3) 执行选中路线
        needs = {n["beat"]: n for n in frame["routes"][chosen]}
        for beat in sorted(needs):
            n = needs[beat]
            if n["resource"] == "small_table":
                op(beat, "fabricate_inlay", job=frame["id"],
                   resource="small_table", note="小台预制嵌片")
            else:
                op(beat, "fixture_forming", job=frame["id"],
                   resource="fixture", note="独占定位夹整拍")
            bookings_outcome.update(_bump(session, n))
        seam_beat = max(seam_beats)
        op(seam_beat, "open_seam", job=frame["id"], note="接缝开启一次")
        if chosen == "R2_inlay":
            op(seam_beat, "install_inlay", job=frame["id"],
               note="原处复装嵌片，手持检规核验（不占定位夹）")
        for b in session["bookings"]:
            if bookings_outcome[b["id"]] == "runs":
                op(b["needs"][0]["beat"], "booking_runs", job=b["id"],
                   resource=b["needs"][0]["resource"], note="旧借用续用")
            else:
                op(None, "booking_deferred", job=b["id"], note="让位，次班再约")
        op(frame["deadline_beat"], "class_starts", note="已售课堂按时开始")
        result["status"] = "done"
        result["frame_datum"] = "untouched" if chosen == "R2_inlay" \
            else "clamped_for_forming"

    result["bookings_outcome"] = bookings_outcome
    result["continuity"] = {
        "旧借用": {bid: ("续用" if st == "runs" else "次班再约")
                 for bid, st in bookings_outcome.items()},
        "接缝": ("第%d拍开启一次" % max(seam_beats)) if seam_beats
               else "本班窗口被撤，转次班",
        "限位器": "定位夹按原约供乙使用" if bookings_outcome.get("乙") == "runs"
                else "定位夹被甲独占，乙次班",
        "原框基准": "未动" if result.get("frame_datum") == "untouched"
                  else "现场装夹",
    }

    # ---- 4) 实装与量测（同一服务重跑层档后的落地段）
    if execute and session.get("pipeline") and result["status"] == "done":
        order_path = (order or {}).get("order_path") or session[
            "pipeline"].get("order")
        applied = repair.apply_order(order_path, out_dir)
        op(None, "apply_segment", note="实装：缺段并入在役件（%d 体素）"
           % applied["voxels_added"])
        verify = repair.verify_order(order_path, applied["stl"])
        op(None, "verify", note="量测：接缝/限位器/演示权利 -> %s"
           % ("通过" if verify["ok"] else "未过"))
        result["repair"] = {"apply": applied, "verify": verify}
        if not verify["ok"]:
            result["status"] = "failed_verify"

    _finish(result, out_dir)
    return result


def _bump(session, need):
    """被查用资源撞单的旧借用 -> 次班。"""
    out = {}
    for b in session["bookings"]:
        for bn in b["needs"]:
            if bn["resource"] == need["resource"] and bn["beat"] == need["beat"]:
                out[b["id"]] = "next_shift"
    return out


def _finish(result, out_dir):
    base = os.path.join(out_dir, "%s" % result["session"])
    with open(base + ".ops.json", "w", encoding="utf-8") as fh:
        json.dump(result["ops"], fh, ensure_ascii=False, indent=2)
    slim = {k: v for k, v in result.items() if k != "ops"}
    with open(base + ".result.json", "w", encoding="utf-8") as fh:
        json.dump(slim, fh, ensure_ascii=False, indent=2, sort_keys=True)


def run_session_file(session_path, events=None, execute=True, verbose=True):
    with open(session_path, "r", encoding="utf-8") as fh:
        session = json.load(fh)
    return run_session(session, events=events, execute=execute, verbose=verbose)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="场次补修服务")
    ap.add_argument("session")
    ap.add_argument("--no-execute", action="store_true", help="只排程，不跑几何")
    ap.add_argument("--withdraw-seam", type=int, nargs="*", default=[],
                    help="教师撤掉的接缝拍")
    args = ap.parse_args()
    ev = {"seam_withdrawn": args.withdraw_seam} if args.withdraw_seam else None
    res = run_session_file(args.session, events=ev,
                           execute=not args.no_execute)
    print("[场次] %s -> %s（操作 %d 步，已写 ops/result JSON）"
          % (res["session"], res["status"], len(res["ops"])))

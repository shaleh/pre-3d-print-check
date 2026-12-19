"""One-shot automatic review: run this first, once, on all parts.

    python review.py part1.stl part2.stl ... --bed 256 256 256 [--material PLA] [--nozzle 0.4] --out-dir <dir>

Runs, for every part: mesh validity, bed fit, sub-printable walls/features, cylinder
detection (holes/pins with ids), contact zones and overlaps between parts, the best
orientation candidates, and the solid weight. Prints a compact Markdown summary to stdout
(read this — it is all you normally need) and writes the full data to <out-dir>:
features.json (ids used by `fit_check.py measure`), review.json (everything).
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # works under python -I too

import argparse
import json
from pathlib import Path

import numpy as np

from stl_load import validity_report, write_json, to_manifold, manifold_volume
from fit_check import load_parts, find_cylinders, find_contacts
from print_check import (bed_fit, thin_walls, small_features, _candidate_downs, _evaluate,
                         WALL_LIMITS, DEFAULT_WALL, DENSITY)

TOP_ORIENTATIONS = 3


def _fmt_axis(a):
    a = np.round(np.array(a), 2)
    for name, v in (("X", (1, 0, 0)), ("Y", (0, 1, 0)), ("Z", (0, 0, 1))):
        if abs(abs(float(np.dot(a, v))) - 1) < 1e-3:
            return name
    return str(a.tolist())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", help="parts that will be printed")
    ap.add_argument("--reference", nargs="*", default=[],
                    help="parts that are NOT printed (hardware, electronics, purchased components): "
                         "used only for contacts and collisions, no printability checks")
    ap.add_argument("--bed", type=float, nargs=3, required=True, help="build volume X Y Z (confirmed with the user)")
    ap.add_argument("--material", default="PLA")
    ap.add_argument("--nozzle", type=float, default=0.4)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    err, warn = WALL_LIMITS.get(args.material.upper(), DEFAULT_WALL)
    err, warn = err * args.nozzle / 0.4, warn * args.nozzle / 0.4
    dens = DENSITY.get(args.material.upper(), 1.24)
    parts = load_parts(args.files)
    refs = load_parts(args.reference) if args.reference else {}

    full = {"settings": vars(args), "parts": {}, "reference": {}, "contacts": [], "overlaps": []}
    features = {"parts": {}, "contacts": [], "overlaps": []}
    lines = [f"# Automatic review — {args.material}, nozzle {args.nozzle}, bed {args.bed}",
             f"Wall limits: ERROR < {err:.2f} mm, WARNING < {warn:.2f} mm", ""]
    total_g = 0.0

    if refs:
        lines.append("## Reference parts (not printed — contacts/collisions only)")
        for name, mesh in refs.items():
            cyl = find_cylinders(mesh)[:6]
            for k, c in enumerate(cyl):
                c["id"] = f"{name}/C{k + 1}"
                c.pop("_faces", None)
            features["parts"][name] = {"bounds": np.round(mesh.bounds, 3).tolist(), "cylinders": cyl,
                                       "reference": True}
            full["reference"][name] = {"extents": np.round(mesh.extents, 2).tolist(), "cylinders": cyl}
            cyl_txt = ", ".join(f"{c['id'].split('/')[-1]} {c['kind']} Ø{c['diameter']} axis {_fmt_axis(c['axis'])}"
                                for c in cyl) or "-"
            lines.append(f"- {name}: size {np.round(mesh.extents, 1).tolist()} mm · main cylinders: {cyl_txt}")
        lines.append("")

    for name, mesh in parts.items():
        try:
            v = validity_report(mesh)
            bf = bed_fit(mesh, args.bed)
            tw = thin_walls(mesh, err, warn)
            sf = small_features(mesh)
            cyl = find_cylinders(mesh)
            for k, c in enumerate(cyl):
                c["id"] = f"{name}/C{k + 1}"
            cands = []
            for i, d in enumerate(_candidate_downs(mesh)):
                ev = _evaluate(mesh, cyl, d, args.bed)
                ev["candidate"] = i + 1
                cands.append(ev)
            cands.sort(key=lambda e: (e["fits_bed"] is False, e["joint_surface_support_mm2"],
                                      -e["footprint_contact_mm2"]))
            m = to_manifold(mesh)
            g = manifold_volume(m) / 1000 * dens if m is not None else None
            total_g += g or 0

            public_cyl = [{k: val for k, val in c.items() if k != "_faces"} for c in cyl]
            features["parts"][name] = {"bounds": np.round(mesh.bounds, 3).tolist(), "cylinders": public_cyl}
            full["parts"][name] = {"validity": v, "bed_fit": bf, "thin_walls": tw, "small_features": sf,
                                   "cylinders": public_cyl, "orientations": cands, "solid_g": g}

            # ---- compact summary
            ok_mesh = v["watertight"] and v["open_edges"] == 0 and v["non_manifold_edges"] == 0
            lines.append(f"## {name}")
            lines.append(f"- Size {v['extents']} mm · {v['bodies']} body · solid ≤ {g:.1f} g" if g is not None
                         else f"- Size {v['extents']} mm · {v['bodies']} body")
            mesh_line = "OK" if ok_mesh else (f"ERROR open_edges={v['open_edges']} "
                                              f"non_manifold={v['non_manifold_edges']} watertight={v['watertight']}")
            if v["degenerate_faces"]:
                mesh_line += f" · INFO {v['degenerate_faces']} zero-area faces ignored"
            if v["body_overlaps"]:
                mesh_line += f" · overlapping shells {v['body_overlaps']}"
            if v["units_warning"]:
                mesh_line += f" · UNITS? {v['units_warning']}"
            lines.append(f"- Mesh: {mesh_line}")
            if bf.get("fits"):
                b = bf["best"]
                lines.append(f"- Bed: fits (lowest height {b['height_mm']} mm, XY margin {b['xy_margin_mm']} mm"
                             + (", DIAGONAL ONLY" if b["diagonal_only"] else "") + ")")
            else:
                lines.append("- Bed: **ERROR — does not fit in any orientation**")
            real_tw = [t for t in tw if "level" in t]
            if real_tw:
                for t in real_tw[:3]:
                    lines.append(f"- Thin wall {t['level']}: median {t['median_mm']} (min {t['min_mm']}) mm, "
                                 f"{t['area_mm2']} mm² at {t['location']}"
                                 + (f" — {t['note']}" if t.get("note") else ""))
            elif tw:
                lines.append(f"- Thin walls: {tw[0]}")
            for s in sf:
                lines.append(f"- {s['level']}: {s['what']} at {s['at']}")
            if public_cyl:
                # group identical features (same kind, Ø, axis) so screw-hole patterns take one line
                groups: dict = {}
                for c in public_cyl:
                    key = (c["kind"], round(c["diameter"], 2), _fmt_axis(c["axis"]), c["arc_coverage"] > 0.9)
                    groups.setdefault(key, []).append(c)
                lines.append(f"- Cylinders ({len(public_cyl)}, grouped; ids and positions in features.json):")
                for (kind, dia, ax, full_circle), cs in groups.items():
                    c = cs[0]
                    hint = f" — hint: {', '.join(c['hardware_hint'])}" if c.get("hardware_hint") else ""
                    arc = "" if full_circle else f", arc {int(c['arc_coverage'] * 100)}%"
                    ids = ", ".join(x["id"].split("/")[-1] for x in cs[:6]) + (" …" if len(cs) > 6 else "")
                    where = f" at {c['axis_point']}" if len(cs) == 1 else ""
                    lines.append(f"  - {len(cs)}× {kind} Ø{dia} × {c['depth']}, axis {ax}{arc} [{ids}]{where}{hint}")
            lines.append("- Orientation candidates (all axis-aligned rests + best tilted ones; "
                         "'as modelled' = down [0,0,-1]):")
            axis_aligned = [e for e in cands if sum(abs(x) > 0.999 for x in e["down_vector_in_part_coords"]) == 1]
            tilted = [e for e in cands if e not in axis_aligned][:1]
            shown = sorted(axis_aligned + tilted, key=lambda e: cands.index(e))
            for e in shown:
                holes = "; ".join(f"{h['id'].split('/')[-1]} {h['prints'].split(' ')[0]}" for h in e["holes"]) or "-"
                thin_pins = [p["id"].split("/")[-1] for p in e["pins"] if p["standing_thin"]]
                lines.append(f"  - #{e['candidate']} down={e['down_vector_in_part_coords']}: h {e['height_mm']}, "
                             f"contact {e['footprint_contact_mm2']} mm², holes [{holes}], "
                             f"joint-support {e['joint_surface_support_mm2']} mm², overhang {e['total_overhang_area_mm2']} mm²"
                             + (f", standing thin pins {thin_pins}" if thin_pins else ""))
            lines.append("")
        except Exception as exc:  # one bad part must not stop the review of the others
            lines += [f"## {name}", f"- **Could not analyse this part:** {type(exc).__name__}: {exc}", ""]
            full["parts"][name] = {"error": str(exc)}

    if len(parts) + len(refs) > 1:
        contacts, overlaps = find_contacts({**parts, **refs})
        features["contacts"], features["overlaps"] = contacts, overlaps
        full["contacts"], full["overlaps"] = contacts, overlaps
        lines.append("## Between parts (grouped per pair; all zones in features.json)")
        both_ref = lambda pair: pair[0] in refs and pair[1] in refs  # noqa: E731 — hardware vs hardware
        shown_overlaps = [o for o in overlaps if not both_ref(o["parts"])]
        if shown_overlaps:
            for o in shown_overlaps:
                pair = f"{o['parts'][0]} ∩ {o['parts'][1]}: {o['overlap_mm3']} mm³, depth ≤ {o['depth_max']} mm"
                if o["kind"] == "touching":
                    lines.append(f"- {o['id']} touching {pair} · faceting at a zero gap, or a very light press fit")
                else:
                    lines.append(f"- **{o['id']} OVERLAP** {pair}")
        else:
            lines.append("- No overlapping volumes between printed parts and their neighbours.")
        pairs: dict = {}
        for x in contacts:
            if both_ref(x["parts"]):
                continue
            pairs.setdefault(tuple(x["parts"]), []).append(x)
        for (pa, pb), zs in pairs.items():
            seated = [z for z in zs if abs(z["gap_median"]) <= 0.02]
            inter = [z for z in zs if z["gap_median"] < -0.02]
            clear = [z for z in zs if z["gap_median"] > 0.02]
            parts_txt = []
            if seated:
                parts_txt.append(f"seated faces (gap≈0) ~{sum(z['area_mm2_approx'] for z in seated):.0f} mm²")
            if inter:
                parts_txt.append(f"**interference** {min(z['gap_min'] for z in inter)} mm over "
                                 f"~{sum(z['area_mm2_approx'] for z in inter):.0f} mm² [{', '.join(z['id'] for z in inter[:4])}]")
            if clear:
                med = sorted(z["gap_median"] for z in clear)
                parts_txt.append(f"clearance {med[0]}–{med[-1]} mm (median per zone) over "
                                 f"~{sum(z['area_mm2_approx'] for z in clear):.0f} mm²")
            gmin = min(z["gap_min"] for z in zs)
            lines.append(f"- {pa} ↔ {pb}: {len(zs)} zone(s) · **min gap {gmin} mm** · " + " · ".join(parts_txt))
            # show the tightest zones first (they decide fits), then the largest
            key = lambda z: (z["gap_median"], -z["area_mm2_approx"])  # noqa: E731
            for z in sorted(clear, key=key)[:3]:
                lines.append(f"  - {z['id']}: gap {z['gap_median']} mm (min {z['gap_min']}) over "
                             f"~{z['area_mm2_approx']} mm² near {z['centroid']}")
        lines.append("")
    lines.append(f"Total solid weight ≤ {total_g:.1f} g (upper bound; slicer gives the real figure).")
    lines.append(f"Full data: {out / 'review.json'} · feature ids: {out / 'features.json'}")

    write_json(features, out / "features.json")
    write_json(full, out / "review.json")
    text = "\n".join(lines)
    (out / "review_summary.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()

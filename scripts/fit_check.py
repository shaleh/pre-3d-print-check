"""Locate joint features and measure clearances (Steps 3a and 4).

    python fit_check.py locate  part1.stl part2.stl ... --out features.json
    python fit_check.py measure part1.stl part2.stl ... --features features.json \
                                --joints joints.json --out fits.json

locate  finds cylindrical holes and pins (axis, diameter, depth, hole/pin, arc coverage,
        hardware hint), facing surfaces between parts (gap statistics) and overlapping
        volumes. It does not judge anything — Claude matches features to declared joints.
measure computes clearances for confirmed joints listed in joints.json:

    {"joints": [
      {"id": "J2", "kind": "cylinder_pair", "hole": "lid/C3", "pin": "knob/C1"},
      {"id": "J4", "kind": "contact", "contact": "X2"},
      {"id": "J5", "kind": "hole", "hole": "box/C5"}
    ]}

Feature ids: "<part>/C<n>" for cylinders, "X<n>" for contact zones, "O<n>" for overlaps.
A part is a file stem, or "<stem>#<k>" when a file holds several bodies.
Not detected in v1: hex nut pockets, countersinks/cones, threads — ask the user.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # works under python -I too

import argparse
import json
import math
from pathlib import Path

import numpy as np
import trimesh
from scipy.spatial import cKDTree

from stl_load import (load_mesh, split_bodies, write_json, intersection_volume, _bbox_overlap,
                      to_manifold, manifold_volume, MAX_BODIES_FOR_OVERLAP)

CONTACT_RANGE = 1.0      # mm: faces closer than this between parts form a contact zone
SAMPLE_SPACING = 0.5     # mm: approximate surface sampling spacing for contact search
MAX_SAMPLES = 40000
# mm: overlaps no deeper than this are faceted surfaces meeting at a designed zero gap (two
# polygonal cones or cylinders cross between their vertices), or at most a very light press fit.
TOUCH_DEPTH = 0.05
DEPTH_SAMPLE_SPACING = 0.2  # mm
MAX_DEPTH_SAMPLES = 20000

# Diameter hints (mm). Hints only; the user confirms what a hole is for.
HARDWARE_HINTS = [
    (1.84, 1.84, "M2 screw into plastic (pilot)"), (2.2, 2.6, "M2 clearance"),
    (2.30, 2.50, "M2.5 pilot"), (2.6, 2.95, "M3 pilot / M2.5 clearance"),
    (3.15, 3.25, "M2 heat-set insert hole"), (3.2, 3.7, "M3 clearance"),
    (3.55, 3.8, "M4 pilot"), (3.95, 4.25, "M3 heat-set insert hole"),
    (4.3, 4.9, "M4 clearance"), (5.3, 5.9, "M5 clearance / M4 insert hole"),
    (6.4, 7.0, "M6 clearance / M5 insert hole"),
    (16.0, 16.4, "625/688 bearing seat (OD 16)"), (22.0, 22.4, "608 bearing seat (OD 22)"),
    (19.0, 19.4, "6800 bearing seat (OD 19)"), (10.0, 10.3, "623 bearing seat (OD 10)"),
]


# ---------------------------------------------------------------- parts

def load_parts(files: list[str]) -> dict[str, trimesh.Trimesh]:
    parts: dict[str, trimesh.Trimesh] = {}
    for f in files:
        mesh = load_mesh(f)
        bodies = split_bodies(mesh)
        stem = Path(f).stem
        # Split a file into parts only when it looks like a print plate (a few bodies).
        # Purchased components exported as one block (PCBs, servos) can hold thousands of
        # tiny shells; they stay one part, otherwise pairwise checks explode.
        if len(bodies) == 1 or len(bodies) > MAX_BODIES_FOR_OVERLAP:
            parts[stem] = mesh
        else:
            for k, b in enumerate(bodies):
                parts[f"{stem}#{k}"] = b
    return parts


# ---------------------------------------------------------------- cylinders

def _smooth_regions(mesh: trimesh.Trimesh, max_angle_deg: float = 40.0) -> list[np.ndarray]:
    adj = mesh.face_adjacency
    ang = mesh.face_adjacency_angles
    keep = adj[ang < math.radians(max_angle_deg)]
    groups = trimesh.graph.connected_components(keep, nodes=np.arange(len(mesh.faces)), min_len=1)
    return [np.asarray(g) for g in groups if len(g) >= 6]


def _fit_circle_2d(pts: np.ndarray):
    A = np.column_stack([2 * pts[:, 0], 2 * pts[:, 1], np.ones(len(pts))])
    b = (pts ** 2).sum(axis=1)
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    cx, cy, c = sol
    r = math.sqrt(max(c + cx * cx + cy * cy, 0.0))
    res = np.abs(np.linalg.norm(pts - [cx, cy], axis=1) - r)
    return np.array([cx, cy]), r, res


def _plane_basis(axis: np.ndarray):
    a = axis / np.linalg.norm(axis)
    tmp = np.array([1.0, 0, 0]) if abs(a[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(a, tmp); u /= np.linalg.norm(u)
    v = np.cross(a, u)
    return a, u, v


def find_cylinders(mesh: trimesh.Trimesh, min_radius=0.3, max_radius=150.0) -> list[dict]:
    """Detect cylindrical surface patches (holes and pins)."""
    out = []
    normals = mesh.face_normals
    areas = mesh.area_faces
    for faces in _smooth_regions(mesh):
        N = normals[faces] * np.sqrt(areas[faces])[:, None]
        _, s, vt = np.linalg.svd(N, full_matrices=False)
        if s[0] <= 0 or s[2] / s[0] > 0.12 or s[1] / s[0] < 0.15:
            continue  # flat (no spread) or doubly curved (sphere, torus, cone)
        axis, u, v = _plane_basis(vt[2])
        vidx = np.unique(mesh.faces[faces].ravel())
        P = mesh.vertices[vidx]
        p2 = np.column_stack([P @ u, P @ v])
        center2, r, res = _fit_circle_2d(p2)
        # robust refit: drop vertices from tangent planes etc.
        keep = res <= max(3 * np.median(res), 0.02 * r, 1e-3)
        if keep.sum() >= 6 and keep.sum() < len(p2):
            center2, r, res = _fit_circle_2d(p2[keep])
            P = P[keep]
        if not (min_radius <= r <= max_radius) or np.sqrt(np.mean(res ** 2)) > 0.02 * r + 0.01:
            continue
        # faces actually on the circle
        fc = mesh.triangles_center[faces]
        fc2 = np.column_stack([fc @ u, fc @ v])
        on = np.abs(np.linalg.norm(fc2 - center2, axis=1) - r * math.cos(math.pi / 24)) < 0.1 * r + 0.05
        on_faces = faces[on] if on.sum() >= 4 else faces
        radial = np.column_stack([fc2[on] if on.sum() >= 4 else fc2]) - center2
        nrm2 = np.column_stack([normals[on_faces] @ u, normals[on_faces] @ v])
        outward = float(np.mean(np.sum(radial * nrm2, axis=1)))
        kind = "pin" if outward > 0 else "hole"
        ang = np.degrees(np.arctan2(nrm2[:, 1], nrm2[:, 0]))
        dirs = np.unique(np.round(ang / 0.5) * 0.5)          # distinct facet directions
        if len(dirs) >= 2:
            gaps = np.diff(np.concatenate([dirs, [dirs[0] + 360.0]]))
            step = float(np.median(gaps))
            coverage = float(min(1.0, (360.0 - gaps.max() + step) / 360.0))
            n_seg = int(round(360.0 / step)) if step > 0 else None
        else:
            coverage, n_seg = 0.0, None
        t = mesh.vertices[np.unique(mesh.faces[on_faces].ravel())] @ axis
        t0, t1 = float(t.min()), float(t.max())
        c3 = center2[0] * u + center2[1] * v
        base = c3 + axis * t0
        d = 2 * r
        out.append({
            "kind": kind,
            "diameter": round(d, 3),
            "axis": np.round(axis, 4).tolist(),
            "axis_point": np.round(base, 3).tolist(),
            "depth": round(t1 - t0, 3),
            "arc_coverage": round(coverage, 2),
            "segments_est": n_seg,
            "faceting_loss_dia": (round(d * (1 - math.cos(math.pi / n_seg)), 4)
                                  if n_seg and n_seg >= 3 else None),
            "area_mm2": round(float(areas[on_faces].sum()), 2),
            "hardware_hint": _hint(d) if kind == "hole" else None,
            "_faces": on_faces.tolist(),
        })
    out.sort(key=lambda c: -c["area_mm2"])
    return out


def _hint(d: float):
    hits = [h for lo, hi, h in HARDWARE_HINTS if lo - 0.02 <= d <= hi + 0.02]
    return hits or None


# ---------------------------------------------------------------- contacts

def _sample_surface(mesh: trimesh.Trimesh):
    n = int(min(MAX_SAMPLES, max(500, mesh.area / (SAMPLE_SPACING ** 2))))
    pts, fidx = trimesh.sample.sample_surface_even(mesh, n)
    if len(pts) < 50:
        pts, fidx = trimesh.sample.sample_surface(mesh, n)
    return pts, fidx


def find_contacts(parts: dict[str, trimesh.Trimesh]) -> tuple[list[dict], list[dict]]:
    """Contact zones (faces of two parts closer than CONTACT_RANGE) and overlapping volumes.
    Samples only the region of A that lies near B and caches per-part structures, so large
    assemblies (dozens of parts, purchased components with 100k+ triangles) stay fast."""
    names = list(parts)
    contacts, overlaps = [], []
    man_cache: dict = {}
    prox_cache: dict = {}
    tri_bounds = {n: (parts[n].triangles.min(axis=1), parts[n].triangles.max(axis=1)) for n in names}

    def man(n):
        if n not in man_cache:
            man_cache[n] = to_manifold(parts[n])
        return man_cache[n]

    def prox(n):
        if n not in prox_cache:
            prox_cache[n] = trimesh.proximity.ProximityQuery(parts[n])
        return prox_cache[n]

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = parts[names[i]], parts[names[j]]
            if not _bbox_overlap(a.bounds, b.bounds, pad=CONTACT_RANGE):
                continue
            ma, mb = man(names[i]), man(names[j])
            if ma is not None and mb is not None:
                inter = ma ^ mb
                vol = manifold_volume(inter)
                if vol > 1e-3:
                    depth = _overlap_depth(inter, prox(names[i]), prox(names[j]))
                    overlaps.append({"parts": [names[i], names[j]], "overlap_mm3": round(vol, 3),
                                     "depth_max": round(depth, 3),
                                     "kind": "touching" if depth <= TOUCH_DEPTH else "overlap"})
            # only faces of A whose box touches B's padded box
            lo, hi = b.bounds[0] - CONTACT_RANGE, b.bounds[1] + CONTACT_RANGE
            tmin, tmax = tri_bounds[names[i]]
            near_faces = np.where(np.all((tmax >= lo) & (tmin <= hi), axis=1))[0]
            if len(near_faces) == 0:
                continue
            sub = a.submesh([near_faces], append=True)
            n = int(min(MAX_SAMPLES, max(200, sub.area / (SAMPLE_SPACING ** 2))))
            pts, fidx = trimesh.sample.sample_surface_even(sub, n)
            if len(pts) < 20:
                pts, fidx = trimesh.sample.sample_surface(sub, n)
            area_per_pt = sub.area / max(len(pts), 1)
            sel = np.all((pts >= lo) & (pts <= hi), axis=1)
            if sel.sum() == 0:
                continue
            pts, fidx = pts[sel], fidx[sel]
            _, dist, _ = prox(names[j]).on_surface(pts)
            close = dist < CONTACT_RANGE
            if close.sum() < 5:
                continue
            pts, fidx, dist = pts[close], fidx[close], dist[close]
            inside = b.contains(pts) if b.is_watertight else np.zeros(len(pts), bool)
            signed = np.where(inside, -dist, dist)
            normals = sub.face_normals[fidx]
            for cl in _split_by_normal(_clusters(pts, radius=max(2 * SAMPLE_SPACING, 1.0)), normals):
                g = signed[cl]
                nrm = normals[cl].mean(axis=0)
                nrm = nrm / (np.linalg.norm(nrm) or 1)
                contacts.append({
                    "parts": [names[i], names[j]],
                    "points": int(len(cl)),
                    "area_mm2_approx": round(len(cl) * area_per_pt, 1),
                    "gap_min": round(float(g.min()), 3),
                    "gap_median": round(float(np.median(g)), 3),
                    "gap_max": round(float(g.max()), 3),
                    "centroid": np.round(pts[cl].mean(axis=0), 2).tolist(),
                    "normal_on_first": np.round(nrm, 3).tolist(),
                    "note": "negative gap = overlap" if g.min() < 0 else None,
                })
    for k, c in enumerate(contacts):
        c["id"] = f"X{k + 1}"
    for k, o in enumerate(overlaps):
        o["id"] = f"O{k + 1}"
    return contacts, overlaps


def _overlap_depth(inter, prox_a, prox_b) -> float:
    """Deepest penetration in an intersection of A and B, in mm. Every point on the intersection's
    surface lies on one part's surface, so its distance to the other part's surface is how far
    that part reaches in at that spot. The surface is sampled, with a fixed seed, because the
    deepest spot is often mid-face: the corners of a box overlap lie on both parts at once."""
    m = inter.to_mesh()
    mesh = trimesh.Trimesh(np.asarray(m.vert_properties, dtype=float)[:, :3],
                           np.asarray(m.tri_verts), process=False)
    n = int(min(MAX_DEPTH_SAMPLES, max(1000, mesh.area / DEPTH_SAMPLE_SPACING ** 2)))
    pts, _ = trimesh.sample.sample_surface(mesh, n, seed=0)
    _, da, _ = prox_a.on_surface(pts)
    _, db, _ = prox_b.on_surface(pts)
    return float(np.max(np.maximum(da, db)))


def _split_by_normal(clusters: list[np.ndarray], normals: np.ndarray, min_dot: float = 0.85,
                     min_pts: int = 5) -> list[np.ndarray]:
    """Split each spatial cluster into groups of similar surface direction, so a lid resting on
    a rim (faces pointing down, gap 0) is reported apart from its lip (side faces, gap 0.175).
    Curved surfaces (shaft in a bore) keep their normals spread around an axis: groups whose
    members are spatially continuous are merged back if they share the same gap level."""
    out = []
    for cl in clusters:
        n = normals[cl]
        groups: list[list[int]] = []
        seeds: list[np.ndarray] = []
        for i, v in enumerate(n):
            for g, s in zip(groups, seeds):
                if float(v @ s) >= min_dot:
                    g.append(i)
                    break
            else:
                groups.append([i])
                seeds.append(v)
        if len(groups) > 6:
            # Curved surface (a shaft in a bore) mixed with flat faces (a knob's underside):
            # pull out the big flat groups, keep the curved remainder together.
            big = [g for g in groups if len(g) >= max(20, 0.15 * len(cl))]
            rest = [i for g in groups if g not in big for i in g]
            out.extend(cl[np.asarray(g)] for g in big)
            if len(rest) >= min_pts:
                out.append(cl[np.asarray(rest)])
            continue
        out.extend(cl[np.asarray(g)] for g in groups if len(g) >= min_pts)
    return out


def _clusters(pts: np.ndarray, radius: float) -> list[np.ndarray]:
    tree = cKDTree(pts)
    pairs = tree.query_pairs(radius, output_type="ndarray")
    groups = trimesh.graph.connected_components(pairs, nodes=np.arange(len(pts)), min_len=5)
    return [np.asarray(g) for g in groups]


# ---------------------------------------------------------------- commands

def cmd_locate(args):
    parts = load_parts(args.files)
    result = {"parts": {}, "contacts": [], "overlaps": [],
              "not_detected_v1": ["hex nut pockets", "countersinks/cones", "threads"]}
    for name, mesh in parts.items():
        cyl = find_cylinders(mesh)
        for k, c in enumerate(cyl):
            c["id"] = f"{name}/C{k + 1}"
            c.pop("_faces", None)  # internal; print_check recomputes them
        result["parts"][name] = {"bounds": np.round(mesh.bounds, 3).tolist(), "cylinders": cyl}
    if len(parts) > 1:
        result["contacts"], result["overlaps"] = find_contacts(parts)
    write_json(result, args.out)


def _index(features: dict) -> dict:
    idx = {}
    for p in features["parts"].values():
        for c in p["cylinders"]:
            idx[c["id"]] = c
    for c in features.get("contacts", []):
        idx[c["id"]] = c
    for o in features.get("overlaps", []):
        idx[o["id"]] = o
    return idx


def _axis_offset(h: dict, p: dict) -> tuple[float, float]:
    a1, a2 = np.array(h["axis"]), np.array(p["axis"])
    ang = math.degrees(math.acos(min(1.0, abs(float(a1 @ a2)))))
    d = np.array(p["axis_point"]) - np.array(h["axis_point"])
    off = float(np.linalg.norm(d - (d @ a1) * a1))
    return ang, off


def cmd_measure(args):
    features = json.loads(Path(args.features).read_text(encoding="utf-8-sig"))
    joints = json.loads(Path(args.joints).read_text(encoding="utf-8-sig"))["joints"]
    idx = _index(features)
    out = []
    for j in joints:
        r = {"id": j["id"], "kind": j["kind"]}
        try:
            if j["kind"] == "cylinder_pair":
                h, p = idx[j["hole"]], idx[j["pin"]]
                hd, pd = h["diameter"], p["diameter"]
                # effective sizes after faceting: hole shrinks to its flats, pin keeps vertices
                h_eff = hd - (h["faceting_loss_dia"] or 0.0)
                ang, off = _axis_offset(h, p)
                r.update({
                    "hole_d": hd, "pin_d": pd,
                    "clearance_dia": round(hd - pd, 3),
                    "clearance_per_side": round((hd - pd) / 2, 3),
                    "clearance_per_side_after_faceting": round((h_eff - pd) / 2, 3),
                    "axis_angle_deg": round(ang, 2),
                    "axis_offset_mm": round(off, 3),
                    "note": ("axes not aligned in the files — parts may not be in assembled position"
                             if ang > 2 or off > max(0.5, (hd - pd)) else None),
                })
            elif j["kind"] == "hole":
                h = idx[j["hole"]]
                r.update({"hole_d": h["diameter"], "depth": h["depth"], "axis": h["axis"],
                          "faceting_loss_dia": h["faceting_loss_dia"], "hardware_hint": h["hardware_hint"]})
            elif j["kind"] == "contact":
                c = idx[j["contact"]]
                r.update({k: c[k] for k in ("parts", "gap_min", "gap_median", "gap_max", "area_mm2_approx")})
            else:
                r["error"] = f"unknown kind {j['kind']}"
        except KeyError as e:
            r["error"] = f"feature not found: {e}"
        out.append(r)
    write_json({"joints": out}, args.out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("locate"); a.add_argument("files", nargs="+"); a.add_argument("--out")
    m = sub.add_parser("measure"); m.add_argument("files", nargs="*")
    m.add_argument("--features", required=True); m.add_argument("--joints", required=True); m.add_argument("--out")
    args = ap.parse_args(argv)
    {"locate": cmd_locate, "measure": cmd_measure}[args.cmd](args)


if __name__ == "__main__":
    main()

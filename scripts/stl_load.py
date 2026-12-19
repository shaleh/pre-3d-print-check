"""Shared mesh loading and validity helpers for pre-3d-print-check.

Used by the other scripts; can also be run directly for a quick summary:

    python stl_load.py part.stl [more.stl ...]

Requires: numpy, trimesh, manifold3d, rtree, scipy
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

# Windows consoles default to a legacy code page; print UTF-8 (Ø, ≤, ↔) safely everywhere.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass

try:
    import trimesh
except ImportError:  # pragma: no cover
    sys.exit("Missing dependency: pip install numpy trimesh manifold3d rtree scipy")

# Plausible size range for a desktop FDM part, in mm.
MIN_PLAUSIBLE_MM = 1.0
MAX_PLAUSIBLE_MM = 2000.0
# Faces below this area (mm²) hold no material.
DEGENERATE_AREA = 1e-10


def load_mesh(path: str | Path) -> trimesh.Trimesh:
    """Load a mesh file (STL/3MF/OBJ) as a single Trimesh.

    The only change made is dropping zero-area faces, counted in
    mesh.metadata["degenerate_faces"]. Nothing else is repaired."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    mesh = trimesh.load(str(path), force="mesh", process=False)
    if not isinstance(mesh, trimesh.Trimesh) or len(mesh.faces) == 0:
        raise ValueError(f"{path.name}: no triangles found")
    # Merge duplicate vertices so edge connectivity is meaningful (STL stores
    # each triangle separately). This does not change geometry.
    mesh.merge_vertices()
    # Zero-area faces hold no material, and slicers discard them on load. OpenSCAD writes them
    # wherever a rotate_extrude profile touches the axis. Left in, each one shares edges with real
    # faces, so a closed solid reads as non-manifold and splits into hundreds of one-face bodies.
    # Dropping them cannot close a real opening, so a mesh still open afterwards is truly broken.
    keep = mesh.area_faces >= DEGENERATE_AREA
    mesh.metadata["degenerate_faces"] = int(np.sum(~keep))
    if not keep.all():
        mesh.update_faces(keep)
        mesh.remove_unreferenced_vertices()
    return mesh


def split_bodies(mesh: trimesh.Trimesh) -> list[trimesh.Trimesh]:
    """Split into connected bodies (shells), largest first."""
    bodies = mesh.split(only_watertight=False)
    if len(bodies) == 0:
        bodies = [mesh]
    return sorted(bodies, key=lambda b: -abs(b.area))


def edge_stats(mesh: trimesh.Trimesh) -> dict:
    """Count open (boundary) and non-manifold edges."""
    edges = mesh.edges_sorted
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return {
        "open_edges": int(np.sum(counts == 1)),
        "non_manifold_edges": int(np.sum(counts > 2)),
    }


def units_warning(mesh: trimesh.Trimesh) -> str | None:
    size = float(np.max(mesh.extents))
    if size < MIN_PLAUSIBLE_MM:
        return (f"Largest dimension is {size:.4g} units — the file may be in metres "
                f"(×1000) or cm (×10). Ask the user before continuing.")
    if size > MAX_PLAUSIBLE_MM:
        return (f"Largest dimension is {size:.4g} units — implausibly large for mm. "
                f"Ask the user about the export units.")
    return None


def to_manifold(mesh: trimesh.Trimesh):
    """Convert to a manifold3d.Manifold for exact booleans (None if not possible)."""
    import manifold3d as m3d
    try:
        m = m3d.Manifold(m3d.Mesh(vert_properties=np.asarray(mesh.vertices, dtype=np.float32),
                                  tri_verts=np.asarray(mesh.faces, dtype=np.uint32)))
        if m.is_empty():
            return None
        return m
    except Exception:
        return None


def manifold_volume(m) -> float:
    if m is None or m.is_empty():
        return 0.0
    return float(m.volume())


def intersection_volume(a: trimesh.Trimesh, b: trimesh.Trimesh) -> float | None:
    """Volume of A ∩ B in mm³ (None if either mesh is not a closed solid)."""
    ma, mb = to_manifold(a), to_manifold(b)
    if ma is None or mb is None:
        return None
    return manifold_volume(ma ^ mb)


MAX_BODIES_FOR_OVERLAP = 12


def body_overlaps(bodies: list[trimesh.Trimesh], min_volume: float = 1e-3) -> list[dict]:
    """Pairs of bodies inside one file that overlap (self-intersecting shells).
    Skipped for many-body files (purchased components exported as one block): the pairwise
    check grows with the square of the body count and is not a printability question there."""
    if len(bodies) > MAX_BODIES_FOR_OVERLAP:
        return [{"skipped": f"{len(bodies)} bodies — looks like an assembled component; "
                            f"internal overlaps not checked"}]
    mans = [to_manifold(b) for b in bodies]
    out = []
    for i in range(len(bodies)):
        for j in range(i + 1, len(bodies)):
            if not _bbox_overlap(bodies[i].bounds, bodies[j].bounds):
                continue
            if mans[i] is None or mans[j] is None:
                continue
            v = manifold_volume(mans[i] ^ mans[j])
            if v > min_volume:
                out.append({"bodies": [i, j], "overlap_mm3": round(v, 3)})
    return out


def _bbox_overlap(a, b, pad: float = 0.0) -> bool:
    return bool(np.all(a[0] - pad <= b[1]) and np.all(b[0] - pad <= a[1]))


def validity_report(mesh: trimesh.Trimesh) -> dict:
    """Mesh validity summary used by print_check (Step 2)."""
    bodies = split_bodies(mesh)
    es = edge_stats(mesh)
    overlaps = body_overlaps(bodies) if len(bodies) > 1 else []
    volume = round(float(mesh.volume), 2) if mesh.is_watertight else None
    report = {
        "triangles": int(len(mesh.faces)),
        "bodies": len(bodies),
        "watertight": bool(mesh.is_watertight),
        "winding_consistent": bool(mesh.is_winding_consistent),
        "open_edges": es["open_edges"],
        "non_manifold_edges": es["non_manifold_edges"],
        "degenerate_faces": int(mesh.metadata.get("degenerate_faces", 0)),
        "bbox_min": np.round(mesh.bounds[0], 3).tolist(),
        "bbox_max": np.round(mesh.bounds[1], 3).tolist(),
        "extents": np.round(mesh.extents, 3).tolist(),
        "volume_mm3": volume,
        "volume_note": ("sum of overlapping shells — real printed volume is smaller"
                        if overlaps else None),
        "inverted": bool(mesh.is_watertight and mesh.volume < 0),
        "body_overlaps": overlaps,
        "self_intersections": "not checked within a single shell (v1)",
        "units_warning": units_warning(mesh),
    }
    return report


def write_json(data, path: str | Path | None):
    text = json.dumps(data, indent=2, ensure_ascii=False)
    if path:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(text, encoding="utf-8")
    else:
        print(text)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Load meshes and print a validity summary.")
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", help="write JSON here instead of stdout")
    args = ap.parse_args(argv)
    result = {}
    for f in args.files:
        try:
            result[Path(f).name] = validity_report(load_mesh(f))
        except Exception as e:  # report and continue with other files
            result[Path(f).name] = {"error": str(e)}
    write_json(result, args.out)


if __name__ == "__main__":
    main()

# Checks: what they mean and what to suggest

Numeric thresholds are in `tolerances.md` (section 4, Printability). This file explains how to interpret each check and what fix to propose. Assembly-logic checks are at the end.

Scope: these are **design** checks — things that need a CAD change or that the slicer gets wrong silently. Supports, walls/infill, brim and overhang previews are the slicer's job; mention slicer settings only as recommendations tied to a specific joint or feature.

## Contents
1. Mesh validity
2. Bed fit
3. Thin walls and small features
4. Support inside joints
5. Holes and pins
6. Tall, thin parts
7. Mesh resolution (faceting)
8. Assembly logic (Step 5)

---

## 1. Mesh validity

| Finding | Why it matters | Suggest |
|---|---|---|
| Open (boundary) edges | The slicer has to guess inside vs outside; walls or whole regions can vanish | Re-export as a closed solid; in CAD, check the body is a closed solid/polysurface before exporting |
| Non-manifold edges (edge shared by >2 faces) | Usually two bodies touching along an edge or internal faces left by a boolean | Separate the bodies or redo the boolean; re-export |
| Inverted / inconsistent normals | Parts of the surface read as "inside out" | Unify normals in CAD or mesh tool |
| Self-intersections | Overlapping shells; slicers may fill or drop the overlap | Boolean-union the overlapping bodies before export |
| Overlap between parts | `OVERLAP` is a collision or a press fit; check it against the declared joint. `touching` means the overlap is no deeper than 0.05 mm: faceted curves meeting at a designed zero gap, or a very light press fit | Use the declared fit to decide |
| Degenerate (zero-area) faces | Harmless: they hold no material and slicers drop them. The scripts ignore them and report the count as INFO. OpenSCAD writes them wherever a `rotate_extrude` profile touches the axis | None needed |
| More bodies than declared | A part meant to be one piece is actually several loose shells (or a floating fragment) | Ask: is this intended (e.g., print-in-place)? If not, union or remove the fragment |

Don't rely on the slicer's auto-repair for open meshes: it often "fixes" them in ways that change geometry silently.

## 2. Bed fit

Check the part's bounding box against the bed in the proposed orientation, and also rotated 90° and diagonally (a diagonal can fit parts slightly longer than the bed side, but leave margin). If it doesn't fit in any orientation: ERROR — suggest splitting with an alignment joint (pins or dovetail) or a larger printer.

## 3. Thin walls and small features

Only features thinner than the nozzle can reliably form matter here (walls under ~2 extrusion lines, pins under ~1 mm, small text) — the slicer drops or thins them without warning. Normal wall/perimeter settings are the slicer's job.

Wall thickness is measured as the local distance through the material (ray cast inward along the normal). Expect noise near edges and fillets: report a thin wall only when a meaningful area (not a few isolated triangles) falls below the threshold, and give its location. Express borderline walls in extrusion lines (wall ÷ line width ≈ nozzle × 1.1) because that is what the slicer actually does: a 0.7 mm wall with a 0.4 nozzle is a single line plus gap fill — weak and possibly missing.

## 4. Support inside joints

General overhangs and bridges are left to the slicer (it generates and previews supports). The one case to always flag is **support that would touch a joint**: a mating face, the inside of a hole or slot, a snap-fit hook, a print-in-place gap. Support marks and leftover material ruin clearances, and in print-in-place gaps support can fuse parts together. Flag it even if small, and use it in Step 3 to prefer orientations where joint surfaces are self-supporting (angle within ~45° of vertical, or on the bed).

## 5. Holes and pins

- Horizontal holes ≥ 5 mm without a teardrop or flat roof: WARNING — the top sags and the hole comes out oval. Suggest a teardrop (roof ~45°) or rotating the part.
- Vertical holes print undersize; small ones (< 3 mm) much more so. For functional holes this is handled in Step 4; for non-functional ones, INFO only.
- Pins/pegs/hooks thinner than ~5 mm whose long axis is within ~30° of Z and that carry load: WARNING — interlayer strength is about 60 % of in-plane in the best case. Suggest printing them lying down, a root fillet, a metal pin, or more perimeters/100 % infill locally.

## 6. Tall, thin parts

Brim and stability are slicer settings. Mention only if the orientation proposed in Step 3 creates a very tall, narrow part (height-to-base > ~10:1, low confidence) — as a one-line suggestion, not a finding.

## 7. Mesh resolution (faceting)

STL circles are polygons inscribed in the true circle, so a faceted hole is smaller than designed: diametral loss ≈ d·(1 − cos(π/n)) for n segments. If a functional hole loses more than ~0.02 mm, suggest re-exporting with a finer mesh (smaller chord tolerance / angle). This matters most for small holes and press fits.

---

## 8. Assembly logic (Step 5)

Go through the declared assembly order and check, for each step:

| Question | How to check |
|---|---|
| Can the part physically reach its position? | Insertion direction must be free of obstacles; a part captured on both sides can't be inserted unless something flexes or it's print-in-place |
| Is there an obstacle in the declared order? | A part installed earlier may block a later one (e.g., a screw that becomes unreachable once the lid is on) |
| Can the tool reach the fastener? | Screwdriver/hex key needs a straight line of access along the screw axis; check there's no wall in the way and enough clearance for the tool shaft (~5–6 mm Ø for small drivers) |
| Is the screw length right? | Thread engagement ≥ ~2× d into plastic; tip must not hit another part or exit a visible face |
| Does a joint depend too tightly on one specific hardware item? | Exact length/size with no margin, unusual size, TO BUY, or unmeasured real part → WARNING (see `intake.md`, "Hardware dependence") |
| Can it be disassembled if needed? | Permanent snap-fits (90° return) and glued joints can't — confirm that's intended |
| Do loads go along the layers? | Any feature that carries force (pin, hook, boss, snap arm) should not be loaded across layer lines in the proposed orientation |
| Does any joint surface need support? | Support on mating surfaces ruins the fit — reorient, split, or design a sacrificial layer |
| Can a friction or snap lid be gripped and removed? | A lid flush with the body has nothing to pull on — suggest a finger notch, a lip or a tab |
| Is a moving part retained where it must be? | A knob or shaft that only rests in its hole falls out when turned over — ask whether retention is needed (clip, collar, snap) |
| Will a flexing part stay stressed? | PLA under constant strain relaxes and loosens (snap-fits that stay deflected, press fits in warm environments) — prefer zero preload, PETG, or mechanical retention |

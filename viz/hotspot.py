"""
MVGNN hotspot visualization: top-N hotspot residues as spheres on protein cartoon.
"""
import os
import pymol2
from config import (
    RENDER_WIDTH, RENDER_HEIGHT, RENDER_DPI,
    VIEW_DIRECTIONS,
)


def render_hotspots(pdb_path: str, top_hotspots: list, out_dir: str,
                     protein_id: str = "target") -> list:
    """
    Render protein with top hotspot residues shown as colored spheres.
    Hotspot color intensity based on MVGNN score.
    """
    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    # Normalize scores to 0-1
    scores = [h["score"] for h in top_hotspots]
    min_s, max_s = min(scores), max(scores)
    score_range = max_s - min_s if max_s > min_s else 1

    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.set("depth_cue", 0)
        cmd.set("ray_trace_mode", 1)
        cmd.set("antialias", 2)
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 1)

        obj = "target"
        cmd.load(pdb_path, obj)
        cmd.hide("everything", obj)
        cmd.show("cartoon", obj)
        cmd.color("gray80", obj)

        # Show hotspot residues as spheres
        for h in top_hotspots:
            resi = h["position"]
            norm_score = (h["score"] - min_s) / score_range

            # Color from yellow (low) to red (high)
            r = 1.0
            g = 1.0 - norm_score
            b = 0.0
            color_name = f"hs_{resi}"
            cmd.set_color(color_name, [r, g, b])

            # Select residue and show as sticks
            sel = f"{obj} and resi {resi}"
            cmd.show("sticks", sel)
            cmd.color(color_name, sel)
            cmd.set("stick_radius", 0.3, sel)

            # Show CA as sphere
            ca_sel = f"{obj} and resi {resi} and name CA"
            cmd.show("sphere", ca_sel)
            cmd.color(color_name, ca_sel)
            cmd.set("sphere_scale", 0.5, ca_sel)

        # Render directions
        for direction in ["front", "back"]:
            turns = VIEW_DIRECTIONS[direction]
            cmd.orient()
            cmd.zoom("all", buffer=-2, complete=1)
            for t in turns:
                cmd.do(t)
            path = os.path.join(out_dir, f"hotspot_top{len(top_hotspots)}_{direction}.png")
            cmd.png(path, width=RENDER_WIDTH, height=RENDER_HEIGHT, dpi=RENDER_DPI, ray=1)
            outputs.append(path)
            print(f"  [hotspot] {direction} → {path}")

        cmd.save(os.path.join(out_dir, "hotspot.pse"))

    return outputs

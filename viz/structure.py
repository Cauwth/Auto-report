"""
Structure overview visualization: full protein cartoon with domain highlight.
"""
import os
import pymol2
from config import (
    RENDER_WIDTH, RENDER_HEIGHT, RENDER_DPI,
    PLDDT_COLORS, DOMAIN_COLOR, VIEW_DIRECTIONS,
)


def render_structure_overview(pdb_path: str, domain: dict, out_dir: str,
                               protein_id: str = "target") -> list:
    """
    Render full protein structure with domain region highlighted.
    Colors cartoon by pLDDT B-factor; highlights domain region in wheat color.
    No transparency — domain is simply overlaid in a different color.
    """
    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    domain_start = domain.get("start")
    domain_end = domain.get("end")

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

        # Base color
        cmd.color("gray80", obj)

        # Apply pLDDT coloring (if B-factors present)
        for color, selection in PLDDT_COLORS:
            try:
                cmd.color(color, f"{obj} and {selection}")
            except Exception:
                pass

        # Highlight domain region in wheat color (opaque overlay, no transparency)
        if domain_start and domain_end:
            domain_sel = f"{obj} and resi {domain_start}-{domain_end}"
            cmd.show("cartoon", domain_sel)
            cmd.color(DOMAIN_COLOR, domain_sel)

        # Render all 6 view directions
        for direction, turns in VIEW_DIRECTIONS.items():
            cmd.orient()
            cmd.zoom("all", buffer=-2, complete=1)
            for t in turns:
                cmd.do(t)
            path = os.path.join(out_dir, f"structure_{direction}.png")
            cmd.png(path, width=RENDER_WIDTH, height=RENDER_HEIGHT, dpi=RENDER_DPI, ray=1)
            outputs.append(path)
            print(f"  [structure] {direction} → {path}")

        # Save session
        cmd.save(os.path.join(out_dir, "structure.pse"))

    return outputs

"""
Binder/Nanobody complex visualization.
Target chain A = gray, Binder chain B = colored by design type.
Cartoon-only rendering — no sticks, no sidechains.
"""
import os
import glob
import pymol2
from config import (
    RENDER_WIDTH, RENDER_HEIGHT, RENDER_DPI,
    CHAIN_COLORS,
)


def _render_complex(pdb_path: str, out_path: str, binder_color: str):
    """Render a single complex PDB with target + binder chains (cartoon only)."""
    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.set("depth_cue", 0)
        cmd.set("ray_trace_mode", 1)
        cmd.set("antialias", 2)
        cmd.bg_color("white")
        cmd.set("ray_opaque_background", 1)

        cmd.load(pdb_path, "complex")
        cmd.hide("everything", "complex")

        target_sel = "complex and chain A"
        binder_sel = "complex and chain B"

        # Target chain — cartoon only, gray
        cmd.show("cartoon", target_sel)
        cmd.color(CHAIN_COLORS["target"], target_sel)

        # Binder chain — cartoon only, colored
        if cmd.count_atoms(binder_sel) > 0:
            cmd.show("cartoon", binder_sel)
            cmd.color(binder_color, binder_sel)

        cmd.orient()
        cmd.zoom("all", buffer=-2, complete=1)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        cmd.png(out_path, width=RENDER_WIDTH, height=RENDER_HEIGHT, dpi=RENDER_DPI, ray=1)


def _find_pdb_for_binder(pdb_paths: list, gpu: str, design_id: str) -> str:
    """Find the PDB file matching a given gpu and design_id."""
    # gpu is like "gpu0", design_id is like "r1_design_input_sample_15"
    # PDB filenames are like "gpu0_r1_design_input_sample_15.pdb"
    gpu_prefix = f"{gpu}_"
    for pdb in pdb_paths:
        basename = os.path.basename(pdb)
        if basename.startswith(gpu_prefix) and design_id in basename:
            return pdb

    # Fallback: try matching just by design_id
    for pdb in pdb_paths:
        if design_id in os.path.basename(pdb):
            return pdb

    return None


def render_binder_complexes(pdb_dir: str, binders_data: list, out_dir: str,
                             design_type: str = "binder") -> list:
    """
    Render binder-target complexes from all_successful PDB files.
    Each binder gets an image named {design_type}_{gpu}_{id}.png
    Returns list of output paths.
    """
    os.makedirs(out_dir, exist_ok=True)
    outputs = []

    color = CHAIN_COLORS["binder"] if design_type == "binder" else CHAIN_COLORS["nanobody"]

    # Collect all PDB files
    pdbs = sorted(glob.glob(os.path.join(pdb_dir, "*.pdb")))
    if not pdbs:
        # Search in gpu subdirectories
        for gpu_dir in sorted(glob.glob(os.path.join(os.path.dirname(pdb_dir), "gpu*", "all_successful"))):
            pdbs.extend(sorted(glob.glob(os.path.join(gpu_dir, "*.pdb"))))

    if not pdbs:
        print(f"  [{design_type}] No PDB files found in {pdb_dir}")
        return outputs

    # Render each binder/nanobody
    for binder in binders_data:
        gpu = binder.get("gpu", "")
        design_id = binder.get("id", "")
        if not design_id:
            continue

        pdb_path = _find_pdb_for_binder(pdbs, gpu, design_id)
        if not pdb_path:
            print(f"  [{design_type}] WARNING: No PDB found for {gpu}/{design_id}")
            continue

        out_path = os.path.join(out_dir, f"{design_type}_{gpu}_{design_id}.png")
        _render_complex(pdb_path, out_path, color)
        outputs.append(out_path)
        print(f"  [{design_type}] {gpu}/{design_id} → {out_path}")

    return outputs

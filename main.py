#!/usr/bin/env python3
"""
Auto-Report Generator: Protein Design Report Pipeline
Usage:
    conda run -n PhytoNB python main.py --protein zmga20ox5
    python main.py --protein zmga20ox5 --input example/zmga20ox5 --output output/zmga20ox5
"""
import argparse
import csv
import os
import shutil
import sys
from datetime import date

from jinja2 import Environment, FileSystemLoader, select_autoescape

from config import EXAMPLE, ROOT, STATIC_DIR, data_dir, images_dir, output_dir, protein_dir
from parsers import (
    parse_chainsaw, parse_mvpgnn, parse_gpsite,
    parse_binder, parse_nanobody,
)
# PyMOL-dependent viz imports — may fail on Windows without PyMOL
try:
    from viz import (
        render_structure_overview, render_gpsite_binding, render_gpsite_tsne,
        render_hotspots, render_binder_complexes,
    )
    _HAS_VIZ = True
except ImportError as e:
    _HAS_VIZ = False
    print(f"[WARN] Viz imports failed (PyMOL may not be installed): {e}")


# ── Jinja2 helpers ──────────────────────────────────────────
def basename_filter(path: str) -> str:
    """Jinja2 filter: extract basename from path."""
    return os.path.basename(path) if path else ""


def max_by_attr(items, attr):
    """Return max value of attr across list of dicts (for Jinja2)."""
    if not items:
        return 0
    return max(item.get(attr, 0) for item in items)


def sum_by_attr(items, attr):
    """Return sum of attr across list of dicts (for Jinja2)."""
    if not items:
        return 0
    return sum(item.get(attr, 0) for item in items)


def check_image_exists(path: str) -> bool:
    """Check if image file exists (for Jinja2). Always true in template — images are pre-rendered."""
    return True


# ── Main pipeline ───────────────────────────────────────────
def generate_report(protein_id: str, input_base: str = None, output_base: str = None,
                    skip_viz: bool = False):
    """
    Full pipeline: parse → visualize → render report.
    """
    if input_base is None:
        input_base = protein_dir(protein_id)
    if output_base is None:
        output_base = output_dir(protein_id)

    img_dir = images_dir(protein_id)
    dat_dir = data_dir(protein_id)

    print(f"{'='*60}")
    print(f"Auto-Report Generator")
    print(f"  Protein: {protein_id}")
    print(f"  Input:   {input_base}")
    print(f"  Output:  {output_base}")
    print(f"{'='*60}")

    # ── Step 0: Copy static assets to output ──
    print("\n[0/4] Copying static assets...")
    src_dest = os.path.join(output_base, "src")
    if os.path.exists(src_dest):
        shutil.rmtree(src_dest)
    shutil.copytree(STATIC_DIR, src_dest)
    print(f"  src/ → {src_dest}")

    # ── Step 1: Parse all tool outputs ──
    print("\n[1/4] Parsing tool outputs...")

    # Chainsaw
    chainsaw_tsv = os.path.join(input_base, f"{protein_id}-Chainsaw", f"{protein_id}_chainsaw.tsv")
    chainsaw_data = parse_chainsaw(chainsaw_tsv)
    print(f"  Chainsaw: {chainsaw_data['ndom']} domain(s), confidence={chainsaw_data['confidence']:.3f}")

    # MVGNN
    mvpgnn_csv = os.path.join(input_base, f"{protein_id}-MVGNN", f"{protein_id}-MVGNN-score.csv")
    mvpgnn_data = parse_mvpgnn(mvpgnn_csv)
    print(f"  MVGNN: {mvpgnn_data['n_residues']} residues scored, top={mvpgnn_data['top_10'][0]['residue']} ({mvpgnn_data['top_10'][0]['score']:.4f})")

    # GPSite
    gpsite_pred_dir = os.path.join(input_base, f"{protein_id}-GPSite", f"{protein_id}-all", "pred")
    gpsite_data = parse_gpsite(gpsite_pred_dir)
    print(f"  GPSite: pLDDT={gpsite_data['plddt']}, pTM={gpsite_data['ptm']}, top_binding={gpsite_data['top_bindings'][0]}")

    # Binder
    binder_dir = os.path.join(input_base, f"{protein_id}-binder")
    binder_data = parse_binder(binder_dir)
    print(f"  Binder: {binder_data['total_binders']} binders across {binder_data['n_gpus']} GPUs")

    # Nanobody (directory may use hyphen or underscore, possibly with stray quotes)
    import glob as _glob
    nanobody_candidates = _glob.glob(os.path.join(input_base, f"{protein_id}*nanobody*"))
    if not nanobody_candidates:
        raise FileNotFoundError(f"No nanobody directory found in {input_base}")
    nanobody_dir = nanobody_candidates[0]
    nanobody_data = parse_nanobody(nanobody_dir)
    print(f"  Nanobody: {nanobody_data['total_binders']} nanobodies across {nanobody_data['n_gpus']} GPUs")

    # ── Step 2: Generate PyMOL visualizations ──
    print("\n[2/4] Generating PyMOL visualizations...")

    # Base PDB for structure-level viz
    base_pdb = os.path.join(input_base, f"{protein_id}-GPSite", f"{protein_id}-all", "pdb", f"{protein_id}.pdb")
    if not os.path.exists(base_pdb):
        # Fallback to Chainsaw split PDB
        base_pdb = os.path.join(input_base, f"{protein_id}-Chainsaw", f"{protein_id}-split_folder",
                                 f"{protein_id}@{chainsaw_data['domain']['start']}-{chainsaw_data['domain']['end']}.pdb")
    print(f"  Base PDB: {base_pdb}")

    if skip_viz or not _HAS_VIZ:
        if not _HAS_VIZ:
            print("  ⏩ Skipping PyMOL visualization (PyMOL not available)")
        else:
            print("  ⏩ Skipping PyMOL visualization (--skip-viz)")
        structure_imgs = []
        gpsite_imgs = []
        tsne_imgs = []
        hotspot_imgs = []
        binder_imgs = []
        nanobody_imgs = []
    else:
        # 2a. Structure overview (6 views)
        print("  → Structure overview...")
        structure_imgs = render_structure_overview(base_pdb, chainsaw_data["domain"], img_dir, protein_id)

        # 2b. GPSite binding gradients
        print("  → GPSite binding sites...")
        gpsite_imgs = render_gpsite_binding(base_pdb, gpsite_data["per_residue"],
                                             gpsite_data["top_bindings"], img_dir)

        # 2c. GPSite t-SNE (only top 4 binding types)
        print("  → GPSite t-SNE...")
        tsne_imgs = render_gpsite_tsne(base_pdb, gpsite_data["per_residue"],
                                        [b[0] for b in gpsite_data["top_bindings"]], img_dir)

        # 2d. MVGNN hotspots
        print("  → MVGNN hotspots...")
        hotspot_imgs = render_hotspots(base_pdb, mvpgnn_data["top_20"], img_dir, protein_id)

        # 2e. Binder complexes
        print("  → Binder complexes...")
        binder_imgs = render_binder_complexes(
            binder_data.get("all_successful_dir", os.path.join(binder_dir, "all_binders")),
            binder_data["all_binders"], img_dir, design_type="binder"
        )

        # 2f. Nanobody complexes
        print("  → Nanobody complexes...")
        nanobody_imgs = render_binder_complexes(
            nanobody_data.get("all_successful_dir", os.path.join(nanobody_dir, "all_binders")),
            nanobody_data["all_binders"], img_dir, design_type="nanobody"
        )

    # ── Step 3: Prepare data files ──
    print("\n[3/4] Preparing data files...")

    # Copy base PDB
    if os.path.exists(base_pdb):
        shutil.copy2(base_pdb, os.path.join(dat_dir, f"{protein_id}.pdb"))
        print(f"  Copied {protein_id}.pdb")

    # Copy binder PDBs
    binder_pdb_dest = os.path.join(dat_dir, "all_binders")
    os.makedirs(binder_pdb_dest, exist_ok=True)
    for pdb in binder_data.get("successful_pdbs", []):
        shutil.copy2(pdb, binder_pdb_dest)
    print(f"  Copied {len(binder_data.get('successful_pdbs', []))} binder PDBs")

    # Copy nanobody PDBs
    nanobody_pdb_dest = os.path.join(dat_dir, "all_nanobodies")
    os.makedirs(nanobody_pdb_dest, exist_ok=True)
    for pdb in nanobody_data.get("successful_pdbs", []):
        shutil.copy2(pdb, nanobody_pdb_dest)
    print(f"  Copied {len(nanobody_data.get('successful_pdbs', []))} nanobody PDBs")

    # Write binders.csv
    binders_csv_path = os.path.join(dat_dir, "binders.csv")
    with open(binders_csv_path, "w", newline="") as fh:
        fieldnames = ["id", "gpu", "round", "iptm", "ptm", "plddt_binder",
                      "mutations", "seq_len", "binder_if_score", "iface_total_score",
                      "n_iface_target", "n_iface_binder", "sequence"]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for b in binder_data["all_binders"]:
            writer.writerow({
                "id": b.get("id", ""),
                "gpu": b.get("gpu", ""),
                "round": b.get("round", ""),
                "iptm": b.get("iptm", ""),
                "ptm": b.get("ptm", ""),
                "plddt_binder": b.get("plddt_binder", ""),
                "mutations": b.get("mutations", ""),
                "seq_len": b.get("seq_len", ""),
                "binder_if_score": b.get("binder_if_score", ""),
                "iface_total_score": b.get("iface_total_score", ""),
                "n_iface_target": b.get("n_iface_target", ""),
                "n_iface_binder": b.get("n_iface_binder", ""),
                "sequence": b.get("seq", ""),
            })
    print(f"  Wrote binders.csv ({binder_data['total_binders']} records)")

    # Write nanobodies.csv
    nanobodies_csv_path = os.path.join(dat_dir, "nanobodies.csv")
    with open(nanobodies_csv_path, "w", newline="") as fh:
        fieldnames = ["id", "gpu", "round", "iptm", "ptm", "plddt_binder",
                      "mutations", "seq_len", "binder_if_score", "iface_total_score",
                      "n_iface_target", "n_iface_binder", "sequence"]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for b in nanobody_data["all_binders"]:
            writer.writerow({
                "id": b.get("id", ""),
                "gpu": b.get("gpu", ""),
                "round": b.get("round", ""),
                "iptm": b.get("iptm", ""),
                "ptm": b.get("ptm", ""),
                "plddt_binder": b.get("plddt_binder", ""),
                "mutations": b.get("mutations", ""),
                "seq_len": b.get("seq_len", ""),
                "binder_if_score": b.get("binder_if_score", ""),
                "iface_total_score": b.get("iface_total_score", ""),
                "n_iface_target": b.get("n_iface_target", ""),
                "n_iface_binder": b.get("n_iface_binder", ""),
                "sequence": b.get("seq", ""),
            })
    print(f"  Wrote nanobodies.csv ({nanobody_data['total_binders']} records)")

    # Write FASTA files
    binders_fasta = os.path.join(dat_dir, "binders.fasta")
    with open(binders_fasta, "w") as fh:
        for b in binder_data["all_binders"]:
            fh.write(f">{b.get('id', '')} [{b.get('gpu', '')}] iptm={b.get('iptm', 0):.4f}\n")
            fh.write(f"{b.get('seq', '')}\n")
    print(f"  Wrote binders.fasta")

    nanobodies_fasta = os.path.join(dat_dir, "nanobodies.fasta")
    with open(nanobodies_fasta, "w") as fh:
        for b in nanobody_data["all_binders"]:
            fh.write(f">{b.get('id', '')} [{b.get('gpu', '')}] iptm={b.get('iptm', 0):.4f}\n")
            fh.write(f"{b.get('seq', '')}\n")
    print(f"  Wrote nanobodies.fasta")

    # ── Step 4: Render report ──
    print("\n[4/4] Rendering report...")

    # Setup Jinja2
    templates_dir = os.path.join(ROOT, "templates")
    env = Environment(
        loader=FileSystemLoader(templates_dir),
        autoescape=select_autoescape(["html"]),
    )
    env.filters["basename"] = basename_filter
    env.globals["max"] = max_by_attr
    env.globals["sum"] = sum_by_attr
    env.globals["check_image_exists"] = check_image_exists

    template = env.get_template("report.html.j2")

    # Pre-compute GPU summaries for template
    gpu_summary = []
    for g in binder_data["gpus"]:
        b = g["binders"]
        gpu_summary.append({
            "id": g["id"],
            "n_binders": g["n_binders"],
            "best_iptm": max(bi["iptm"] for bi in b) if b else 0,
            "avg_iptm": sum(bi["iptm"] for bi in b) / len(b) if b else 0,
            "avg_plddt": sum(bi.get("plddt_binder", 0) for bi in b) / len(b) if b else 0,
            "time_min": g["time_min"],
        })

    nb_gpu_summary = []
    for g in nanobody_data["gpus"]:
        b = g["binders"]
        nb_gpu_summary.append({
            "id": g["id"],
            "n_binders": g["n_binders"],
            "best_iptm": max(bi["iptm"] for bi in b) if b else 0,
            "avg_iptm": sum(bi["iptm"] for bi in b) / len(b) if b else 0,
            "avg_plddt": sum(bi.get("plddt_binder", 0) for bi in b) / len(b) if b else 0,
            "time_h": g["time_h"],
        })

    # Determine what images exist
    has_structure = len(structure_imgs) > 0
    has_gpsite = len(gpsite_imgs) > 0
    has_tsne = len(tsne_imgs) > 0
    has_hotspot = len(hotspot_imgs) > 0

    html = template.render(
        protein_id=protein_id,
        date=date.today().isoformat(),
        length=gpsite_data["length"],

        # Chainsaw
        chainsaw=chainsaw_data,

        # GPSite
        gpsite=gpsite_data,

        # MVGNN
        mvpgnn=mvpgnn_data,

        # Binder
        binder=binder_data,
        binder_gpus=gpu_summary,

        # Nanobody
        nanobody=nanobody_data,
        nanobody_gpus=nb_gpu_summary,

        # Image flags
        has_structure_images=has_structure,
        has_gpsite_images=has_gpsite,
        has_tsne_images=has_tsne,
        has_hotspot_images=has_hotspot,
    )

    # Write HTML
    report_path = os.path.join(output_base, "report.html")
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write(html)

    print(f"\n{'='*60}")
    print(f"✅ Report generated: {report_path}")
    print(f"   Images directory: {img_dir}")
    print(f"   Data directory:   {dat_dir}")
    print(f"{'='*60}")

    return report_path


def main():
    parser = argparse.ArgumentParser(description="Auto-Report: Protein Design Report Generator")
    parser.add_argument("--protein", required=True, help="Protein ID (e.g., zmga20ox5)")
    parser.add_argument("--input", default=None, help="Input directory (default: example/<protein>/)")
    parser.add_argument("--output", default=None, help="Output directory (default: output/<protein>/)")
    parser.add_argument("--skip-viz", action="store_true", help="Skip PyMOL image rendering (for testing)")
    args = parser.parse_args()

    generate_report(args.protein, args.input, args.output, skip_viz=args.skip_viz)


if __name__ == "__main__":
    main()

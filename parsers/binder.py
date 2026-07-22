"""
Parser for Binder design pipeline output.
Input: gpu*/final_design.csv + gpu*/round_summary.csv + gpu*/pipeline.log
"""
import csv
import os
import glob
import re
from datetime import datetime


def parse_binder(binder_dir: str) -> dict:
    """
    Parse binder design results across all GPU directories.
    """
    gpu_dirs = sorted(glob.glob(os.path.join(binder_dir, "gpu*")))
    if not gpu_dirs:
        raise FileNotFoundError(f"No GPU dirs found in: {binder_dir}")

    gpus = []
    all_binders = []
    total_gpu_time_s = 0
    gpu_times_s = []  # individual GPU wall times for half-binder calc

    for gpu_dir in gpu_dirs:
        gpu_id = int(os.path.basename(gpu_dir).replace("gpu", ""))

        # Parse final_design.csv
        final_csv = os.path.join(gpu_dir, "final_design.csv")
        binders = []
        if os.path.exists(final_csv):
            with open(final_csv, "r") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    binder = {
                        "round": row.get("round", ""),
                        "id": row.get("ID", ""),
                        "gpu": f"gpu{gpu_id}",
                        "seq": row.get("binder_seq", ""),
                        "seq_len": len(row.get("binder_seq", "")),
                        "iptm": float(row.get("iptm", 0)),
                        "ptm": float(row.get("ptm", 0)),
                        "plddt_binder": float(row.get("plddt_binder", 0)),
                        "mutations": int(row.get("mutations", 0)),
                        "time_s": float(row.get("time_s", 0)),
                    }
                    if "binder_if_score" in row and row["binder_if_score"]:
                        binder["binder_if_score"] = float(row["binder_if_score"])
                    if "iface_total_score" in row and row["iface_total_score"]:
                        binder["iface_total_score"] = float(row["iface_total_score"])
                    if "n_iface_target" in row and row["n_iface_target"]:
                        binder["n_iface_target"] = int(row["n_iface_target"])
                    if "n_iface_binder" in row and row["n_iface_binder"]:
                        binder["n_iface_binder"] = int(row["n_iface_binder"])
                    binders.append(binder)

        # Parse round_summary.csv
        round_csv = os.path.join(gpu_dir, "round_summary.csv")
        rounds = []
        if os.path.exists(round_csv):
            with open(round_csv, "r") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    rounds.append({
                        "round": int(row.get("round", 0)),
                        "seed": int(row.get("seed", 0)),
                        "n_gen": int(row.get("n_gen", 0)),
                        "n_pass_final": int(row.get("n_pass_final", 0)),
                        "cumul": int(row.get("cumul", 0)),
                    })

        # Parse time from pipeline.log
        gpu_time_s = 0
        log_path = os.path.join(gpu_dir, "pipeline.log")
        if os.path.exists(log_path):
            with open(log_path, "r") as fh:
                content = fh.read()
                m = re.search(r"Done:\s*\d+/\d+\s+successes in (\d+)s", content)
                if m:
                    gpu_time_s = int(m.group(1))

        total_gpu_time_s += gpu_time_s
        gpu_times_s.append(gpu_time_s)

        gpu_entry = {
            "id": gpu_id,
            "binders": binders,
            "n_binders": len(binders),
            "rounds": rounds,
            "total_time_s": gpu_time_s,
            "time_min": round(gpu_time_s / 60, 1),
        }
        gpus.append(gpu_entry)
        all_binders.extend(binders)

    # Timing: prefer batch_test.log for precise wall-clock, fall back to per-GPU estimation
    from .batch_timing import parse_batch_timing
    batch_log = os.path.join(binder_dir, "batch_test.log")
    # Derive protein label from dir name: e.g., zmga20ox5-binder → zmga20ox5_40toend
    dir_basename = os.path.basename(binder_dir.rstrip("/"))
    protein_label = dir_basename.replace("-binder", "_40toend").replace("_binder", "_40toend")
    batch_timing = parse_batch_timing(batch_log, protein_label)

    if batch_timing:
        wall_clock_h = batch_timing["wall_clock_h"]
        half_binders_h = batch_timing["half_binders_h"]
    else:
        # Fallback: max GPU time as wall-clock estimate
        wall_clock_h = round(max(gpu_times_s) / 3600, 2) if gpu_times_s else 0
        sorted_times = sorted(gpu_times_s)
        half_idx = max(0, len(sorted_times) // 2 - 1)
        half_binders_h = round(sorted_times[half_idx] / 3600, 2) if len(sorted_times) >= 4 else wall_clock_h

    # Best binder overall (by iptm)
    best = max(all_binders, key=lambda b: b["iptm"]) if all_binders else None

    # Compute aggregate stats
    avg_iptm = sum(b["iptm"] for b in all_binders) / len(all_binders) if all_binders else 0
    avg_ptm = sum(b["ptm"] for b in all_binders) / len(all_binders) if all_binders else 0
    avg_plddt = sum(b.get("plddt_binder", 0) for b in all_binders) / len(all_binders) if all_binders else 0

    all_successful_dir = os.path.join(binder_dir, "all_binders")
    successful_pdbs = []
    if os.path.exists(all_successful_dir):
        successful_pdbs = sorted(glob.glob(os.path.join(all_successful_dir, "*.pdb")))

    return {
        "total_binders": len(all_binders),
        "n_gpus": len(gpus),
        "gpus": sorted(gpus, key=lambda g: g["id"]),
        "all_binders": sorted(all_binders, key=lambda b: b["iptm"], reverse=True),
        "best_binder": best,
        "avg_iptm": round(avg_iptm, 4),
        "avg_ptm": round(avg_ptm, 4),
        "avg_plddt": round(avg_plddt, 4),
        # Timing
        "total_gpu_time_h": round(total_gpu_time_s / 3600, 2),
        "wall_clock_h": wall_clock_h,
        "half_binders_h": half_binders_h,
        "successful_pdbs": successful_pdbs,
        "all_successful_dir": all_successful_dir,
        "threshold": "iptm > 0.6",
    }

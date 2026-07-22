"""
Parser for Nanobody design pipeline output.
Input: results.json + gpu*/final_design.csv + run.log
"""
import csv
import json
import os
import glob
import re
from datetime import datetime


def _parse_run_log(log_path: str) -> dict:
    """
    Parse run.log to extract wall-clock and half-binder timing.
    Returns {wall_clock_h, half_binders_h} or empty dict.
    """
    if not os.path.exists(log_path):
        return {}

    launch_dt = None
    gpu_times = []  # (gpu_id, completion_dt)

    with open(log_path, "r") as fh:
        for line in fh:
            # Stop at COMPLETE line to avoid matching summary repeats
            if "COMPLETE:" in line:
                break

            # Launch line: [2026-07-05 08:34:04]   GPU 0: launched
            m_launch = re.match(r"\[(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\]\s+GPU\s+(\d+):\s+launched", line)
            if m_launch:
                if launch_dt is None:
                    launch_dt = datetime.strptime(m_launch.group(1), "%Y-%m-%d %H:%M:%S")
                continue

            # Completion line: [2026-07-05 09:05:54]   GPU 7: PASS | 0.5h | rounds=1 | binders=2
            m_done = re.match(
                r"\[(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\]\s+GPU\s+(\d+):\s+PASS", line
            )
            if m_done:
                dt = datetime.strptime(m_done.group(1), "%Y-%m-%d %H:%M:%S")
                gpu_id = int(m_done.group(2))
                # Only count first occurrence of each GPU's completion
                if gpu_id not in [g[0] for g in gpu_times]:
                    gpu_times.append((gpu_id, dt))

    if launch_dt is None or not gpu_times:
        return {}

    # Sort GPUs by completion time
    gpu_times_sorted = sorted(gpu_times, key=lambda x: x[1])

    # Wall clock = last GPU finish - launch
    wall_clock_h = (gpu_times_sorted[-1][1] - launch_dt).total_seconds() / 3600

    # Half = 8 binders / 16 total → 4 GPUs completed (each GPU produces 2)
    # With 8 GPUs (0-indexed), half = index 3 (4th GPU)
    half_idx = max(0, len(gpu_times_sorted) // 2 - 1)
    half_binders_h = (gpu_times_sorted[half_idx][1] - launch_dt).total_seconds() / 3600

    return {
        "wall_clock_h": round(wall_clock_h, 2),
        "half_binders_h": round(half_binders_h, 2),
    }


def parse_nanobody(nanobody_dir: str) -> dict:
    """
    Parse nanobody design results across all GPU directories.
    """
    # Parse results.json
    results_json = os.path.join(nanobody_dir, "results.json")
    if not os.path.exists(results_json):
        raise FileNotFoundError(f"Nanobody results.json not found: {results_json}")

    with open(results_json, "r") as fh:
        meta = json.load(fh)

    gpu_dirs = sorted(glob.glob(os.path.join(nanobody_dir, "gpu*")))
    gpus = []
    all_binders = []

    for gpu_dir in gpu_dirs:
        gpu_id = int(os.path.basename(gpu_dir).replace("gpu", ""))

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
                    binders.append(binder)

        gpu_meta = next((g for g in meta.get("gpus", []) if g.get("gpu") == gpu_id), {})

        gpu_entry = {
            "id": gpu_id,
            "binders": binders,
            "n_binders": len(binders),
            "time_h": gpu_meta.get("time_h", 0),
            "rounds": gpu_meta.get("rounds", 0),
            "ok": gpu_meta.get("ok", False),
        }
        gpus.append(gpu_entry)
        all_binders.extend(binders)

    best = max(all_binders, key=lambda b: b["iptm"]) if all_binders else None

    avg_iptm = sum(b["iptm"] for b in all_binders) / len(all_binders) if all_binders else 0
    avg_ptm = sum(b["ptm"] for b in all_binders) / len(all_binders) if all_binders else 0
    avg_plddt = sum(b.get("plddt_binder", 0) for b in all_binders) / len(all_binders) if all_binders else 0

    # Timing: prefer batch_test.log for precise wall-clock, fall back to run.log
    from .batch_timing import parse_batch_timing
    batch_log = os.path.join(nanobody_dir, "batch_test.log")
    dir_basename = os.path.basename(nanobody_dir.rstrip("/"))
    protein_label = dir_basename.replace("-nanobody", "_100toend").replace("_nanobody", "_100toend")
    batch_timing = parse_batch_timing(batch_log, protein_label)

    if batch_timing:
        timing = batch_timing
    else:
        log_path = os.path.join(nanobody_dir, "run.log")
        timing = _parse_run_log(log_path)

    all_binders_dir = os.path.join(nanobody_dir, "all_binders")
    successful_pdbs = []
    if os.path.exists(all_binders_dir):
        successful_pdbs = sorted(glob.glob(os.path.join(all_binders_dir, "*.pdb")))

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
        "total_gpu_time_h": meta.get("time_h", 0),
        "wall_clock_h": timing.get("wall_clock_h", meta.get("time_h", 0)),
        "half_binders_h": timing.get("half_binders_h", 0),
        "binder_len": meta.get("binder_len", 0),
        "target": meta.get("target", ""),
        "successful_pdbs": successful_pdbs,
        "all_successful_dir": all_binders_dir,
        "threshold": "iptm > 0.6",
    }

# 项目入口，命令行调度
import argparse
import os
from utils.file_loader import extract_and_prepare_structures
from renderer.structure import render_models_from_folder
from renderer.alignment import align_structures
from renderer.docking import visualize_global_docking
from renderer.gpsite import (render_gpsite_gradient, run_tsne_for_prefix, render_gpsite_multi_binding_gradients,
                             draw_tsne_from_txt)


def get_prefix(prefix):
    input_dir = f"data/{prefix}/001pdb"
    # 解压并准备结构
    pdb_files = extract_and_prepare_structures(input_dir)
    return pdb_files


def render_structure(prefix, pdb_files):
    """
    主函数，解压并渲染结构文件。
    """
    # 渲染输出 PNG 和 PSE
    output_dir = f"output/{prefix}/001pdb"
    os.makedirs(output_dir, exist_ok=True)
    render_models_from_folder(pdb_files, output_dir)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prefix", required=True, help="如 ZmGID1")
    args = parser.parse_args()

    prefix = args.prefix

    # pdb_files = get_prefix(prefix)
    #
    # render_structure(prefix, pdb_files)
    #
    # align_structures(prefix, pdb_files)
    #
    # visualize_global_docking(prefix)
    #
    # render_gpsite_gradient(prefix)
    # run_tsne_for_prefix(prefix)
    #
    # render_gpsite_multi_binding_gradients(prefix)
    draw_tsne_from_txt(prefix)


if __name__ == "__main__":
    main()


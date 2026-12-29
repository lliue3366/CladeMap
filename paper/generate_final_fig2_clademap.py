#!/usr/bin/env python3
"""Reproduce the selected final CladeMap Fig. 2 panels a-g.

Outputs are transparent vector PDF/SVG files. The source notebook is read-only.
"""
from __future__ import annotations

import argparse, contextlib, hashlib, json, os, pickle, sys
from pathlib import Path

PYTHON = "/home/lx/.conda/envs/new_via/bin/python"
if Path(sys.executable).resolve() != Path(PYTHON).resolve():
    os.execv(PYTHON, [PYTHON, *sys.argv])

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-fig2-final")
os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba-fig2-final")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/cache-fig2-final")

import joblib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.spatial import Delaunay
from shapely.geometry import MultiPoint
from shapely.ops import polygonize, unary_union

ROOT = Path("/home4/lx/all_wt_data")
NOTEBOOK = ROOT / "stavia/neuro_adata_stavia.ipynb"
EXPECTED_SHA256 = "f63d704bd5181616d043b0fa4eb904eade36e5216de2997fea4eee7ebb1d3edb"
ADATA = ROOT / "childhood_data/final_merged_rna_adata/neuro_all_wt_adata_final.h5ad"
VIA_OBJECT = ROOT / "stavia/v0.joblib"
MAPPING = ROOT / "stavia/mapping_plot_data"
DEFAULT_OUT = Path("/home4/lx/pbt_emb_ori_resluts/fig2_clademap/reproduced_final")
COLORS = {"G1":"red", "G3":"blue", "G5":"purple", "G6":"brown",
          "G8":"cyan", "G9":"yellow", "G10":"magenta"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_pickle(name):
    with open(MAPPING / name, "rb") as f:
        return pickle.load(f)


def clean(source):
    return "\n".join(
        line for line in source.splitlines()
        if not line.lstrip().startswith(("!", "%"))
        and "share_edge_milestone_paths_plot.png" not in line
    )


def execute(source, index, namespace):
    with open(os.devnull, "w") as sink, contextlib.redirect_stdout(sink):
        exec(compile(clean(source), f"notebook-cell-{index}", "exec"), namespace)


def save_vector(fig, out, stem, borderless):
    if borderless:
        for ax in fig.axes:
            ax.set_title(""); ax.set_xlabel(""); ax.set_ylabel("")
            ax.grid(False); ax.set_axis_off()
    fig.patch.set_visible(False); fig.patch.set_alpha(0)
    for ax in fig.axes:
        ax.patch.set_visible(False); ax.patch.set_alpha(0)
    for artist in fig.findobj():
        setter = getattr(artist, "set_rasterized", None)
        if setter:
            try: setter(False)
            except (TypeError, AttributeError): pass
    for ext in ("pdf", "svg"):
        fig.savefig(out / f"{stem}.{ext}", transparent=True,
                    bbox_inches="tight", pad_inches=.04,
                    facecolor="none", edgecolor="none")


def alpha_shape(points, alpha=.28):
    if len(points) < 3:
        return MultiPoint(list(points)).convex_hull
    tri, edges = Delaunay(points), set()
    for ia, ib, ic in tri.simplices:
        pa, pb, pc = points[ia], points[ib], points[ic]
        a, b, c = np.linalg.norm(pb-pa), np.linalg.norm(pc-pb), np.linalg.norm(pa-pc)
        s = (a+b+c)/2
        area = max(np.sqrt(s*(s-a)*(s-b)*(s-c)), 1e-10)
        if a*b*c/(4*area) < 1/alpha:
            edges.update([(ia,ib), (ib,ic), (ic,ia)])
    return unary_union(list(polygonize(
        [(tuple(points[i]), tuple(points[j])) for i,j in edges]
    )))


def generate_g(out):
    node_xy = load_pickle("update_nodeid_to_coords.pkl")
    paths = load_pickle("all_paths.pkl")
    groups = load_pickle("group_data.pkl")
    fig = plt.figure(figsize=(10,8)); ax = fig.add_axes([.02,.02,.76,.96])
    for _,_,path in paths:
        if path is not None:
            xy = [node_xy[n] for n in path]
            ax.plot([p[0] for p in xy], [p[1] for p in xy],
                    color="brown", linewidth=1.5, alpha=.5)
    for group,(coords,nodes) in groups.items():
        coords = np.asarray(coords); shape = alpha_shape(coords)
        for node,(x,y) in zip(nodes,coords):
            ax.text(x,y,str(node),fontsize=8,color=COLORS[group],ha="center",va="center")
        ax.scatter(coords[:,0],coords[:,1],s=5,color=COLORS[group])
        geometries = [shape] if shape.geom_type == "Polygon" else list(shape.geoms) if shape.geom_type == "MultiPolygon" else []
        for geometry in geometries:
            x,y = geometry.exterior.xy
            ax.plot(x,y,color=COLORS[group],linewidth=2,alpha=.8)
    handles = [Line2D([0],[0],marker="o",linestyle="none",markersize=10,
                      markerfacecolor=c,markeredgecolor=c,label=g)
               for g,c in COLORS.items()]
    ax.legend(handles=handles,loc="upper left",bbox_to_anchor=(1.02,1),
              fontsize=16,frameon=False,handletextpad=.5,labelspacing=.35,borderaxespad=0)
    ax.set_aspect("equal")
    save_vector(fig,out,"Fig2g_Alpha_shape_clades_final",True)
    plt.close(fig)


def generate_a_to_f(out, stop_after_b=False):
    nb = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    ns = {"__name__":"__main__"}
    skip = {1,8,10,14,55,67,68,69,99}
    for i,cell in enumerate(nb["cells"][:67]):
        if cell.get("cell_type") != "code" or i in skip:
            continue
        if i == 31: plt.figure(figsize=(8,6))
        if i == 52: plt.figure(figsize=(8,8))
        source = "".join(cell.get("source",[]))
        if i == 2:
            source = source.replace(
                "/home4/lx/all_wt_data/childhood_data/neuro_all_wt_adata_final.h5ad",
                str(ADATA))
        if i == 11:
            source = source.replace("text_labels=True", "text_labels=False")
        execute(source,i,ns)
        if i == 7:
            adata = ns["neuro_adata"]
            ns["celltype_label"] = adata.obs["celltype"].tolist()
            ns["stage_label"] = adata.obs["age_group"].tolist()
            ns["root_user"] = ["neuroepithelial"]
            ns["v0"] = joblib.load(VIA_OBJECT)
        if i == 3:
            save_vector(plt.gcf(),out,"Fig2a_UMAP_final",True)
        if i == 11:
            fig = ns["fig"]
            milestone_types = load_pickle("milestone_to_celltype.pkl")
            milestone_df = ns["v0"].hammerbundle_milestone_dict["milestone_embedding"]
            label_xy = {}
            for milestone,row in milestone_df.iterrows():
                label = milestone_types.get(milestone)
                if label is not None:
                    label_xy.setdefault(label,[]).append((row["x"],row["y"]))
            for label,xy in label_xy.items():
                x,y = np.median(np.asarray(xy),axis=0)
                # The atlas canvas is 35x25 inches. 52 pt regular weight gives
                # the same visual text size as the UMAP legend after both
                # panels are scaled to equal height in the workflow.
                fig.axes[0].text(x,y,label,fontsize=52,fontweight="normal",
                                 ha="center",va="center",color="#202020")
            for ax in fig.axes: ax.tick_params(labelsize=32)
            save_vector(fig,out,"Fig2b_Atlas_view_final",False)
            if stop_after_b:
                return
        if i == 31:
            save_vector(plt.gcf(),out,"Fig2c_Rebuilt_pathway_final",True)
        if i == 52:
            save_vector(plt.gcf(),out,"Fig2d_Shortest_paths_final",True)
        if i == 61:
            grid = ns["g"]
            for j,label in enumerate(grid.ax_heatmap.get_xticklabels()):
                label.set_visible(j%10 == 0); label.set_fontsize(12)
            for j,label in enumerate(grid.ax_heatmap.get_yticklabels()):
                label.set_visible(j%10 == 0); label.set_fontsize(12)
            if getattr(grid,"cax",None) is not None:
                grid.cax.tick_params(labelsize=12)
            save_vector(grid.fig,out,"Fig2e_Jaccard_heatmap_final",False)
        if i == 66:
            ns["milestones_150"] = list(ns["milestone_df"].index)
            ns["fig"] = plt.figure(figsize=(8,8))
            fsource = "".join(nb["cells"][69]["source"])
            fsource = fsource.replace("fig.set_size_inches(150,150)","fig.set_size_inches(8,8)")
            fsource = fsource.replace("fontsize=4","fontsize=8").replace("linewidth=1.5","linewidth=2.0")
            execute(fsource,69,ns)
            save_vector(plt.gcf(),out,"Fig2f_Shared_path_tree_final",True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir",type=Path,default=DEFAULT_OUT)
    parser.add_argument("--allow-notebook-mismatch",action="store_true")
    parser.add_argument("--stop-after-b",action="store_true",
                        help="Regenerate only panels a and b, then exit")
    args = parser.parse_args()
    if not args.allow_notebook_mismatch and sha256(NOTEBOOK) != EXPECTED_SHA256:
        raise RuntimeError("Notebook checksum mismatch; pass --allow-notebook-mismatch to proceed")
    args.output_dir.mkdir(parents=True,exist_ok=True)
    generate_a_to_f(args.output_dir, stop_after_b=args.stop_after_b)
    if not args.stop_after_b:
        generate_g(args.output_dir)
    manifest = {"source_notebook":str(NOTEBOOK),"source_sha256":sha256(NOTEBOOK),
                "output_directory":str(args.output_dir),"formats":["pdf","svg"],
                "settings":"b/e/f readable labels; g legend outside; a/c/d/f/g borderless"}
    (args.output_dir/"generation_manifest.json").write_text(
        json.dumps(manifest,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__": main()

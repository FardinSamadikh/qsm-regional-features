"""Render one brain-masked slice from the QSM consensus v0.2.1 Siemens example."""
import argparse
import csv
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import nibabel as nib
import numpy as np
from scipy.io import loadmat


ROOT = Path("QSM_Consensus_Paper_Example_Data_Result_Code")
GRE = Path("derivatives/SEPIA/SIEMENS/Monopolar/GRE")
PIPE = GRE / "Pipeline_FANSI"
PREFIX = "sub-001_ses-SIEMENS_acq-Monopolar_"
FILES = {
    "header": GRE / "sepia_header.mat",
    "magnitude": GRE / (PREFIX + "part-mag_GRE.nii.gz"),
    "phase": PIPE / (PREFIX + "part-phase_rad.nii.gz"),
    "total": PIPE / (PREFIX + "fieldmap.nii.gz"),
    "local": PIPE / (PREFIX + "localfield.nii.gz"),
    "qsm": PIPE / (PREFIX + "Chimap.nii.gz"),
    "brain": PIPE / (PREFIX + "mask_brain.nii.gz"),
    "support": PIPE / (PREFIX + "mask_QSM.nii.gz"),
}
SLICE = 68
CREDIT = "Adapted from Chan, Marques, Spincemaille & Wang · doi:10.5281/zenodo.7795492 · CC BY 4.0"


@contextmanager
def locate(source):
    if source.is_file():
        with ZipFile(source) as archive, TemporaryDirectory() as temp:
            paths = {}
            for key, relative in FILES.items():
                path = Path(temp) / relative.name
                with archive.open((ROOT / relative).as_posix()) as src, path.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
                paths[key] = path
            yield paths
    else:
        for root, layout in ((source / ROOT, "nested"), (source, "nested"), (source, "flat")):
            paths = {k: root / (v if layout == "nested" else v.name) for k,v in FILES.items()}
            if all(p.is_file() for p in paths.values()):
                yield paths
                return
        raise FileNotFoundError("Expected the v0.2.1 ZIP, its extracted tree, or the eight listed files together")


def read_slice(paths):
    hdr = loadmat(paths["header"], squeeze_me=True)
    echoes = np.asarray(hdr["TE"]) * 1000
    if len(echoes) != 5 or float(hdr["B0"]) != 3:
        raise ValueError("Expected the five-echo, 3 T acquisition")
    ref = nib.load(paths["brain"])
    if nib.aff2axcodes(ref.affine) != ("R","A","S") or not np.allclose(ref.header.get_zooms(), 1):
        raise ValueError("Expected the native RAS grid in the consensus example")
    arrays = {}
    for key,path in paths.items():
        if key == "header":
            continue
        image = nib.load(path)
        if image.shape[:3] != ref.shape or not np.allclose(image.affine, ref.affine, atol=1e-4):
            raise ValueError(f"Misaligned volume: {path.name}")
        if key in ("magnitude","phase"):
            if image.shape[3:] != (len(echoes),):
                raise ValueError("Expected echo as the fourth dimension")
            arrays[key] = [np.asarray(image.dataobj[:,:,SLICE,e], dtype=float) for e in (0,4)]
        else:
            arrays[key] = np.asarray(image.dataobj[:,:,SLICE], dtype=float)
    for key in ("brain","support"):
        if not np.isin(arrays[key], [0,1]).all():
            raise ValueError("Expected a binary mask")
        arrays[key] = arrays[key].astype(bool)
    return echoes[[0,4]], arrays


def render(echoes, maps, output):
    output.mkdir(exist_ok=True, parents=True)
    brain, support = maps["brain"], maps["support"]
    if not support.any() or np.any(support & ~brain):
        raise ValueError("Unexpected QSM support")
    xx,yy = np.where(brain)
    crop = np.s_[max(0,xx.min()-5):xx.max()+6, max(0,yy.min()-5):yy.max()+6]
    background = "#162027"
    def panel(ax, array, mask, cmap, limits, title):
        data = np.ma.array(array, mask=~mask)[crop].T
        colors = matplotlib.colormaps[cmap].with_extremes(bad=background)
        im = ax.imshow(data, origin="lower", cmap=colors, vmin=limits[0], vmax=limits[1],
                       interpolation="nearest")
        ax.set_axis_off()
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=5)
        return im

    def bar(fig, image, ax, label, ticks, ticklabels=None):
        c = fig.colorbar(image, ax=ax, shrink=.85, fraction=.05, pad=.025, ticks=ticks)
        c.set_label(label, fontsize=9)
        c.ax.tick_params(labelsize=8)
        if ticklabels: c.set_ticklabels(ticklabels)

    def sheet(title):
        fig, axes = plt.subplots(2,2,figsize=(8.2,8.0))
        fig.subplots_adjust(left=.075,right=.945,bottom=.105,top=.85,hspace=.22,wspace=.23)
        fig.text(.075,.95,title,fontsize=20,weight="bold",color="#173a42")
        fig.text(.075,.905,"Acquired 3 T Siemens GRE  ·  native axial slice 68  ·  patient right on image right",
                 fontsize=10,color="#425f66")
        fig.text(.075,.037,CREDIT,fontsize=8.5,color="#425f66")
        return fig,axes

    fig, axes = sheet("Magnitude and wrapped phase across echoes")
    for col, te in enumerate(echoes):
        im = panel(axes[0,col], maps["magnitude"][col], brain, "gray", (0,700), f"Magnitude · TE {te:.2f} ms")
        bar(fig, im, axes[0,col], "Intensity (a.u.)", [0,350,700])
        im = panel(axes[1,col], maps["phase"][col], brain,"twilight_shifted",
                   (-np.pi,np.pi),f"Wrapped phase · TE {te:.2f} ms")
        bar(fig, im, axes[1,col], "Phase (rad)", [-np.pi,0,np.pi], ["−π","0","+π"])
    fig.savefig(output/"echoes.png",dpi=150,facecolor="white")
    plt.close(fig)

    fig, axes = sheet("From total field to tissue susceptibility")
    for ax, (key,mask,limits,title,label) in zip(axes.flat, (
        ("total",brain,(-40,40),"Total frequency shift","Hz"),
        ("local",support,(-6,6),"Local tissue field","Hz"),
        ("qsm",support,(-.12,.12),"FANSI susceptibility","ppm"),
    )):
        im = panel(ax,maps[key],mask,"RdBu_r",limits,title)
        bar(fig,im,ax,label,[limits[0],0,limits[1]])
    ax = axes[1,1]
    panel(ax,maps["magnitude"][0],brain,"gray",(0,700),"Brain and inversion masks")
    for mask,color in ((brain,"#70d9f1"), (support,"#ffc553")):
        ax.contour(mask[crop].T.astype(float),levels=[.5],colors=[color],linewidths=.8)
    ax.legend(handles=[Line2D([0],[0],color="#70d9f1",label="Brain"),
                       Line2D([0],[0],color="#ffc553",label="QSM")],
              ncol=2,loc="lower center",fontsize=8,frameon=True,facecolor=background,
              edgecolor="none",labelcolor="white",columnspacing=.7,handlelength=1)
    fig.savefig(output/"reconstruction.png",dpi=150,facecolor="white")
    plt.close(fig)

    rows = [("magnitude_echo_1", maps["magnitude"][0], brain, "brain", "a.u."),
            ("magnitude_echo_5", maps["magnitude"][1], brain, "brain", "a.u."),
            ("total_field", maps["total"],brain,"brain","Hz"),
            ("local_field", maps["local"],support,"QSM","Hz"),
            ("FANSI_QSM",maps["qsm"],support,"QSM","ppm")]
    with (output/"slice-statistics.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["image","slice_z_zero_based","mask","voxels","unit","p02","median","p98"])
        for name,data,mask,label,unit in rows:
            if not np.isfinite(data[mask]).all():
                raise ValueError(f"Nonfinite input in {name}")
            writer.writerow([name,SLICE,label,mask.sum(),unit,
                             *[f"{v:.6g}" for v in np.percentile(data[mask],[2,50,98])]])


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,help="Official Data_Result_Code ZIP, extracted tree, or flat input directory")
    parser.add_argument("--output",type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    with locate(args.source) as files:
        ts, arrays = read_slice(files)
    render(ts, arrays, args.output)

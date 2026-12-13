"""Display the acquired source maps on a native axial slice and summarize the eligible voxels."""
import argparse
import csv
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

from run import DISPLAY_Z, SLAB_Z


def read_slice(path, local_z):
    img = nib.load(path)
    return np.asarray(img.dataobj[:, :, local_z], dtype=np.float64)



def render(work, output):
    output.mkdir(parents=True, exist_ok=True)
    receipt = json.loads((work/"run.json").read_text())
    z = DISPLAY_Z - SLAB_Z.start
    data = {key: read_slice(work / "prediction" / (key + ".nii.gz"), z)
            for key in ("para", "dia_magnitude", "net", "qsmnetme")}
    data["R2star"] = read_slice(work / "R2star.nii.gz", z)
    data["local_Hz"] = read_slice(work / "localfield_ppm.nii.gz", z) * (receipt["center_frequency_Hz"] * 1e-6)
    mask = read_slice(work / "mask.nii.gz", z).astype(bool)
    if not np.allclose(data["net"], data["para"] - data["dia_magnitude"], rtol=0, atol=2e-6):
        raise ValueError("Sign check failed on displayed slice")
    bounds = np.array(np.where(mask))
    crop = tuple(slice(max(0,lo-3),min(n,hi+4)) for lo,hi,n in zip(bounds.min(1),bounds.max(1),mask.shape))
    credit = "Chan, Marques, Spincemaille & Wang · doi:10.5281/zenodo.7795492 · CC BY 4.0"
    specs = [("local_Hz","Published local field","Hz","RdBu_r",-6,6,1),
             ("R2star","Fitted R₂*","s⁻¹","viridis",0,70,1),
             ("qsmnetme","QSMnetME estimate","ppb","RdBu_r",-120,120,1000),
             ("para","Paramagnetic estimate","ppb","magma",0,120,1000),
             ("dia_magnitude","Diamagnetic magnitude","ppb","magma",0,120,1000),
             ("net","Signed source difference","ppb","RdBu_r",-120,120,1000)]
    fig, axes = plt.subplots(2,3,figsize=(10.5,8.5))
    fig.subplots_adjust(left=.038,right=.965,top=.865,bottom=.095,wspace=.16,hspace=.34)
    fig.text(.042,.962,"Susceptibility source estimates from an acquired scan",fontsize=19,
             weight="bold", color="#193541",va="top")
    fig.text(.043,.908,"3 T GRE  •  Native axial slice 68  •  64-slice inference slab  •  Right on image right",
             fontsize=10.5,color="#4f646b")
    rows = []
    for ax,(key,title,unit,cmap,low,high,scale) in zip(axes.ravel(),specs):
        values = scale*data[key]
        view = np.ma.masked_where(~mask[crop].T,values[crop].T)
        pal = plt.get_cmap(cmap).copy()
        pal.set_bad("#151b20")
        im = ax.imshow(view,origin="lower",interpolation="nearest",cmap=pal,vmin=low,vmax=high)
        ax.set_title(title,fontsize=11.5,weight="bold",color="#193541",pad=6)
        ax.set_axis_off()
        bar=fig.colorbar(im,ax=ax,orientation="horizontal",fraction=.044,pad=.033,
                         aspect=35,ticks=[low,(low+high)/2,high])
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=8,length=0,pad=2)
        bar.set_label(unit,size=9,labelpad=1)
        values = values[mask]
        rows.append([key,unit,len(values), *np.percentile(values,[2,50,98])])
    fig.text(.043,.045,"Models use the local field and R₂*. QSMnetME supplies a channel to χ-sepnet. Both source panels use the same scale.",
             size=9.5,color="#304b55")
    fig.text(.043,.018,credit,size=8,color="#50646b")
    fig.savefig(output/"acquired-sources.png",dpi=162,facecolor="white")
    plt.close(fig)
    with (output / "slice-values.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["map", "unit", "voxels", "p02", "median", "p98"])
        writer.writerows(rows)
    shutil.copyfile(work/"run.json",output/"provenance.json")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    render(args.work,args.output)

"""Display the shared native axial slice and quantify sensitivity to through-plane context."""
import argparse
import csv
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import nibabel as nib
import numpy as np

from run import DISPLAY_Z, INPLANE, SLABS


def read_slice(path, local_z):
    img = nib.load(path)
    return np.asarray(img.dataobj[:, :, local_z], dtype=np.float64)



def sampling_windows(data, output, credit):
    # Array coordinates stay native. The slab starts at native y = 24.
    sites = [("W1",62,116,"#51d5eb"),("W2",110,116,"#ffbd5c")]
    radius = 9
    mask = data["mask"]
    ix, iy = np.indices(mask.shape)
    iy = iy + INPLANE[1].start
    records = []
    fig = plt.figure(figsize=(9.8,4.9))
    fig.text(.055,.94,"Two sampling windows on the acquired slice",size=19,color="#193541",weight="bold")
    fig.text(.055,.875,"Native slice 68  •  9 mm radius in the axial plane  •  Measurements on eligible voxels",size=10,color="#4f646b")
    left = fig.add_axes([.055,.17,.37,.63])
    shown = np.ma.masked_where(~mask.T, data["R2star"].T)
    cm = plt.get_cmap("gray").copy()
    cm.set_bad("#182127")
    left.imshow(shown, cmap=cm, vmin=0, vmax=60, origin="lower", interpolation="nearest",
                extent=[-.5, mask.shape[0]-.5, INPLANE[1].start-.5, INPLANE[1].stop-.5])
    left.set(xlim=(7.5,163.5),ylim=(35.5,199.5))
    left.set_axis_off()
    right = fig.add_axes([.49,.21,.47,.54]); right.axis("off")
    right.text(0,1.04,"Common-support means",weight="bold",size=13,color="#193541",transform=right.transAxes)
    for i,(name,x,y,color) in enumerate(sites):
        nominal = (ix-x)**2 + (iy-y)**2 <= radius**2
        eligible = nominal & mask
        left.add_patch(Circle((x,y), radius, fill=False, color=color, linewidth=1.8))
        left.text(x,y+radius+1,name,color=color,ha="center",va="bottom",weight="bold",size=10,
                  bbox=dict(facecolor="#14222b",edgecolor="none",pad=1))
        n,valid=int(nominal.sum()),int(eligible.sum())
        if n!=253 or not valid:
            raise ValueError("Unexpected planar sampling window coverage")
        values=[float(np.mean(data[k][eligible])*1000) for k in ("para","dia_magnitude","net")]
        if not np.isclose(values[0]-values[1],values[2],atol=0.001):
            raise ValueError("Regional source mean violates the net convention")
        records.append([name,x,y,DISPLAY_Z,radius,n,valid,100*valid/n,*values])
        base=.78-i*.45
        right.text(0,base,f"{name}   ({x}, {y})",weight="bold",size=13,color="#193541",transform=right.transAxes)
        right.text(.99,base,f"{valid}/{n} voxels",size=10,ha="right",color="#4f646b",transform=right.transAxes)
        right.text(0,base-.18,f"Para  {values[0]:.1f}     Dia. magnitude  {values[1]:.1f}     Net  {values[2]:+.1f} ppb",
                   size=10, color="#193541",transform=right.transAxes)
    fig.text(.055,.10,"Circles mark geometric windows on the fitted R₂* map. Dark holes exclude voxels failing input QC.",size=9,color="#354e58")
    fig.text(.055,.045,credit,size=8,color="#50646b")
    fig.savefig(output/"sampling-windows.png",dpi=162,facecolor="white")
    plt.close(fig)
    with (output/"sampling-windows.csv").open("w",newline="") as handle:
        writer=csv.writer(handle)
        writer.writerow(["window","center_x_native","center_y_native","z_native","radius_voxels",
                         "nominal_voxels_2d","eligible_voxels_2d","coverage_pct","mean_para_ppb",
                         "mean_dia_magnitude_ppb","mean_net_ppb"])
        writer.writerows(records)


def context_figure(slices, crop, output, credit):
    wide, small = slices["wide"], slices["narrow"]
    mask = wide["mask"]
    fig, axes = plt.subplots(1, 2, figsize=(8.6,5.35))
    fig.subplots_adjust(left=.07, right=.93, bottom=.20, top=.77, wspace=.18)
    fig.text(.06,.94,"Sensitivity to available through-plane context",size=17,weight="bold",color="#193541")
    fig.text(.06,.875,"Absolute difference on native slice 68  •  64-slice versus 48-slice inference slabs",
             size=10,color="#4f646b")
    cmap = plt.get_cmap("cividis").copy()
    cmap.set_bad("#182127")
    for ax,(key,title) in zip(axes, [("para","Paramagnetic"),("dia_magnitude","Diamagnetic magnitude")]):
        diff = 1000*np.abs(wide[key]-small[key])
        shown = np.ma.masked_where(~mask[crop].T, diff[crop].T)
        im = ax.imshow(shown, origin="lower", interpolation="nearest", cmap=cmap, vmin=0, vmax=8)
        ax.set_axis_off()
        ax.set_title(title,color="#193541",fontsize=12,weight="bold",pad=5)
        ax.text(.5,-.035,f"MAE {diff[mask].mean():.2f} ppb   ·   95th pct. {np.percentile(diff[mask],95):.2f} ppb",
                transform=ax.transAxes,ha="center",va="top",color="#193541",size=9)
    cb=fig.colorbar(im,cax=fig.add_axes([.32,.103,.36,.018]),orientation="horizontal",
                    ticks=[0,2,4,6,8],extend="max")
    cb.ax.tick_params(length=0,labelsize=8,pad=1)
    cb.set_label("Absolute change in source estimate (ppb)",size=9,labelpad=1)
    fig.text(.06,.016,credit,size=7.8,color="#546a70")
    fig.savefig(output/"context-sensitivity.png",dpi=162,facecolor="white")
    plt.close(fig)


def render(work, output):
    output.mkdir(parents=True, exist_ok=True)
    receipt = json.loads((work/"run.json").read_text())
    slices = {}
    for name,zrange in SLABS.items():
        root = work/name
        z = DISPLAY_Z - zrange.start
        data = {key: read_slice(root/"prediction"/(key+".nii.gz"), z)
                for key in ("para","dia_magnitude","net","qsmnetme")}
        data["R2star"] = read_slice(root/"R2star.nii.gz",z)
        data["local_Hz"] = read_slice(root/"localfield_ppm.nii.gz",z) * (receipt["center_frequency_Hz"]*1e-6)
        data["mask"] = read_slice(root/"mask.nii.gz",z).astype(bool)
        if not np.allclose(data["net"], data["para"]-data["dia_magnitude"], rtol=0, atol=2e-6):
            raise ValueError("Sign check failed on displayed slice")
        slices[name] = data
    data = slices["wide"]
    mask = data["mask"]
    if not np.array_equal(mask,slices["narrow"]["mask"]):
        raise ValueError("Compared slices have different support")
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
    diffs = []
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
        if key not in ("R2star","local_Hz"):
            alt=scale*slices["narrow"][key][mask]
            delta=values-alt
            diffs.append([key,len(values),np.mean(np.abs(delta)),np.percentile(np.abs(delta),95),
                          np.max(np.abs(delta)),np.corrcoef(values,alt)[0,1]])
    fig.text(.043,.045,"Models use the local field and R₂*. QSMnetME supplies a channel to χ-sepnet. Both source panels use the same scale.",
             size=9.5,color="#304b55")
    fig.text(.043,.018,credit,size=8,color="#50646b")
    fig.savefig(output/"acquired-sources.png",dpi=162,facecolor="white")
    plt.close(fig)
    for file, columns, records in [
            ("slice-values.csv",["map","unit","voxels","p02","median","p98"],rows),
            ("slab-sensitivity.csv",["map","voxels","mae_ppb","p95_abs_difference_ppb",
                                     "maximum_abs_difference_ppb","pearson_r"],diffs)]:
        with (output/file).open("w",newline="") as handle:
            writer=csv.writer(handle)
            writer.writerow(columns)
            writer.writerows(records)
    sampling_windows(data, output, credit)
    context_figure(slices, crop, output, credit)
    shutil.copyfile(work/"run.json",output/"provenance.json")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    render(args.work,args.output)

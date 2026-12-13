"""Sample source estimates in subject-specific SynthSeg regions on the consensus GRE."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import nibabel as nib
from nibabel.processing import resample_from_to
import numpy as np


HERE = Path(__file__).resolve().parent
REGIONS = {
    "Thalamus": ((10, 49), "#4fc3d2"),
    "Caudate": ((11, 50), "#ffae47"),
    "Putamen": ((12, 51), "#cc9af4"),
    "Pallidum": ((13, 52), "#75d9a0"),
}
DISPLAY_Z = 64
SOURCE_LABELS = {"para": "Paramagnetic", "dia_magnitude": "Diamagnetic magnitude", "net": "Net"}
CREDIT = "MRI adapted from Chan, Marques, Spincemaille & Wang · doi:10.5281/zenodo.7795492 · CC BY 4.0"


def digest(path):
    h = sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_gre(file, maskfile):
    gre, m = nib.load(file), nib.load(maskfile)
    if gre.shape != (176,256,144,5) or gre.shape[:3] != m.shape:
        raise ValueError("Expected the complete five-echo consensus acquisition and its brain mask")
    if (not np.allclose(gre.affine, m.affine, atol=1e-4) or
            nib.aff2axcodes(gre.affine) != ("R","A","S") or
            not np.allclose(gre.header.get_zooms()[:3], 1)):
        raise ValueError("Expected matching 1 mm native RAS grids")
    mask = np.asanyarray(m.dataobj)
    if not np.isin(mask, [0,1]).all():
        raise ValueError("Expected binary brain mask")
    mask = mask.astype(bool)
    magnitude = np.asarray(gre.dataobj[..., 0], dtype=np.float32)
    if not np.isfinite(magnitude[mask]).all():
        raise ValueError("Invalid brain intensity")
    return np.where(mask,magnitude,0), mask, m


def prepare(args):
    values, _, ref = read_gre(args.magnitude, args.brain)
    img = nib.Nifti1Image(values, ref.affine, ref.header.copy())
    img.set_data_dtype(np.float32)
    nib.save(img, args.output)


def load_sources(network, ref):
    mask_img = nib.load(network/"mask.nii.gz")
    # Extract the slab with the actual affine translation. Require a pure
    # integer offset so that all susceptibility values can be copied exactly.
    shift = np.linalg.inv(ref.affine) @ mask_img.affine
    origin = np.rint(shift[:3,3]).astype(int)
    if (not np.allclose(shift[:3,:3], np.eye(3), atol=1e-5) or
            not np.allclose(origin,shift[:3,3],atol=1e-4) or (origin<0).any() or
            np.any(origin+mask_img.shape > np.array(ref.shape))):
        raise ValueError("Inference grid is not an aligned subset of the GRE")
    bounds = tuple(slice(int(start),int(start+n)) for start,n in zip(origin,mask_img.shape))
    flag = np.asarray(mask_img.dataobj)
    if not np.isin(flag, [0,1]).all():
        raise ValueError("Invalid inference mask")
    support = np.zeros(ref.shape,dtype=bool)
    support[bounds] = flag > 0
    maps = {}
    for name in SOURCE_LABELS:
        image = nib.load(network/"prediction"/(name+".nii.gz"))
        if image.shape != mask_img.shape or not np.allclose(image.affine,mask_img.affine,atol=1e-4):
            raise ValueError(f"{name} is not on the inference grid")
        values = np.asarray(image.dataobj)
        if not np.isfinite(values[flag>0]).all():
            raise ValueError(f"Nonfinite values in {name}")
        arr = np.full(ref.shape,np.nan,dtype=np.float32)
        arr[bounds] = values
        maps[name] = arr
    if (any((maps[key][support]<0).any() for key in ("para","dia_magnitude")) or
            not np.allclose(maps["net"][support],maps["para"][support]-maps["dia_magnitude"][support],
                            atol=2e-6,rtol=0)):
        raise ValueError("Unexpected source sign convention or net mismatch")
    return maps,support,bounds


def crop(mask, padding):
    ij = np.argwhere(mask)
    low = np.maximum(ij.min(0)-padding,0)
    high = np.minimum(ij.max(0)+padding+1,mask.shape)
    return tuple(slice(a,b) for a,b in zip(low,high))


def overlay(ax,image,labels,axis,position,area,window,title,opacity):
    sl = np.take(image,position,axis=axis)[area].T
    lab = np.take(labels,position,axis=axis)[area].T
    ax.imshow(sl, origin="lower",cmap="gray",vmin=0,vmax=window,interpolation="nearest")
    for ids,color in REGIONS.values():
        region = np.isin(lab,ids)
        if not region.any():
            continue
        rgba=np.zeros((*region.shape,4))
        rgba[region]=matplotlib.colors.to_rgba(color,opacity)
        ax.imshow(rgba,origin="lower",interpolation="nearest")
        ax.contour(region.astype(float),levels=[.5],colors=[color],linewidths=.85)
    ax.set_title(title,fontsize=12,loc="left",weight="bold")
    ax.set_axis_off()


def figures(magnitude,brain,labels,maps,support,output):
    loc = np.argwhere(np.isin(labels, REGIONS["Putamen"][0][1]))
    _,ys,_ = np.rint(loc.mean(axis=0)).astype(int)
    caudate_x = np.argwhere(labels == REGIONS["Caudate"][0][1])[:,0].mean()
    xs = round((caudate_x + loc[:,0].mean()) / 2)
    fig, axes = plt.subplots(2,2,figsize=(8.8,7.6))
    fig.subplots_adjust(left=.04,right=.96,bottom=.13,top=.865,wspace=.05,hspace=.22)
    fig.text(.04,.947,"Subject-specific deep gray nuclei on acquired GRE",fontsize=18,weight="bold")
    fig.text(.04,.899,"SynthSeg-robust 2.0 · 5.25 ms magnitude echo · label contours and 20% color overlay",
             fontsize=9.5,color="#476069")
    panels=((2,DISPLAY_Z,"Full axial section",True), (2,DISPLAY_Z,"Axial detail",False),
            (1,ys,"Coronal detail",False), (0,xs,"Right sagittal detail",False))
    for ax,(axis,pos,orientation,whole) in zip(axes.flat,panels):
        roi=np.isin(np.take(labels,pos,axis=axis),[i for ids,_ in REGIONS.values() for i in ids])
        view=crop(np.take(brain,pos,axis=axis),3) if whole else crop(roi,18)
        overlay(ax,magnitude,labels,axis,pos,view,680,f"{orientation} · {'xyz'[axis]} = {pos}",.20)
        if axis != 0:
            for xpos,txt in [(.025,"L"),(.95,"R")]:
                ax.text(xpos,.95,txt,transform=ax.transAxes,fontsize=9,color="white",weight="bold")
    fig.legend([Patch(color=c) for _,c in REGIONS.values()],list(REGIONS),
               loc="lower center",bbox_to_anchor=(.5,.05),ncol=4,frameon=False)
    fig.text(.04,.024,CREDIT,fontsize=8,color="#476069")
    fig.savefig(output/"anatomical-regions.png",dpi=150,facecolor="white"); plt.close(fig)

    f,axes=plt.subplots(1,3,figsize=(10.4,4.5))
    f.subplots_adjust(left=.04,right=.98,bottom=.23,top=.80,wspace=.11)
    f.text(.04,.925,"Regional boundaries on the source estimates",fontsize=19,weight="bold")
    f.text(.04,.855,"Acquired GRE and χ-sepnet-R2* estimates · same axial slice and crop · both source maps 0–0.15 ppm",
           fontsize=10,color="#476069")
    inplane=np.isin(labels[:,:,DISPLAY_Z],[i for ids,_ in REGIONS.values() for i in ids])
    area=crop(inplane,14)
    overlay(axes[0],magnitude,labels,2,DISPLAY_Z,area,680,"First-echo magnitude",0.)
    for ax,key in zip(axes[1:],("para","dia_magnitude")):
        image = np.where(support,maps[key],np.nan)
        overlay(ax,image,labels,2,DISPLAY_Z,area,.15,SOURCE_LABELS[key]+" (ppm)",0.)
        ax.images[0].set_cmap(matplotlib.colormaps["gray"].with_extremes(bad="#182329"))
    f.legend([Patch(color=c) for _,c in REGIONS.values()],list(REGIONS),loc="lower center",
             bbox_to_anchor=(.5,.07),ncol=4,frameon=False)
    f.text(.04,.025,CREDIT,fontsize=8,color="#476069")
    f.savefig(output/"regional-source-maps.png",dpi=150,facecolor="white");plt.close(f)


def measure(args):
    output=args.output
    output.mkdir(exist_ok=True,parents=True)
    magnitude,brain,ref=read_gre(args.magnitude,args.brain)
    seg=nib.load(args.segmentation)
    same_grid=seg.shape==ref.shape and np.allclose(seg.affine,ref.affine,atol=1e-4)
    aligned=seg if same_grid else resample_from_to(seg,(ref.shape,ref.affine),order=0)
    labels=np.asarray(aligned.dataobj)
    if not np.isfinite(labels).all() or not np.equal(labels,np.rint(labels)).all():
        raise ValueError("Expected discrete segmentation")
    maps,support,bounds=load_sources(args.network,ref)
    selected = [idx for ids,_ in REGIONS.values() for idx in ids]
    label_map = np.where(np.isin(labels,selected),labels,0).astype(np.uint8)
    export = nib.Nifti1Image(label_map,ref.affine)
    export.header.set_xyzt_units("mm")
    target = output/"deep-gray-labels.nii.gz"
    if args.segmentation.resolve() != target.resolve():
        nib.save(export,target)
    rows=[]
    centers={}
    for region,(ids,_) in REGIONS.items():
        centers[region]={}
        for side,identifier in zip(("Left","Right"), ids):
            whole=labels==identifier
            coords=np.argwhere(whole)
            if not len(coords): raise ValueError(f"Missing {side} {region}")
            centers[region][side]=nib.affines.apply_affine(ref.affine,coords.mean(0)).tolist()
            usable=whole & brain & support
            if not usable.any(): raise ValueError(f"No prediction in {side} {region}")
            for name,source in maps.items():
                values=source[usable]
                p25,med,p75=np.percentile(values,[25,50,75])
                rows.append(dict(region=region,hemisphere=side,label_id=identifier,map=name,
                    full_label_voxels=int(whole.sum()),in_slab_voxels=int(whole[bounds].sum()),
                    usable_voxels=int(usable.sum()),full_label_coverage=float(usable.sum()/whole.sum()),
                    display_slice_z=DISPLAY_Z,display_slice_usable_voxels=int(usable[:,:,DISPLAY_Z].sum()),mean_ppm=float(values.mean(dtype='float64')),
                    p25_ppm=float(p25),median_ppm=float(med),p75_ppm=float(p75)))
        if centers[region]["Left"][0]>=centers[region]["Right"][0]: raise ValueError("Hemisphere ordering failed")
    with (output/"anatomical-regions.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
    values={k:digest(v) for k,v in dict(magnitude=args.magnitude,brain=args.brain,segmentation=args.segmentation,
            inference_mask=args.network/"mask.nii.gz",**{k:args.network/"prediction"/(k+".nii.gz") for k in maps}).items()}
    provenance=dict(source_sha256=values,source_label_grid_matches_gre=bool(same_grid),
        label_alignment="native grid" if same_grid else "nearest-neighbor sampling by NIfTI affines",
        native_shape=ref.shape, native_affine_RAS_mm=ref.affine.tolist(),
        slab_index_ranges=[[i.start,i.stop] for i in bounds],voxel_volume_mm3=float(abs(np.linalg.det(ref.affine[:3,:3]))),
        centers_RAS_mm=centers)
    if args.qc:
        with args.qc.open() as f: input_qc=list(csv.DictReader(f))
        if len(input_qc)!=1: raise ValueError("Expected one SynthSeg QC row")
        provenance["synthseg_estimated_qc"]={k.strip():float(v) for k,v in input_qc[0].items() if k and k.strip().lower() != "subject"}
    (output/"regional-qc.json").write_text(json.dumps(provenance,indent=2,allow_nan=False)+"\n")
    figures(magnitude,brain,labels,maps,support,output)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    for name in ("prepare","measure"):
        tool=commands.add_parser(name)
        tool.add_argument("--magnitude",type=Path,required=True)
        tool.add_argument("--brain",type=Path,required=True)
        if name=="prepare":
            tool.add_argument("--output",type=Path,required=True)
        else:
            tool.add_argument("--segmentation",type=Path,required=True)
            tool.add_argument("--network",type=Path,required=True)
            tool.add_argument("--qc",type=Path)
            tool.add_argument("--output",type=Path,default=HERE)
    options=parser.parse_args()
    (prepare if options.command=="prepare" else measure)(options)

"""Plot deterministic regional measurements from a three-insert susceptibility phantom."""
import argparse
import csv
import json
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.patheffects import Stroke, Normal
import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from regional import extract


INSERTS = {
    "A": ((-0.34, 0.22), (0.24, 0.21, 0.46), 0.082, 0.018),
    "B": ((0.33, 0.22), (0.22, 0.20, 0.45), 0.054, 0.052),
    "C": ((0.00, -0.28), (0.26, 0.18, 0.42), 0.021, 0.056),
}
OFFSET_PPM = -0.012


def generate(folder):
    axis = np.linspace(-1, 1, 121)
    x, y, z = np.meshgrid(axis, axis, np.linspace(-1, 1, 49), indexing="ij")
    brain = (x/.88)**2 + (y/.72)**2 + (z/.89)**2 <= 1
    labels = np.zeros(brain.shape, np.int16)
    # This common spatial term makes source magnitudes vary while their difference stays known.
    texture = .004 * (np.sin(7*x + 2*z) * np.cos(5*y - z))
    para = np.where(brain, .026 + texture, 0.)
    dia = np.where(brain, .024 + texture, 0.)
    for number, (center, radii, p, d) in enumerate(INSERTS.values(), 1):
        cx, cy = center
        rx, ry, rz = radii
        roi = ((x-cx)/rx)**2 + ((y-cy)/ry)**2 + (z/rz)**2 <= 1
        labels[roi] = number
        para[roi] = p + texture[roi]
        dia[roi] = d + texture[roi]
    # The two independent masks remove different voxels in A, B and C.
    qsm_mask = brain & (x < .442 + .09*z) & (y > -.41 + .04*x)
    sep_mask = brain & (x > -.49 + .11*z)
    maps = dict(atlas=labels, brain=brain, qsm_support=qsm_mask, separation_support=sep_mask,
                para=para, dia_magnitude=dia, net=para-dia, qsm=(para-dia+OFFSET_PPM)*brain)
    affine = np.diag([1., 1., 2.5, 1.])
    files = {}
    for name, values in maps.items():
        files[name] = name + ".nii.gz"
        img = nib.Nifti1Image(values.astype(np.float32 if values.dtype.kind == "f" else np.int16), affine)
        img.header.set_xyzt_units("mm")
        nib.save(img, folder/files[name])
    manifest = dict(susceptibility_unit="ppm", dia_convention="magnitude",
                    reference="Uniform synthetic reference offset of -0.012 ppm from the net map",
                    regions={name: [i] for i, name in enumerate(INSERTS, 1)}, files=files)
    src = folder/"bundle.json"
    src.write_text(json.dumps(manifest, indent=2))
    extract(src, folder/"measured")
    return {name: nib.load(folder/path) for name, path in files.items()}


def draw(maps, table, output):
    ink, subdued = "#172a3b", "#495d6a"
    neutral = "#e8ebee"
    sequential = LinearSegmentedColormap.from_list("source", ["#fff7dc", "#e5bd64", "#bc7542", "#703856", "#312444"])
    signed = LinearSegmentedColormap.from_list("signed", ["#18557e", "#7daebe", "#f7f7f0", "#d9a27a", "#9c412d"])
    source_norm = Normalize(0, 90)
    sign_norm = TwoSlopeNorm(0, -70, 70)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "text.color": ink,
                         "axes.labelcolor": subdued, "xtick.color": subdued, "ytick.color": subdued})
    fig = plt.figure(figsize=(12.5, 7.5), facecolor="white")
    fig.text(.055,.935,"Susceptibility in a three-insert phantom",fontsize=27,fontweight="bold")
    fig.text(.056,.883,"Synthetic source maps  •  Central slice  •  Susceptibility in parts per billion (ppb)",
             color=subdued, fontsize=13)
    fig.add_artist(plt.Line2D([.055,.946],[.850,.850], transform=fig.transFigure, color="#bed0d4", lw=1))

    arr = {k: np.asarray(img.dataobj[..., img.shape[2]//2]).T for k,img in maps.items()}
    support = (arr["qsm_support"]>0) & (arr["separation_support"]>0) & (arr["brain"]>0)
    field = arr["brain"].astype(bool)
    lefts = [.055,.285,.515,.745]
    displays = [("para","Paramagnetic"),("dia_magnitude","Diamagnetic magnitude"),
                ("net","Net susceptibility"),("qsm","Conventional QSM")]
    for i, ((key, title), left) in enumerate(zip(displays,lefts)):
        ax = fig.add_axes([left,.51,.197,.262])
        ax.set_title(title, fontsize=13, fontweight="bold", pad=7)
        ax.imshow(np.ma.masked_where(~field, np.ones(field.shape)), origin="lower",
                  extent=(-1,1,-1,1), cmap=LinearSegmentedColormap.from_list("missing", [neutral,neutral]), interpolation="nearest")
        ax.imshow(np.ma.masked_where(~support, arr[key]*1000), origin="lower", extent=(-1,1,-1,1),
                  cmap=sequential if i<2 else signed, norm=source_norm if i<2 else sign_norm, interpolation="nearest")
        for n, (name, ((cx,cy),_,_,_)) in enumerate(INSERTS.items(),1):
            ax.contour(arr["atlas"]==n, levels=[.5], origin="lower",extent=(-1,1,-1,1),
                       colors=["#334756"], linewidths=.55)
            if i==0:
                ax.text(cx,cy,name,ha="center",va="center",fontweight="bold",fontsize=12,color="white",
                        path_effects=[Stroke(linewidth=2,foreground="#343441"),Normal()])
        ax.set(xlim=(-.93,.93), ylim=(-.78,.78), aspect="equal")
        ax.axis("off")
    for start, cmap, norm, ticks in [(.105,sequential,source_norm,[0,30,60,90]),
                                     (.565,signed,sign_norm,[-70,-35,0,35,70])]:
        bar_ax = fig.add_axes([start,.491,.327,.0125])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap), cax=bar_ax,
                           orientation="horizontal", ticks=ticks)
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=10, length=2, pad=3)
    fig.text(.055,.404,"Regional means on shared support",fontsize=17,fontweight="bold")
    cols = [.055,.283,.449,.59,.742,.943]
    names = ["Insert","Paramagnetic","Dia. magnitude","Net","Conventional","Coverage"]
    for i,(x,text) in enumerate(zip(cols,names)):
        fig.text(x,.355,text,fontsize=11.5,color=subdued,ha="left" if i==0 else "right")
    for h in [.34,.287,.234,.181]:
        fig.add_artist(plt.Line2D([.055,.946],[h,h],transform=fig.transFigure,color="#d9e3e6",lw=.75))
    for i,(name,ypos) in enumerate(zip(INSERTS,[.305,.252,.199])):
        rows = table[name]
        values = [name, f"{1000*float(rows['para']['mean_ppm']):.1f}", f"{1000*float(rows['dia_magnitude']['mean_ppm']):.1f}",
                  f"{1000*float(rows['net']['mean_ppm']):+.1f}", f"{1000*float(rows['qsm']['mean_ppm']):+.1f}",
                  f"{100*float(rows['net']['coverage']):.1f}%"]
        for j,(x,val) in enumerate(zip(cols,values)):
            fig.text(x,ypos,val,fontsize=13,ha="left" if j==0 else "right",fontweight="bold" if j in (0,3) else "normal")
    fig.text(.055,.116,"Net = paramagnetic − diamagnetic magnitude. The conventional map includes a uniform −12 ppb reference offset.",
             fontsize=11.3,color=ink)
    fig.text(.055,.070,"Gray marks tissue outside shared support in this slice. Coverage is the fraction of each 3D insert measured by both maps.",
             fontsize=11,color=subdued)
    fig.savefig(output, dpi=155, bbox_inches=None, facecolor="white")
    plt.close(fig)


def main(output):
    output.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        images = generate(work)
        csv_file = work/"measured/regional.csv"
        with csv_file.open(newline="") as f:
            table = {name:{} for name in INSERTS}
            for row in csv.DictReader(f):
                table[row["region"]][row["map"]] = row
        for name, (_, _, p, d) in INSERTS.items():
            mean = lambda key: float(table[name][key]["mean_ppm"])
            np.testing.assert_allclose(mean("net"), p-d, atol=1e-7)
            np.testing.assert_allclose(mean("qsm")-mean("net"), OFFSET_PPM, atol=1e-7)
            assert 0 < float(table[name]["net"]["coverage"]) < 1
        draw(images, table, output/"synthetic-susceptibility.png")
        shutil.copyfile(csv_file, output/"regional.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("showcase"))
    main(parser.parse_args().output_dir)

"""Print region definitions for the selected bilateral Desikan–Killiany cortical composite."""
import argparse
import json
from pathlib import Path


PARCELS = {
    "Frontal": ("caudalmiddlefrontal", "lateralorbitofrontal", "medialorbitofrontal",
                "parsopercularis", "parsorbitalis", "parstriangularis", "rostralmiddlefrontal",
                "superiorfrontal", "frontalpole"),
    "Cingulate": ("caudalanteriorcingulate", "isthmuscingulate", "posteriorcingulate",
                  "rostralanteriorcingulate"),
    "Parietal": ("inferiorparietal", "precuneus", "superiorparietal", "supramarginal"),
    "Temporal": ("inferiortemporal", "middletemporal", "superiortemporal"),
}


def regions(lut):
    lookup = {}
    for line in Path(lut).read_text().splitlines():
        row = line.split()
        if len(row) >= 2 and row[0].isdigit():
            lookup[row[1]] = int(row[0])
    groups, singles = {}, {}
    for group, names in PARCELS.items():
        groups[group] = []
        for h in ("lh", "rh"):
            for name in names:
                entry = f"ctx-{h}-{name}"
                if entry not in lookup:
                    raise ValueError(f"Required label missing from lookup table: {entry}")
                identifier = lookup[entry]
                groups[group].append(identifier)
                singles[entry] = [identifier]
    composite = [i for group in groups.values() for i in group]
    if len(composite) != 40 or len(set(composite)) != 40:
        raise ValueError("Expected 40 distinct bilateral parcel labels")
    return {"Selected cortical composite": composite, **groups, **singles}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("freesurfer_lut", help="Path to the FreeSurferColorLUT.txt matching the atlas")
    args = parser.parse_args()
    print(json.dumps(regions(args.freesurfer_lut), indent=2))

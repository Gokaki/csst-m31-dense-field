"""Plot sky positions and magnitudes from a saved catalog."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog",type=Path,default=Path("final_submission_score_optimized_v04.csv"),
                        help="Catalog CSV (default: the published catalog at the repository root).")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if not args.catalog.is_file():
        parser.error(f"Catalog file not found: {args.catalog}. Set --catalog to an existing CSV.")
    if args.output.exists():
        parser.error("Choose a new output path to preserve the previous figure.")
    table = pd.read_csv(args.catalog)
    missing = {"filter", "ra", "dec", "mag"} - set(table.columns)
    if missing:
        parser.error(f"Catalog is missing columns: {', '.join(sorted(missing))}. Use the published catalog or a table with filter, ra, dec and mag.")
    fig, axes = plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    bins = np.linspace(table.mag.min(), table.mag.max(), 19)
    for band,color in [("NUV","#245d91"),("u","#c26727")]:
        sub = table.loc[table["filter"]==band]
        axes[0].scatter(sub.ra,sub.dec,s=13,alpha=0.65,color=color,label=f"{band}: {len(sub)} entries")
        axes[1].hist(sub.mag,bins=bins,histtype="step",linewidth=1.8,color=color,label=band)
    axes[0].set_xlabel("Right ascension (deg)");axes[0].set_ylabel("Declination (deg)")
    axes[0].invert_xaxis();axes[0].legend(fontsize=8)
    axes[1].set_xlabel("Calibrated magnitude (mag)");axes[1].set_ylabel("Entries");axes[1].legend()
    fig.suptitle(f"Published M31 catalog: {len(table)} entries across NUV and u")
    fig.supxlabel("Entries are counted separately in each filter.",fontsize=9)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=160);plt.close(fig)

if __name__ == "__main__":
    main()

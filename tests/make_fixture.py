"""Create a small synthetic image for exercising the real project scripts."""
from pathlib import Path
import argparse
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS


def make_field():
    rng = np.random.default_rng(20261207)
    yy, xx = np.indices((512, 512), dtype=float)
    image = 100.0 + 0.002 * xx + rng.normal(0, 2.0, xx.shape)
    gx, gy = np.meshgrid(np.arange(56, 457, 50), np.arange(56, 457, 50))
    xy = np.column_stack([gx.ravel(), gy.ravel()]).astype(float)
    xy += rng.uniform(-0.3, 0.3, xy.shape)
    flux = rng.uniform(12000, 45000, len(xy))
    sigma = 1.3
    for (x, y), f in zip(xy, flux, strict=True):
        image += f / (2 * np.pi * sigma**2) * np.exp(-((xx-x)**2 + (yy-y)**2)/(2*sigma**2))
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [256.0, 256.0]
    wcs.wcs.crval = [10.68, 41.27]
    wcs.wcs.cdelt = [-0.1/3600, 0.1/3600]
    return image.astype(np.float32), xy, flux, wcs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.output_dir.exists():
        parser.error("Choose a new output directory to retain previous fixtures.")
    args.output_dir.mkdir(parents=True)
    image, xy, flux, wcs = make_field()
    header = wcs.to_header()
    header["FILTER"] = "NUV"
    stem = "synthetic_18_L0_V01"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(image, header=header)]).writeto(args.output_dir / (stem + ".fits"))
    ra, dec = wcs.pixel_to_world_values(xy[:, 0], xy[:, 1])
    with (args.output_dir / (stem + "_top1000.cat")).open("w") as handle:
        handle.write("# obj_ID ID_chip filter xImage yImage ra_orig dec_orig mag\n")
        for i, ((x, y), f, a, d) in enumerate(zip(xy, flux, ra, dec, strict=True)):
            handle.write(f"{i} 18 NUV {x+1:.12f} {y+1:.12f} {a:.14f} {d:.14f} {25-2.5*np.log10(f):.12f}\n")
    print(f"Created {len(xy)} injected sources in a 512 x 512 synthetic test image.")

if __name__ == "__main__":
    main()

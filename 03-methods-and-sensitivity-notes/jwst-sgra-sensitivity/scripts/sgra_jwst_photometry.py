#!/usr/bin/env python3
"""Extract relative two-band photometry and comparison-star light curves."""

import argparse
from pathlib import Path

from astropy.io.fits import Header
from astropy.wcs import WCS
import numpy as np
from photutils.aperture import CircularAperture
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from sgra_jwst_download import DEC, RA, TIME_SERIES_PRODUCTS


REFERENCE_STARS = {
    "s017": (266.4168416667, -29.0077555556),
    "ref": (266.4173083333, -29.00695),
}


def load_visit(cutouts, visit, detector):
    stem, segments = TIME_SERIES_PRODUCTS[visit]
    paths = sorted(cutouts.glob(f"{stem}_*-seg???_{detector}.npz"))
    if len(paths) != segments:
        raise ValueError(f"Visit {visit} {detector}: expected {segments} segments, got {len(paths)}")
    images, times = [], []
    for path in paths:
        with np.load(path) as saved:
            images.append(saved["science"])
            times.append(saved["time"])
            primary = Header.fromstring(saved["primary"].item())
            science = Header.fromstring(saved["wcs"].item())
            origin = saved["origin"]
    return np.concatenate(images), np.concatenate(times), primary, science, WCS(science, naxis=2), origin


def positions(wcs, origin, sky):
    return np.asarray(wcs.all_world2pix(np.atleast_2d(sky), 0) - origin)


def aperture_sum(data, position, radius):
    aperture = CircularAperture(position, radius).to_mask(method="exact")
    weights = aperture.to_image(data.shape[-2:])
    use = weights > 0
    return data[:, use] @ weights[use]


def variable_center(data, guess, width, linked=None):
    """Locate the variable point source near its catalog sky position."""
    y, x = np.indices(data.shape[-2:])
    mask = (x-guess[0])**2+(y-guess[1])**2 < 8**2
    smoothed = np.stack([gaussian_filter(np.nan_to_num(row), 0.8) for row in data])
    if linked is None:
        reference = gaussian_filter1d(aperture_sum(np.nan_to_num(data), guess, 5), 4)
    else:
        reference = linked
    reference = reference - np.mean(reference)
    mapping = np.einsum("i,iyx->yx", reference, smoothed)/np.sum(reference**2)
    row, column = np.unravel_index(np.argmax(np.where(mask, mapping, -np.inf)), mapping.shape)
    core = (x-column)**2 + (y-row)**2 <= width**2
    weights = np.where(core, np.maximum(mapping - np.median(mapping[mask]), 0), 0)
    return np.array([np.sum(x*weights), np.sum(y*weights)])/weights.sum()


def control_position(data, guess):
    median = np.nanmedian(data[::8], axis=0)
    y, x = np.indices(median.shape)
    near = (x-guess[0])**2 + (y-guess[1])**2 < 2.5**2
    if not np.count_nonzero(np.isfinite(median[near])):
        return guess
    values = np.where(near, median, -np.inf)
    row, column = np.unravel_index(np.nanargmax(values), median.shape)
    return np.array([column, row])


def relative_flux(data, center, radius, pixarea):
    y, x = np.indices(data.shape[-2:])
    radius2 = (x-center[0])**2 + (y-center[1])**2
    use_sky = (radius2 >= 9**2) & (radius2 < 16**2)
    sky = np.nanmedian(data[:, use_sky], axis=1)
    aperture = aperture_sum(data, center, radius)
    # Translate calibrated image units to aperture-integrated mJy.
    # Constant neighboring-star flux and aperture losses remain.
    return (aperture-np.pi*radius**2*sky)*pixarea*1e9


def measure(cube, wcs, origin, radius, area, link=None, forced_position=None):
    target_guess = positions(wcs, origin, (RA, DEC))[0]
    center = (forced_position if forced_position is not None
              else variable_center(cube, target_guess, radius+0.25, linked=link))
    target = [relative_flux(cube, center, radius*scale, area) for scale in (0.8, 1.0, 1.35)]
    controls = []
    for sky in REFERENCE_STARS.values():
        predicted = positions(wcs, origin, sky)[0]+center-target_guess
        if (predicted < 3).any() or (predicted >= np.array(cube.shape[-2:][::-1])-3).any():
            controls.append(np.full(len(cube), np.nan))
            continue
        star = control_position(cube, predicted)
        controls.append(relative_flux(cube, star, radius, area))
    return (*target, *controls), center


def short_link(target, indices):
    finite = np.flatnonzero(np.isfinite(target))
    return gaussian_filter1d(np.interp(indices, finite, target[finite]), 2)


def photometry(cutouts, visit, output, stride, reduction):
    image, short_times, _, science, wcs, origin = load_visit(cutouts, visit, "nrcb1")
    short, center = measure(image, wcs, origin, 1.64, science["PIXAR_SR"])
    print(f"Visit {visit} short-wave photometric center {center.round(2)}")
    del image

    raw, raw_times, raw_header, raw_science, raw_wcs, raw_origin = load_visit(
        cutouts / f"{reduction}_{stride}", visit, "nrcblong")
    index = np.searchsorted(short_times["integration_number"], raw_times["integration_number"])
    if not np.array_equal(short_times["integration_number"][index], raw_times["integration_number"]):
        raise ValueError("Detectors do not have corresponding integrations")
    link = short_link(short[1], index)
    # Early-group differences are relative rates in DN/s. Apply the
    # calibrated sensitivity conversion for a nominal aperture flux scale.
    area = raw_science["PIXAR_SR"]*raw_science["PHOTMJSR"]
    estimates, center = measure(raw.mean(axis=1), raw_wcs, raw_origin, 1.61, area, link)
    early_1, _ = measure(raw[:, 0], raw_wcs, raw_origin, 1.61, area, forced_position=center)
    early_2, _ = measure(raw[:, 1], raw_wcs, raw_origin, 1.61, area, forced_position=center)
    del raw

    calibrated, calibrated_times, _, science, wcs, origin = load_visit(cutouts, visit, "nrcblong")
    if not np.array_equal(short_times["integration_number"], calibrated_times["integration_number"]):
        raise ValueError("Calibrated detectors do not have corresponding integrations")
    native, _ = measure(calibrated, wcs, origin, 1.61, science["PIXAR_SR"],
                        forced_position=center+raw_origin-origin)
    del calibrated

    def expand(values):
        sparse = np.full(len(short_times), np.nan)
        sparse[index] = values
        return sparse

    raw_time = raw_times["int_start_BJD_TDB"]+2*raw_header["TGROUP"]/86400
    short = (short_times["int_mid_BJD_TDB"], *short)
    long = (expand(raw_time), *[expand(flux) for flux in estimates])
    alternative = (calibrated_times["int_mid_BJD_TDB"], *native,
                   expand(early_1[1]), expand(early_2[1]))
    paired = np.isfinite(early_1[1]) & np.isfinite(early_2[1])
    print(f"Visit {visit} long-wave photometric center {center.round(2)}. "
          f"Early-read valid {np.isfinite(long[2]).sum()}, CALINTS valid {np.isfinite(native[1]).sum()}. "
          f"Group flux correlation {np.corrcoef(early_1[1][paired], early_2[1][paired])[0, 1]:.4f}.")
    fields = ("bjd_tdb", "target_small_mjy", "target_mjy", "target_large_mjy", "s017_mjy", "ref_mjy")
    labels = [f"{band}_{field}" for band in ("short", "long", "calibrated_long") for field in fields]
    labels.extend(("long_first_pair_mjy", "long_second_pair_mjy"))
    np.savetxt(output / f"visit_{visit}_lightcurve.csv", np.column_stack(short+long+alternative),
               delimiter=",", fmt="%.10f", comments="", header=",".join(labels))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cutouts", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stride", type=int, default=3)
    parser.add_argument("--reduction", choices=("early", "ramp", "corrected"), default="corrected")
    parser.add_argument("--visit", nargs="+", type=int, choices=TIME_SERIES_PRODUCTS, default=(1, 2))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for visit in args.visit:
        photometry(args.cutouts, visit, args.output, args.stride, args.reduction)


if __name__ == "__main__":
    main()

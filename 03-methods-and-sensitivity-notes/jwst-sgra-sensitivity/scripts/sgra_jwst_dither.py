#!/usr/bin/env python3
"""Extract 2023 dithered Webb Sgr A* visits from the public MAST products."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import warnings

from astropy.io.fits import BinTableHDU, Header
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
import requests
from scipy.ndimage import gaussian_filter, shift
from scipy.optimize import minimize
from scipy.signal import fftconvolve

from sgra_jwst_download import (
    DEC, RA, cutout_cube, detector_references, get_range, read_header,
)
from sgra_jwst_photometry import positions, relative_flux


def calibration(session, stem, detector):
    filename = f"{stem}_{detector}_cal.fits"
    primary, offset = read_header(session, filename, 0)
    science, _ = read_header(session, filename, offset, 6)
    return primary, science


def short_cube(session, stem, science):
    filename = f"{stem}_nrcb1_rateints.fits"
    _, offset = read_header(session, filename, 0)
    header, science_offset = read_header(session, filename, offset, 6)
    nx, ny, count = (header[f"NAXIS{i}"] for i in (1, 2, 3))
    # RATEINTS has SCI, ERR, and DQ before its integration time table.
    offset = science_offset
    for expected in ("ERR", "DQ", "INT_TIMES"):
        offset += ((nx*ny*count*4+2879)//2880)*2880
        header, offset = read_header(session, filename, offset, 6)
        if header["EXTNAME"] != expected:
            raise ValueError(f"Expected {expected} in {filename}")
    nbytes = header["NAXIS1"]*header["NAXIS2"]
    data = get_range(session, filename, offset, ((nbytes+2879)//2880)*2880)
    times = BinTableHDU.fromstring(header.tostring().encode("ascii")+data).data
    science = science.copy()
    science["BITPIX"], science["NAXIS1"], science["NAXIS2"], science["NAXIS3"] = -32, nx, ny, count
    cube, origin = cutout_cube(session, filename, science, science_offset)
    return cube, origin, times


def long_cube(session, stem, primary, science, reference_path):
    filename = f"{stem}_nrcblong_uncal.fits"
    raw, offset = read_header(session, filename, 0)
    header, offset = read_header(session, filename, offset, 5)
    nx, ny, groups, count = (header[f"NAXIS{i}"] for i in (1, 2, 3, 4))
    if header["BITPIX"] != 16 or header["BSCALE"] != 1 or raw["NFRAMES"] != 1:
        raise ValueError(f"Unsupported readout in {filename}")
    wcs = WCS(science, naxis=2)
    center = np.rint(positions(wcs, (0, 0), (RA, DEC))[0]).astype(int)
    origin = center-25
    bias, coefficients, saturation, flat = detector_references(reference_path, primary, origin)
    x, y = origin
    if x < 0 or y < 0 or x+51 > nx or y+51 > ny:
        raise ValueError(f"Sgr A* WCS position lies outside a full cutout in {filename}")
    stride = 2*nx*ny
    slope = np.empty((count, 2, 51, 51), dtype=np.float32)
    for index in range(count):
        size = 2*stride+51*2*nx
        data = get_range(session, filename, offset+index*groups*stride+y*2*nx, size)
        raw_groups = np.stack([
            np.frombuffer(data, dtype=">i2", count=51*nx, offset=i*stride).reshape(51, nx)[:, x:x+51]
            for i in range(3)
        ]).astype(np.float32)+header["BZERO"]
        corrected = np.polynomial.polynomial.polyval(raw_groups-bias, coefficients, tensor=False)/flat
        corrected[(raw_groups >= saturation) & (saturation > 0)] = np.nan
        slope[index] = np.diff(corrected, axis=0)/raw["TGROUP"]
    return slope, origin, raw["TGROUP"]


def extract(stem, cache, refs):
    output = cache / f"{stem}.npz"
    if output.exists():
        return output
    with requests.Session() as session:
        _, wcs_short = calibration(session, stem, "nrcb1")
        long_header, wcs_long = calibration(session, stem, "nrcblong")
        short, short_origin, times = short_cube(session, stem, wcs_short)
        long, long_origin, group = long_cube(session, stem, long_header, wcs_long, refs)
    if len(short) != len(long):
        raise ValueError(f"Unequal integration counts in {stem}")
    np.savez_compressed(
        output, short=short, long=long, short_origin=short_origin, long_origin=long_origin,
        short_wcs=wcs_short.tostring(), long_wcs=wcs_long.tostring(), times=times,
        short_photom=wcs_short["PHOTMJSR"]*wcs_short["PIXAR_SR"],
        long_photom=wcs_long["PHOTMJSR"]*wcs_long["PIXAR_SR"],
        pattern=long_header["PATT_NUM"], group=group,
    )
    print(stem, len(short), flush=True)
    return output


def estimate_translation(template, image):
    """Align the field outside the target using normalized stellar structure."""
    middle = np.array(image.shape)//2
    sl = np.s_[middle[0]-12:middle[0]+13, middle[1]-12:middle[1]+13]
    image = np.nan_to_num(image, nan=np.nanmedian(image))
    template = np.nan_to_num(template, nan=np.nanmedian(template))
    image = gaussian_filter(image, .7)-gaussian_filter(image, 3)
    template = gaussian_filter(template, .7)-gaussian_filter(template, 3)
    template[sl] = 0
    cross = fftconvolve(image, template[::-1, ::-1], mode="same")
    sub = cross[middle[0]-6:middle[0]+7, middle[1]-6:middle[1]+7]
    guess = np.array(np.unravel_index(np.argmax(sub), sub.shape))-6
    valid = template != 0

    def cost(delta):
        z = shift(image, -delta, order=1, prefilter=False)[valid]
        return -np.dot(z, template[valid])/max(1e-20, np.linalg.norm(z))

    return minimize(cost, guess, bounds=((-7, 7), (-7, 7)), method="Powell",
                    options={"xtol": .03}).x


def guide_centroid(image, guess):
    """Measure the nearby cataloged star without looking at target variability."""
    y, x = np.indices(image.shape)
    local = (x-guess[0])**2+(y-guess[1])**2 < 3**2
    peak_y, peak_x = np.unravel_index(np.nanargmax(np.where(local, image, -np.inf)), image.shape)
    core = (x-peak_x)**2+(y-peak_y)**2 <= 2.25**2
    weights = np.where(core, np.maximum(image-np.nanmedian(image[local]), 0), 0)
    weights = np.nan_to_num(weights)
    return np.array((np.sum(x*weights), np.sum(y*weights)))/weights.sum()


def photometry(paths, output):
    segments = []
    for path in sorted(paths):
        with np.load(path) as data:
            segments.append({field: data[field] for field in data.files})
    # Anchor local astrometry to S0-17. Using brightest local variability to
    # locate a faint Sgr A* can confuse it with a neighboring stellar residual.
    star_sky = (266.41684167, -29.00776389)
    all_fluxes = []
    for band, radius in (("short", 1.64), ("long", 1.61)):
        science = [seg[band] if band == "short" else seg[band][:, 0] for seg in segments]
        backgrounds = [np.nanmedian(images, axis=0) for images in science]
        template = backgrounds[0]
        deltas = np.array([estimate_translation(template, image) for image in backgrounds])
        wcs = WCS(Header.fromstring(segments[0][f"{band}_wcs"].item()), naxis=2)
        guess, star_guess = positions(wcs, segments[0][f"{band}_origin"], [(RA, DEC), star_sky])
        if band == "short":
            aligned = np.nanmedian(np.array([shift(b, -d, order=1, prefilter=False)
                                            for b, d in zip(backgrounds, deltas)]), axis=0)
            field_offset = wcs.pixel_scale_matrix @ (guide_centroid(aligned, star_guess)-star_guess)
        offset = np.linalg.solve(wcs.pixel_scale_matrix, field_offset)
        center, star = guess+offset, star_guess+offset
        print(output.name, band, f"center {center.round(2)}", f"max translation {abs(deltas).max():.2f}")
        all_fluxes.append([
            (relative_flux(cube, center+delta[::-1], radius, seg[f"{band}_photom"].item()),
             relative_flux(cube, star+delta[::-1], radius, seg[f"{band}_photom"].item()))
            for cube, delta, seg in zip(science, deltas, segments)
        ])
    rows = []
    for index, (segment, (sf, short_star), (lf, long_star)) in enumerate(zip(segments, *all_fluxes)):
        st = segment["times"]["int_mid_BJD_TDB"]
        utc_hours = (segment["times"]["int_mid_MJD_UTC"] % 1)*24
        # Both channels observed simultaneously. Use the center of the first
        # long-band read pair, relative to the common integration clock.
        lt = segment["times"]["int_start_BJD_TDB"]+1.5*segment["group"]/86400
        rows.append(np.column_stack((st, lt, sf, lf, short_star, long_star, np.full(len(st), index),
                                     np.full(len(st), segment["pattern"]), utc_hours)))
    table = np.concatenate(rows)
    table = table[np.argsort(table[:, 0])]
    np.savetxt(output, table, delimiter=",", fmt="%.10f", comments="",
               header=("short_bjd_tdb,long_bjd_tdb,short_target_mjy,long_target_mjy,"
                       "short_s017_mjy,long_s017_mjy,exposure,dither,short_utc_hours"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    warnings.filterwarnings("ignore", category=FITSFixedWarning)
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    groups = json.loads(args.manifest.read_text())
    with ThreadPoolExecutor(max_workers=args.jobs) as jobs:
        tasks = {date: [jobs.submit(extract, stem, args.cache, args.references) for stem in stems]
                 for date, stems in groups.items()}
        for date, pending in tasks.items():
            extracted = []
            for stem, job in zip(groups[date], pending, strict=True):
                try:
                    extracted.append(job.result())
                except (ValueError, OSError, requests.RequestException) as error:
                    print(f"{stem} excluded at extraction: {error}", flush=True)
            if not extracted:
                raise ValueError(f"No usable exposures for {date}")
            photometry(extracted, args.output / f"dither_{date}.csv")


if __name__ == "__main__":
    main()

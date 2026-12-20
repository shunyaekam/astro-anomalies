#!/usr/bin/env python3
"""Extract small cutouts from public MAST NIRCam integration cubes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import time

from astropy.io import fits
from astropy.io.fits import BinTableHDU, Header
from astropy.wcs import WCS
import numpy as np
import requests


MAST = "https://mast.stsci.edu/api/v0.1/Download/file"
RA = 266.41680125
DEC = -29.0078494444444
TIME_SERIES_PRODUCTS = {
    1: ("jw03559001001_02103", 4),
    2: ("jw03559002001_02103", 4),
    3: ("jw02235006001_02102", 3),
}


def get_range(session, filename, offset, count):
    for attempt in range(3):
        try:
            end = offset + count - 1
            response = session.get(MAST, params={"uri": f"mast:JWST/product/{filename}"},
                                   headers={"Range": f"bytes={offset}-{end}"}, timeout=(20, 70))
            expected = f"bytes {offset}-{end}/"
            if response.status_code != 206 or not response.headers.get("Content-Range", "").startswith(expected):
                raise IOError(f"{filename}: range {expected} unavailable ({response.status_code})")
            if len(response.content) != count:
                raise IOError(f"{filename}: incomplete range {expected}")
            return response.content
        except (requests.RequestException, IOError):
            if attempt == 2:
                raise
            time.sleep(1 + 2*attempt)


def read_header(session, filename, offset, block_count=12):
    raw = get_range(session, filename, offset, block_count*2880)
    for card in range(0, len(raw), 80):
        if raw[card:card+8] == b"END     ":
            length = ((card+80+2879)//2880)*2880
            return Header.fromstring(raw[:length].decode("ascii")), offset+length
    raise ValueError(f"Cannot find FITS header end in {filename} at {offset}")


def cutout_cube(session, filename, science, start):
    nx, ny, count = (science[f"NAXIS{i}"] for i in (1, 2, 3))
    if science["BITPIX"] != -32 or science.get("BSCALE", 1) != 1 or science.get("BZERO", 0) != 0:
        raise ValueError(f"Unexpected SCI pixel encoding in {filename}")
    wcs = WCS(science, naxis=2)
    center_x, center_y = np.rint(wcs.all_world2pix([[RA, DEC]], 0)[0]).astype(int)
    radius = 45
    x0, y0 = center_x-radius, center_y-radius
    if not (x0 >= 0 and y0 >= 0 and center_x+radius < nx and center_y+radius < ny):
        raise ValueError(f"Source too close to the edge in {filename}")
    cutouts = np.empty((count, 2*radius+1, 2*radius+1), dtype=np.float32)
    frame_bytes = nx*ny*4
    for index in range(0, count, 64):
        frames = min(64, count-index)
        raw = get_range(session, filename, start+frame_bytes*index, frames*frame_bytes)
        cube = np.frombuffer(raw, dtype=">f4").reshape(frames, ny, nx)
        cutouts[index:index+frames] = cube[:, y0:y0+2*radius+1, x0:x0+2*radius+1]
    return cutouts, np.array((x0, y0))


def download(filename, directory):
    output = directory / filename.replace("_calints.fits", ".npz")
    if output.exists():
        return output
    with requests.Session() as session:
        primary, start = read_header(session, filename, 0)
        science, start = read_header(session, filename, start, 5)
        if science["EXTNAME"] != "SCI":
            raise ValueError(f"Unexpected first extension in {filename}")
        # Preserve the native integration times and the two-dimensional WCS.
        nx, ny, n = (science[f"NAXIS{i}"] for i in (1, 2, 3))
        offset = start+((nx*ny*n*4+2879)//2880)*2880
        while True:
            header, begin = read_header(session, filename, offset, 2)
            dims = [header[f"NAXIS{i}"] for i in range(1, header["NAXIS"]+1)]
            nbytes = (int(np.prod(dims)) + header.get("PCOUNT", 0))*abs(header["BITPIX"])//8
            if header["EXTNAME"] == "INT_TIMES":
                timing = get_range(session, filename, begin, ((nbytes+2879)//2880)*2880)
                table = BinTableHDU.fromstring(header.tostring().encode("ascii")+timing)
                data = table.data
                keep = ((data["integration_number"] >= primary["INTSTART"])
                        & (data["integration_number"] <= primary["INTEND"]))
                if np.count_nonzero(keep) != n:
                    raise ValueError("SCI and INT_TIMES lengths differ")
                break
            offset = begin+((nbytes+2879)//2880)*2880
        cutouts, origin = cutout_cube(session, filename, science, start)
        np.savez_compressed(output, science=cutouts, origin=origin, time=data[keep],
                            primary=primary.tostring(), wcs=science.tostring())
    print(f"{output.name}: {len(cutouts)} integrations", flush=True)
    return output


def detector_references(directory, header, origin):
    """Read the calibration arrays named in the paired CALINTS product."""
    arrays = []
    for key, extension in (("R_SUPERB", "SCI"), ("R_LINEAR", "COEFFS"),
                           ("R_SATURA", "SCI"), ("R_FLAT", "SCI")):
        with fits.open(directory / header[key].removeprefix("crds://"), memmap=False) as hdus:
            reference = hdus[0].header
            x = origin[0]+header["SUBSTRT1"]-reference["SUBSTRT1"]
            y = origin[1]+header["SUBSTRT2"]-reference["SUBSTRT2"]
            arrays.append(hdus[extension].data[..., y:y+51, x:x+51].copy())
    return arrays


def early_groups(calibrated, stride, ramp=False, references=None):
    """Measure pre-saturation slopes on a regular subset of long-channel ramps."""
    method = "ramp" if ramp else ("corrected" if references is not None else "early")
    destination = calibrated.parent / f"{method}_{stride}"
    destination.mkdir(exist_ok=True)
    output = destination / calibrated.name
    if output.exists():
        return output
    filename = calibrated.name.replace(".npz", "_ramp.fits" if ramp else "_uncal.fits")
    with np.load(calibrated) as saved:
        origin = saved["origin"]+20
        times = saved["time"]
        wcs = saved["wcs"].item()
        calibration = Header.fromstring(saved["primary"].item())
    if references is not None:
        bias, coefficients, saturation, flat = detector_references(references, calibration, origin)
    keep = np.flatnonzero((times["integration_number"]-1) % stride == 0)
    with requests.Session() as session:
        primary, start = read_header(session, filename, 0)
        science, start = read_header(session, filename, start)
        nx, ny, groups, count = [science[f"NAXIS{i}"] for i in (1, 2, 3, 4)]
        bitpix = -32 if ramp else 16
        if count != len(times) or science["BITPIX"] != bitpix or science.get("BSCALE", 1) != 1:
            raise ValueError(f"Unexpected raw ramp format in {filename}")
        if ramp:
            if primary.get("S_LINEAR") != "COMPLETE":
                raise ValueError("Expected detector-linearity-corrected ramp")
            after_sci = start+((nx*ny*groups*count*4+2879)//2880)*2880
            pixel_dq, pixel_start = read_header(session, filename, after_sci, 2)
            if pixel_dq["EXTNAME"] != "PIXELDQ":
                raise ValueError("Expected pixel DQ after ramp SCI")
            dq_header, dq_start = read_header(session, filename, pixel_start+((nx*ny*4+2879)//2880)*2880, 2)
            if dq_header["EXTNAME"] != "GROUPDQ" or dq_header["BITPIX"] != 8:
                raise ValueError("Expected group DQ after pixel DQ")
        x0, y0 = origin
        row_bytes = nx*abs(bitpix)//8
        group_bytes = row_bytes*ny
        width = 51
        slopes = np.empty((len(keep), 2, width, width), dtype=np.float32)
        for row, index in enumerate(keep):
            offset = start+index*groups*group_bytes+y0*row_bytes
            raw = get_range(session, filename, offset, 2*group_bytes + width*row_bytes)
            group_images = [np.frombuffer(raw, dtype=">f4" if ramp else ">i2", count=nx*width,
                                          offset=g*group_bytes).reshape(width, nx)[:, x0:x0+width]
                            for g in range(3)]
            counts = np.asarray(group_images, dtype=np.float32)
            if references is not None:
                counts += science["BZERO"]
                invalid = (counts >= saturation) & (saturation > 0)
                counts = np.polynomial.polynomial.polyval(counts-bias, coefficients, tensor=False)/flat
                counts[invalid] = np.nan
            slopes[row] = np.diff(counts, axis=0) / primary["TGROUP"]
            if ramp:
                # Group flags 1, 2 and 4 denote unusable, saturated or jump.
                dq_stride = nx*ny
                quality = get_range(session, filename, dq_start+index*groups*dq_stride+y0*nx,
                                    2*dq_stride+width*nx)
                dq = [np.frombuffer(quality, dtype="u1", count=nx*width,
                                    offset=g*dq_stride).reshape(width, nx)[:, x0:x0+width]
                      for g in range(3)]
                for pair in range(2):
                    slopes[row, pair][((dq[pair] | dq[pair+1]) & 7) != 0] = np.nan
    np.savez_compressed(output, science=slopes, origin=origin, time=times[keep],
                        primary=primary.tostring(), wcs=wcs)
    print(f"{output.name}: {len(keep)} pre-saturation measurements", flush=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--visit", type=int, choices=TIME_SERIES_PRODUCTS, nargs="+", default=(1, 2))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--early", action="store_true")
    parser.add_argument("--ramp", action="store_true")
    parser.add_argument("--references", type=Path)
    parser.add_argument("--stride", type=int, default=3)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    names = []
    for visit in args.visit:
        stem, segments = TIME_SERIES_PRODUCTS[visit]
        names.extend(f"{stem}_00001-seg{segment:03}_{detector}_calints.fits"
                     for segment in range(1, segments+1) for detector in ("nrcb1", "nrcblong"))
    if not all(re.fullmatch("[a-z0-9_.-]+", name) for name in names):
        raise ValueError("Invalid product name")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        if args.early or args.ramp or args.references:
            paths = [args.directory / name.replace("_calints.fits", ".npz")
                     for name in names if "_nrcblong_" in name]
            if args.ramp and args.references:
                parser.error("Use either calibrated ramps or raw reads with references")
            list(pool.map(lambda path: early_groups(path, args.stride, args.ramp, args.references), paths))
        else:
            list(pool.map(lambda name: download(name, args.directory), names))


if __name__ == "__main__":
    main()

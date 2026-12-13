#!/usr/bin/env python
"""Build cloud-masked dry-season false-color Landsat composites per epoch.

Config-driven (same script for Jaipur and Jaisalmer). For each epoch it
searches Microsoft Planetary Computer (free, no auth), loads NIR/Red/Green
over the AOI, cloud-masks (Collection-2 Level-2 QA) and takes the per-pixel
median across the dry-season window, then saves the raw float composite to
data/<epoch>.npz for the renderer to stretch and annotate.

Usage:  python build_composites.py --config config.py
"""
import argparse, importlib.util, pathlib, sys
import numpy as np
import planetary_computer as pc
import pystac_client
from odc.stac import load as odc_load

STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
DRY_MONTHS = {10, 11, 12, 1, 2, 3}


def load_config(path):
    spec = importlib.util.spec_from_file_location("cfg", path)
    cfg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cfg)
    return cfg


def pick_collection(year):
    # MSS (Landsat 1-5) only in Level-1; TM/ETM+/OLI surface reflectance in L2.
    return "landsat-c2-l1" if int(year) < 1985 else "landsat-c2-l2"


def dry_items(cat, coll, bbox, start, end, cloud_lt=60):
    q = {"eo:cloud_cover": {"lt": cloud_lt}} if coll == "landsat-c2-l2" else None
    s = cat.search(collections=[coll], bbox=bbox, datetime=f"{start}/{end}", query=q)
    items = [it for it in s.items() if it.datetime.month in DRY_MONTHS]
    return items


def l2_cloud_mask(qa):
    qa = qa.astype("uint16")
    # bits: 0 fill, 1 dilated cloud, 2 cirrus, 3 cloud, 4 cloud shadow
    bad = np.zeros(qa.shape, bool)
    for b in (0, 1, 2, 3, 4):
        bad |= ((qa >> b) & 1).astype(bool)
    return bad


def build_epoch(cat, coll, cfg, start, end):
    items = dry_items(cat, coll, cfg.BBOX, start, end)
    if not items:
        raise RuntimeError(f"no dry-season scenes for {coll} {start}..{end}")
    bands = ["green", "red", "nir08"] + (["qa_pixel"] if coll == "landsat-c2-l2" else [])
    ds = odc_load(items, bands=bands, crs=cfg.CRS, resolution=cfg.RES,
                  bbox=cfg.BBOX, chunks={}, groupby="solar_day")
    if coll == "landsat-c2-l2":
        bad = l2_cloud_mask(ds["qa_pixel"].values)
    out = {}
    for b in ["green", "red", "nir08"]:
        a = ds[b].values.astype("float32")
        a[a == 0] = np.nan
        if coll == "landsat-c2-l2":
            a = a * 0.0000275 - 0.2            # DN -> surface reflectance
            a[bad] = np.nan
        out[b] = np.nanmedian(a, axis=0)
    # false-color channels: R=NIR, G=Red, B=Green  (vegetation -> red)
    return np.dstack([out["nir08"], out["red"], out["green"]]), len(items)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    data_dir = pathlib.Path(args.config).resolve().parent.parent / "data"
    data_dir.mkdir(exist_ok=True)

    cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)
    for label, start, end in cfg.EPOCHS:
        coll = pick_collection(label)
        rgb, n = build_epoch(cat, coll, cfg, start, end)
        filled = float((~np.isnan(rgb).any(2)).mean())
        np.savez_compressed(data_dir / f"{label}.npz", rgb=rgb.astype("float32"),
                            sensor=("MSS" if coll == "landsat-c2-l1" else "TM/ETM+/OLI"))
        print(f"{label}: {coll} {n:3d} scenes  filled={filled:0.2f}  shape={rgb.shape}",
              flush=True)


if __name__ == "__main__":
    main()

"""COMET LiCSAR girişim görüntülerini indir, 0,02° bloklara indir, sil (ön kayıt: docs/onkayit_insar_zaman.md).

Kullanım: python scripts/insar_indir.py [--cerceve 036D_04976_131313 ...] [--is 8]
Çıktı: data/insar/<çerçeve>/bloklar.npz (görüntü × blok, mm), meta.json
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import logging
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "insar"
BASE = "https://gws-access.jasmin.ac.uk/public/nceo_geohazards"
CEDA = "https://dap.ceda.ac.uk/neodc/comet/data/licsar_products"
FRAMES = {"036D_04976_131313": 36, "138D_04954_131111": 138}
LAMBDA_MM = 55.465763
BLOCK = 20          # 0,001° piksel → 0,02°
MIN_COH = 0.25
MIN_FRAC = 0.30
MAX_BT = 48
log = logging.getLogger("insar")


def curl(url: str, dest: Path | None = None, timeout=300) -> bytes | None:
    args = ["curl", "-sS", "-f", "-L", "-m", str(timeout), "--retry", "3", url]
    if dest is not None:
        args += ["-o", str(dest)]
    r = subprocess.run(args, capture_output=True)
    if r.returncode != 0:
        return None
    return r.stdout if dest is None else b""


def block_median(a: np.ndarray, ok: np.ndarray) -> np.ndarray:
    ny, nx = (a.shape[0] // BLOCK) * BLOCK, (a.shape[1] // BLOCK) * BLOCK
    x = np.where(ok, a, np.nan)[:ny, :nx].reshape(ny // BLOCK, BLOCK, nx // BLOCK, BLOCK)
    x = x.transpose(0, 2, 1, 3).reshape(ny // BLOCK, nx // BLOCK, BLOCK * BLOCK)
    frac = np.isfinite(x).mean(axis=2)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        m = np.nanmedian(x, axis=2)
    m[frac < MIN_FRAC] = np.nan
    return m.astype(np.float32)


def process(args):
    path, cohmask = args
    import rasterio
    try:
        with rasterio.open(path) as r:
            a = r.read(1)
    except Exception:  # bozuk dosya
        return None
    ok = (a != 0) & np.isfinite(a) & cohmask
    return block_median(a * LAMBDA_MM / (4 * np.pi), ok)


def run_frame(frame: str, track: int, n_jobs: int):
    import rasterio
    d = OUT / frame
    d.mkdir(parents=True, exist_ok=True)
    meta_url = f"{BASE}/LiCSAR_products/{track}/{frame}/metadata/{frame}"
    for suf in (".geo.hgt.tif", ".geo.meancoh.12.tif"):
        if not (d / f"{frame}{suf}").exists():
            curl(meta_url + suf, d / f"{frame}{suf}")
    with rasterio.open(d / f"{frame}.geo.meancoh.12.tif") as r:
        coh = r.read(1).astype(float)
        bounds, shape = r.bounds, r.shape
    if coh.max() > 1.5:
        coh = coh / 255.0
    cohmask = coh >= MIN_COH
    with rasterio.open(d / f"{frame}.geo.hgt.tif") as r:
        hgt = r.read(1).astype(float)
    hgt_b = block_median(hgt, np.isfinite(hgt))

    listing = curl(f"{BASE}/LiCSAR_products/{track}/{frame}/interferograms/").decode()
    pairs = sorted(set(re.findall(r'href="(20\d{6}_20\d{6})"', listing)))
    pairs = [p for p in pairs if 0 < (dt.datetime.strptime(p[9:], "%Y%m%d")
                                     - dt.datetime.strptime(p[:8], "%Y%m%d")).days <= MAX_BT]
    cache = d / "parca"
    cache.mkdir(exist_ok=True)
    todo = [p for p in pairs if not (cache / f"{p}.npy").exists() and not (cache / f"{p}.yok").exists()]
    log.info("%s: %d görüntü (≤%d gün), %d indirilecek", frame, len(pairs), MAX_BT, len(todo))
    tmp = Path(tempfile.mkdtemp(prefix="insar_", dir="/tmp"))

    def dl(p):
        url = f"{BASE}/LiCSAR_products.public/{track}/{frame}/interferograms/{p}/{p}.geo.unw.tif"
        f = tmp / f"{p}.tif"
        if curl(url, f) is not None:
            return p, f
        # eski görüntüler CEDA arşivinde (data.ceda.ac.uk → dap.ceda.ac.uk)
        url = f"{CEDA}/{track}/{frame}/{p}/{p}.geo.unw.tif"
        return p, (f if curl(url + "?download=1", f) is not None else None)

    with ThreadPoolExecutor(n_jobs) as tx, ProcessPoolExecutor(4) as px:
        for i in range(0, len(todo), 32):
            got = list(tx.map(dl, todo[i:i + 32]))
            futs = {p: px.submit(process, (f, cohmask)) for p, f in got if f is not None}
            for p, f in got:
                if f is None:
                    (cache / f"{p}.yok").touch()
            for p, fu in futs.items():
                m = fu.result()
                if m is None:
                    (cache / f"{p}.yok").touch()
                else:
                    np.save(cache / f"{p}.npy", m)
                (tmp / f"{p}.tif").unlink(missing_ok=True)
            log.info("%s: %d/%d", frame, min(i + 32, len(todo)), len(todo))

    ok = [p for p in pairs if (cache / f"{p}.npy").exists()]
    D = np.stack([np.load(cache / f"{p}.npy") for p in ok])
    ny, nx = D.shape[1:]
    lon = bounds.left + (np.arange(nx) + 0.5) * BLOCK * (bounds.right - bounds.left) / shape[1]
    lat = bounds.top - (np.arange(ny) + 0.5) * BLOCK * (bounds.top - bounds.bottom) / shape[0]
    np.savez_compressed(d / "bloklar.npz", d=D, pairs=np.array(ok), lon=lon, lat=lat, hgt=hgt_b)
    (d / "meta.json").write_text(json.dumps({"frame": frame, "n_pairs": len(pairs), "n_ok": len(ok)}))
    log.info("%s bitti: %d görüntü, ızgara %dx%d", frame, len(ok), ny, nx)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cerceve", nargs="*", default=list(FRAMES))
    ap.add_argument("--is", dest="n_jobs", type=int, default=8)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    for f in a.cerceve:
        run_frame(f, FRAMES[f], a.n_jobs)


if __name__ == "__main__":
    main()

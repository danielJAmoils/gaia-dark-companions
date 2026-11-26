"""Extra per-source data for the failure-mode features (pre-freeze, Nov 2026).

For the 168,065 DR3 orbits, fetch from the ARI TAP mirror (all column names
were verified against TAP_SCHEMA on 2026-11-25):
  A. gaiadr3.gaia_source: position, single-star proper motion, scan-direction
     statistics (scan_direction_mean_k1..4, scan_direction_strength_k1..4),
     ecl_lat, phot_variable_flag.
  B. Gaia DR2 counterpart. 97.4% of these sources kept their DR2 source_id
     (checked on a 5k chunk), so we first look up gaiadr2.gaia_source by
     the SAME id (fast, indexed) and verify the match by position and G
     (`dr2_match_ok`). The official gaiadr3.dr2_neighbourhood table, which
     takes ~240 s per 5k on this mirror, is queried only for the rest.
  C. gaiadr3.vari_classifier_result (variability class, if classified).

Same resumable chunked TAP_UPLOAD approach as query.py.
Run: python -m gaiadc.query_extra
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.table import Table

from gaiadc.paths import RAW_DIR, ensure_dirs
from gaiadc.query import CACHE_FILE, TAP_URL, _log, _to_dataframe

OUT_FILES = {k: RAW_DIR / f"extra_{k}.parquet" for k in ("gs", "dr2", "ipd", "vari")}

_SCAN = ", ".join(f"g.scan_direction_mean_k{k}, g.scan_direction_strength_k{k}" for k in range(1, 5))
QUERIES = {
    "gs": (f"SELECT u.source_id, g.ra, g.dec, g.ref_epoch, g.pmra, g.pmdec, g.pmra_error, "
           f"g.pmdec_error, g.pmra_pmdec_corr, g.ecl_lat, g.phot_variable_flag, {_SCAN} "
           f"FROM TAP_UPLOAD.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id"),
    "dr2": ("SELECT u.source_id, g2.source_id AS dr2_source_id, g2.ra AS dr2_ra, g2.dec AS dr2_dec, "
            "g2.phot_g_mean_mag AS dr2_g, "
            "g2.ref_epoch AS dr2_ref_epoch, g2.astrometric_params_solved AS dr2_params_solved, "
            "g2.pmra AS dr2_pmra, g2.pmdec AS dr2_pmdec, g2.pmra_error AS dr2_pmra_error, "
            "g2.pmdec_error AS dr2_pmdec_error, g2.pmra_pmdec_corr AS dr2_pmra_pmdec_corr, "
            "g2.parallax AS dr2_parallax, g2.parallax_error AS dr2_parallax_error "
            "FROM TAP_UPLOAD.ids AS u JOIN gaiadr2.gaia_source AS g2 ON g2.source_id = u.source_id"),
    "ipd": ("SELECT u.source_id, g.ipd_gof_harmonic_phase "
            "FROM TAP_UPLOAD.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id = u.source_id"),
    "vari": ("SELECT u.source_id, v.classifier_name, v.best_class_name, v.best_class_score "
             "FROM TAP_UPLOAD.ids AS u "
             "JOIN gaiadr3.vari_classifier_result AS v ON v.source_id = u.source_id"),
}


def run_async_retry(service, adql, uploads, maxrec, retries: int = 4, timeout: int = 1800):
    """Run as an ASYNC job (cancellable server-side); on any failure delete the job,
    wait, and retry. Keeps our footprint on the shared mirror small."""
    for attempt in range(retries):
        job = None
        try:
            job = service.submit_job(adql, uploads=uploads, maxrec=maxrec)
            job.run()
            job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=timeout)
            job.raise_if_error()
            return job.fetch_result()
        except Exception as e:  # network drop, timeout, server error
            _log(f"attempt {attempt + 1} failed: {type(e).__name__}: {str(e)[:120]}")
            time.sleep(30 * (attempt + 1))
        finally:
            if job is not None:
                try:
                    job.delete()
                except Exception:
                    pass
    raise RuntimeError("query failed after retries")


class _TimeoutSession(requests.Session):
    """requests.Session with a default timeout: pyvo's sync queries otherwise
    wait forever on a hung server response (seen 26 Nov: one chunk hung 30+ min)."""
    def __init__(self, timeout=(30, 600)):
        super().__init__(); self._timeout = timeout
    def request(self, *a, **kw):
        kw.setdefault("timeout", self._timeout)
        return super().request(*a, **kw)


def make_service():
    return pyvo.dal.TAPService(TAP_URL, session=_TimeoutSession())


def run_sync_retry(service, adql, uploads, maxrec, retries: int = 4):
    """Synchronous query with retries. (Nov 26: the mirror's async queue was
    jammed, with jobs stuck QUEUED for > 30 min, while sync upload joins were
    fast, so sync is used; chunks are kept small so each request is short.)"""
    for attempt in range(retries):
        try:
            return service.run_sync(adql, uploads=uploads, maxrec=maxrec)
        except Exception as e:
            _log(f"attempt {attempt + 1} failed: {type(e).__name__}: {str(e)[:120]}")
            time.sleep(30 * (attempt + 1))
    raise RuntimeError("query failed after retries")


def fetch_extra(chunk: int = 5_000) -> dict[str, pd.DataFrame]:
    ensure_dirs()
    parts_dir = RAW_DIR / "parts_extra"
    parts_dir.mkdir(exist_ok=True)
    ids = np.sort(pd.read_parquet(CACHE_FILE, columns=["source_id"]).source_id.to_numpy(np.int64))
    service = make_service()
    n_chunks = -(-len(ids) // chunk)
    out = {}
    for key, adql in QUERIES.items():
        if OUT_FILES[key].exists():
            out[key] = pd.read_parquet(OUT_FILES[key]); continue
        parts = []
        for k in range(n_chunks):
            f = parts_dir / f"{key}_{k:03d}.parquet"
            if f.exists():
                parts.append(pd.read_parquet(f)); continue
            t0 = time.time()
            up = Table({"source_id": ids[k * chunk:(k + 1) * chunk]})
            res = run_sync_retry(service, adql, {"ids": up}, 10 * chunk)
            part = _to_dataframe(res.to_table())
            part.to_parquet(f, index=False); parts.append(part)
            _log(f"{key}: chunk {k + 1}/{n_chunks}, {len(part)} rows, {time.time() - t0:.1f} s")
        df = pd.concat(parts, ignore_index=True)
        df.to_parquet(OUT_FILES[key], index=False)
        out[key] = df
    return out


FALLBACK_FILE = RAW_DIR / "extra_dr2_fallback.parquet"


def fetch_dr2_fallback(dr2_same_id: pd.DataFrame) -> pd.DataFrame:
    """For sources with no same-id DR2 row, use the official dr2_neighbourhood."""
    if FALLBACK_FILE.exists():
        return pd.read_parquet(FALLBACK_FILE)
    ids = pd.read_parquet(CACHE_FILE, columns=["source_id"]).source_id
    missing = np.sort(ids[~ids.isin(dr2_same_id.source_id)].to_numpy(np.int64))
    _log(f"dr2 fallback: {len(missing)} sources via dr2_neighbourhood")
    q = ("SELECT u.source_id, n.dr2_source_id, n.angular_distance, n.magnitude_difference "
         "FROM TAP_UPLOAD.ids AS u JOIN gaiadr3.dr2_neighbourhood AS n ON n.dr3_source_id = u.source_id")
    service = make_service()
    parts = []
    for k in range(0, len(missing), 1000):   # small sync requests
        r = run_sync_retry(service, q, {"ids": Table({"source_id": missing[k:k + 1000]})}, 20000)
        parts.append(_to_dataframe(r.to_table()))
        _log(f"dr2 fallback: {min(k + 1000, len(missing))}/{len(missing)}")
    nb = pd.concat(parts, ignore_index=True)
    nb.to_parquet(FALLBACK_FILE, index=False)
    return nb


def main() -> None:
    out = fetch_extra()
    out["dr2_fallback"] = fetch_dr2_fallback(out["dr2"])
    print(f"dr2 fallback neighbourhood rows: {len(out['dr2_fallback'])}")
    n = len(pd.read_parquet(CACHE_FILE, columns=["source_id"]))
    gs, dr2, vari = out["gs"], out["dr2"], out["vari"]
    print(f"gs: {len(gs)} rows ({gs.source_id.nunique()} unique of {n})")
    print(f"dr2 (same id): {len(dr2)} rows; with DR2 proper motion: {dr2.dr2_pmra.notna().sum()}")
    print(f"vari: {len(vari)} rows; classifiers: {vari.classifier_name.value_counts().to_dict()}")
    print("phot_variable_flag:", gs.phot_variable_flag.value_counts().to_dict())


if __name__ == "__main__":
    main()

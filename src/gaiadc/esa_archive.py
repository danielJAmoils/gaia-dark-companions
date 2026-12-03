"""Authenticated queries to the ESA Gaia archive (own job queue instead of the shared anonymous one).

Credentials come from GAIA_USER / GAIA_PASS, either in the environment or in a `.env` file at the
repository root (gitignored). They are never printed or logged.
"""
from __future__ import annotations

import os

from gaiadc.paths import REPO_ROOT

_LOGGED_IN = False


def load_env(path=REPO_ROOT / ".env") -> list[str]:
    """Read KEY=VALUE lines into os.environ (existing variables win). Returns the key NAMES found."""
    keys = []
    if path.exists():
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            k, v = k.strip(), v.strip().strip('"').strip("'")
            os.environ.setdefault(k, v)
            keys.append(k)
    return keys


def _retry(fn, n: int = 6, wait: float = 20.0):
    import time
    for k in range(n):
        try:
            return fn()
        except Exception as e:
            if k == n - 1:
                raise
            print(f"  esa_archive retry {k + 1}: {type(e).__name__}: {str(e)[:80]}", flush=True)
            time.sleep(wait * (k + 1))


def gaia():
    """Logged-in astroquery Gaia handle."""
    global _LOGGED_IN
    from astroquery.gaia import Gaia
    if not _LOGGED_IN:
        load_env()
        user, pw = os.environ.get("GAIA_USER"), os.environ.get("GAIA_PASS")
        if not user or not pw:
            raise RuntimeError("GAIA_USER / GAIA_PASS not set (environment or .env)")
        _retry(lambda: Gaia.login(user=user, password=pw))
        _LOGGED_IN = True
    return Gaia


def run(query: str, upload=None, upload_name: str = "ids"):
    """Async job on the ESA archive; `upload` is an astropy Table. Returns a pandas DataFrame
    with byte strings decoded."""
    from gaiadc.query import _to_dataframe
    g = gaia()
    kw = {}
    if upload is not None:
        import tempfile, pathlib
        tmp = pathlib.Path(tempfile.mkdtemp()) / f"{upload_name}.xml"
        upload.write(tmp, format="votable", overwrite=True)
        kw = {"upload_resource": str(tmp), "upload_table_name": upload_name}
    def attempt():
        global _LOGGED_IN
        try:
            return gaia().launch_job_async(query, dump_to_file=False, **kw)
        except Exception as e:
            if "401" in str(e):          # session expired during a long run: log in again, then retry
                _LOGGED_IN = False
            raise
    job = _retry(attempt)
    return _to_dataframe(job.get_results())

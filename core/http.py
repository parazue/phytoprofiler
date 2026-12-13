"""HTTP fetching with retries, a disk cache of raw downloads, and an access log.

Every response is saved under cache/<source>/ so original downloads are kept
separately from processed files (reproducibility checklist).
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import urlparse

import requests

USER_AGENT = "PhytoProfiler/1.0 (academic phytochemical profiling; python-requests)"


class Fetcher:
    def __init__(self, cache_dir: str | Path = "cache", delay: float = 0.25,
                 use_cache: bool = True, timeout: int = 60):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.delay = delay
        self.use_cache = use_cache
        self.timeout = timeout
        self.log: list[dict] = []
        self.offline = False          # confidential mode: never contact outside servers
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": USER_AGENT})
        self._lock = threading.Lock()
        self._next_slot: dict[str, float] = {}
        # stricter per-host spacing (seconds) for servers with published limits
        self.host_interval = {"pubchem.ncbi.nlm.nih.gov": 0.22, "query.wikidata.org": 1.0,
                              "www.ebi.ac.uk": 0.15, "rest.kegg.jp": 0.35}

    def _wait_turn(self, url: str):
        """Per-host rate limit, safe across threads."""
        host = urlparse(url).netloc
        gap = max(self.delay, self.host_interval.get(host, 0.0))
        with self._lock:
            now = time.monotonic()
            slot = max(now, self._next_slot.get(host, 0.0))
            self._next_slot[host] = slot + gap
        if slot > now:
            time.sleep(slot - now)

    def pmap(self, func, items, workers: int = 4):
        """Run func(item) in threads; yields (index, result) as they finish.
        Streamlit calls must stay in the caller (main thread)."""
        items = list(items)
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(func, it): i for i, it in enumerate(items)}
            for f in as_completed(futs):
                try:
                    yield futs[f], f.result()
                except Exception as e:  # noqa: BLE001
                    yield futs[f], {"_error": str(e)[:200]}

    # ------------------------------------------------------------------
    def _path(self, source: str, url: str, params, as_json: bool) -> Path:
        key = hashlib.sha1((url + json.dumps(params or {}, sort_keys=True)).encode()).hexdigest()
        d = self.cache_dir / source
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{key}.{'json' if as_json else 'txt'}"

    def _record(self, source, url, params, status, note=""):
        self.log.append(  # list.append is thread-safe in CPython
{
            "time_utc": _dt.datetime.utcnow().isoformat(timespec="seconds"),
            "source": source, "url": url,
            "params": json.dumps(params) if params else "",
            "status": status, "note": note,
        })

    def get(self, url: str, params: dict | None = None, source: str = "misc",
            as_json: bool = True, headers: dict | None = None, retries: int = 3,
            timeout: int | None = None):
        """Return parsed JSON / text, or None on failure (never raises)."""
        path = self._path(source, url, params, as_json)
        if self.use_cache and path.exists():
            self._record(source, url, params, "cache")
            txt = path.read_text(encoding="utf-8")
            try:
                return json.loads(txt) if as_json else txt
            except json.JSONDecodeError:
                pass
        if self.offline:
            self._record(source, url, params, "blocked (confidential mode)")
            return None
        last = ""
        for attempt in range(retries):
            try:
                self._wait_turn(url)
                r = self.session.get(url, params=params, headers=headers,
                                     timeout=timeout or self.timeout)
                if r.status_code == 404:
                    self._record(source, url, params, 404)
                    return None
                if r.status_code in (429, 500, 502, 503, 504):
                    last = f"HTTP {r.status_code}"
                    time.sleep(2 ** attempt)
                    continue
                if r.status_code >= 400:
                    self._record(source, url, params, r.status_code, r.text[:200])
                    return None
                r.encoding = r.encoding or "utf-8"
                txt = r.text
                data = r.json() if as_json else txt
                path.write_text(txt, encoding="utf-8")
                self._record(source, url, params, r.status_code)
                return data
            except (requests.RequestException, ValueError) as e:
                last = str(e)[:200]
                time.sleep(2 ** attempt)
        self._record(source, url, params, "failed", last)
        return None

    def post(self, url: str, data: dict | None = None, json_body: dict | None = None, source: str = "misc",
             retries: int = 3, timeout: int | None = None):
        """POST returning parsed JSON (or None). Cached on url + body."""
        body = json_body if json_body is not None else data
        path = self._path(source, url, {"_post": body}, True)
        if self.use_cache and path.exists():
            self._record(source, url, body, "cache")
            try:
                return json.loads(path.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                pass
        if self.offline:
            self._record(source, url, body, "blocked (confidential mode)")
            return None
        last = ""
        for attempt in range(retries):
            try:
                self._wait_turn(url)
                r = self.session.post(url, data=data, json=json_body, timeout=timeout or self.timeout)
                if r.status_code in (429, 500, 502, 503, 504):
                    last = f"HTTP {r.status_code}"
                    time.sleep(2 ** attempt)
                    continue
                if r.status_code >= 400:
                    self._record(source, url, body, r.status_code, r.text[:200])
                    return None
                out = r.json()
                path.write_text(r.text, encoding="utf-8")
                self._record(source, url, body, r.status_code)
                return out
            except (requests.RequestException, ValueError) as e:
                last = str(e)[:200]
                time.sleep(2 ** attempt)
        self._record(source, url, body, "failed", last)
        return None


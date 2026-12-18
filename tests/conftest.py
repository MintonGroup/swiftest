"""
Pytest configuration and offline JPL/Horizons HTTP response replay.

By default, tests replay recorded JPL/Horizons responses from ``tests/fixtures/horizons_responses.json.gz`` so the suite runs
fast, deterministically, and without hitting JPL rate limits under parallel ``pytest-xdist`` execution.

- Mark a test with ``@pytest.mark.live_horizons`` to bypass the recorded responses and query the live JPL/Horizons API.
- Set ``SWIFTEST_RECORD_HORIZONS=1`` (running without ``-n``) to record any new or updated JPL/Horizons queries into
  ``tests/fixtures/horizons_responses.json.gz``.
"""

from __future__ import annotations

import functools
import gzip
import importlib.util
import json
import os
import re
import time
from pathlib import Path
from typing import TYPE_CHECKING
from urllib.parse import urlencode

import pytest

if TYPE_CHECKING:
    import requests
    from astroquery.query import AstroQuery, BaseQuery

FIXTURE_PATH = Path(__file__).resolve().parent / "fixtures" / "horizons_responses.json.gz"


@functools.lru_cache(maxsize=1)
def _get_astroquery() -> tuple[type[AstroQuery], type[BaseQuery], object]:
    from astroquery.query import AstroQuery, BaseQuery

    return AstroQuery, BaseQuery, BaseQuery._request


def _canonical_key(method: str, url: str, params: dict | None) -> str:
    normalized = []
    for k, v in (params or {}).items():
        ks, vs = str(k), str(v)
        if ks in {"START_TIME", "STOP_TIME"}:
            vs = re.sub(r"(T\d{2}:\d{2}:\d{2})\.\d+", r"\1", vs)
        normalized.append((ks, vs))
    # astroquery before 0.4.11 leaves out VEC_TABLE, whose Horizons default (3) newer versions send
    if dict(normalized).get("EPHEM_TYPE") == "VECTORS" and "VEC_TABLE" not in dict(normalized):
        normalized.append(("VEC_TABLE", "3"))
    normalized.sort()
    return f"{method.upper()} {url}?{urlencode(normalized)}"


@functools.lru_cache(maxsize=1)
def _load_recorded_responses() -> dict[str, dict[str, object]]:
    if not FIXTURE_PATH.exists():
        return {}
    with gzip.open(FIXTURE_PATH, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _save_recorded_responses(data: dict[str, dict[str, object]]) -> None:
    FIXTURE_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = FIXTURE_PATH.with_suffix(".tmp.gz")
    payload = json.dumps(dict(sorted(data.items())), indent=0, sort_keys=True).encode("utf-8")
    with tmp_path.open("wb") as raw_fh, gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh:
        gz_fh.write(payload)
    tmp_path.replace(FIXTURE_PATH)


def _build_response(url: str, params: dict | None, entry: dict[str, object]) -> requests.Response:
    import requests  # only with swiftest[horizons], which the replay needs anyway

    resp = requests.Response()
    resp.status_code = int(entry["status_code"])
    text = str(entry["text"])
    resp._content = text.encode("utf-8")
    resp.encoding = "utf-8"
    query_str = urlencode(list((params or {}).items()))
    resp.url = f"{url}?{query_str}" if query_str else url
    resp.headers["Content-Type"] = "text/plain; charset=utf-8"
    return resp


@pytest.fixture(autouse=True)
def _replay_horizons_responses(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    if importlib.util.find_spec("astroquery") is None or (
        request.node.cls is not None and request.node.cls.__name__ == "TestSmoke"
    ):
        return

    AstroQuery, BaseQuery, orig_basequery_request = _get_astroquery()
    record_mode = os.environ.get("SWIFTEST_RECORD_HORIZONS") == "1"

    if request.node.get_closest_marker("live_horizons") is not None and not record_mode:
        # Force live network query without astroquery's local disk cache so the live check is genuine.
        def _live_request(self: BaseQuery, method: str, url: str, *args: object, **kwargs: object) -> object:
            if "horizons" in url:
                kwargs["cache"] = False
            return orig_basequery_request(self, method, url, *args, **kwargs)

        monkeypatch.setattr(BaseQuery, "_request", _live_request)
        return

    def _mock_or_record_request(
        self: BaseQuery,
        method: str,
        url: str,
        params: dict | None = None,
        data: object = None,
        headers: object = None,
        files: object = None,
        save: bool = False,
        savedir: str = "",
        timeout: object = None,
        cache: object = None,
        stream: bool = False,
        auth: object = None,
        continuation: bool = True,
        verify: bool = True,
        allow_redirects: bool = True,
        json: object = None,
        return_response_on_save: bool = False,
    ) -> object:
        if "horizons" not in url or save:
            return orig_basequery_request(
                self,
                method,
                url,
                params=params,
                data=data,
                headers=headers,
                files=files,
                save=save,
                savedir=savedir,
                timeout=timeout,
                cache=cache,
                stream=stream,
                auth=auth,
                continuation=continuation,
                verify=verify,
                allow_redirects=allow_redirects,
                json=json,
                return_response_on_save=return_response_on_save,
            )

        key = _canonical_key(method, url, params)
        recorded = _load_recorded_responses()
        if key in recorded:
            self._last_query = AstroQuery(
                method, url, params=params, data=data, headers=headers, files=files, timeout=timeout, json=json
            )
            return _build_response(url, params, recorded[key])

        if not record_mode:
            msg = (
                f"Unrecorded JPL/Horizons HTTP request: {key}\n"
                "Re-run pytest with SWIFTEST_RECORD_HORIZONS=1 (without -n) to record it, "
                "or decorate the test with @pytest.mark.live_horizons."
            )
            raise AssertionError(msg)

        # Record live response with retry on transient 5xx/429 rate-limiting
        resp = None
        for attempt in range(1, 7):
            resp = orig_basequery_request(
                self,
                method,
                url,
                params=params,
                data=data,
                headers=headers,
                files=files,
                save=False,
                savedir=savedir,
                timeout=timeout,
                cache=False,
                stream=stream,
                auth=auth,
                continuation=continuation,
                verify=verify,
                allow_redirects=allow_redirects,
                json=json,
                return_response_on_save=return_response_on_save,
            )
            if resp.status_code not in {429, 500, 502, 503, 504}:
                break
            time.sleep(min(20.0, 2.0**attempt))

        assert resp is not None and resp.status_code == 200, f"Failed recording {key}: HTTP {getattr(resp, 'status_code', None)}"
        recorded[key] = {"status_code": resp.status_code, "text": resp.text}
        _save_recorded_responses(recorded)
        return resp

    monkeypatch.setattr(BaseQuery, "_request", _mock_or_record_request)

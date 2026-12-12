"""Pins the rewritten net.py against the frozen pre-rewrite copy."""
import io
import logging
import urllib.error

import pytest

import net_reference as old
from vspipeline import net as new


class Resp:
    def __init__(self, status, content=b"ok"):
        self.status_code, self.content = status, content

    def raise_for_status(self):
        if self.status_code >= 400:
            raise OSError(f"HTTP {self.status_code}")


def _script(steps):
    """Fake requests.get/urlopen stepping through exceptions or statuses."""
    calls = []

    def step(url, timeout=None):
        calls.append((url, timeout))
        s = steps[min(len(calls), len(steps)) - 1]
        if isinstance(s, BaseException):
            raise s
        return s
    return step, calls


def _run(mod, monkeypatch, caplog, steps, mode, **kw):
    step, calls = _script(steps)
    sleeps = []
    monkeypatch.setattr(mod.time, "sleep", sleeps.append)
    if mode == "requests":
        monkeypatch.setattr(mod, "requests", type("R", (), {"get": staticmethod(step)}))
    else:
        class Ctx:
            def __init__(self, r): self.r = r
            def __enter__(self): return io.BytesIO(self.r)
            def __exit__(self, *a): return False

        def urlopen(url, timeout=None):
            r = step(url, timeout)
            return Ctx(r)
        monkeypatch.setattr(mod, "requests", None)
    if mode == "urllib":
        monkeypatch.setattr(mod.urllib.request, "urlopen", urlopen)
    caplog.clear()
    with caplog.at_level(logging.DEBUG):
        try:
            res = ("ok", mod._http_get_bytes("http://h/x", **kw))
        except BaseException as e:
            res = ("err", type(e).__name__, str(e))
    logs = [r.getMessage() for r in caplog.records if "HTTP attempt" in r.getMessage()]
    return res, calls, sleeps, logs


def _http_err(code):
    return urllib.error.HTTPError("http://h/x", code, "m", {}, None)


CASES = {
    "requests": [
        [Resp(200, b"d")],
        [Resp(503), Resp(200, b"d")],
        [Resp(503)] * 5,
        [Resp(404)],
        [ConnectionError("reset"), OSError("again"), Resp(200)],
        [RuntimeError("boom")] * 3,
        [ValueError("not retried")],
        [Resp(429), Resp(500), Resp(502)],
    ],
    "urllib": [
        [b"d"],
        [_http_err(500), b"d"],
        [_http_err(404)],
        [_http_err(502)] * 4,
        [urllib.error.URLError("dns"), b"d"],
    ],
}


@pytest.mark.parametrize("mode", CASES)
@pytest.mark.parametrize("kw", [{}, {"retries": 1}, {"retries": 0}, {"retries": -2},
                                {"retries": 5, "backoff": 0.25}, {"timeout": 7}])
def test_matches_reference(monkeypatch, caplog, mode, kw):
    for steps in CASES[mode]:
        o = _run(old, monkeypatch, caplog, list(steps), mode, **kw)
        n = _run(new, monkeypatch, caplog, list(steps), mode, **kw)
        assert o == n


def test_no_library(monkeypatch):
    for mod in (old, new):
        monkeypatch.setattr(mod, "requests", None)
        monkeypatch.setattr(mod, "urllib", None)
        with pytest.raises(RuntimeError, match="No HTTP library available"):
            mod._http_get_bytes("http://x", retries=1)


def test_constants_match():
    assert (old.DEFAULT_RETRIES, old.DEFAULT_BACKOFF, old.RETRYABLE_STATUS) == \
           (new.DEFAULT_RETRIES, new.DEFAULT_BACKOFF, new.RETRYABLE_STATUS)


def test_404_is_retried_like_the_original(monkeypatch, caplog):
    """requests' and urllib's HTTPError are OSErrors, so a 404 gets every attempt."""
    for mod in (old, new):
        _, calls, sleeps, _ = _run(mod, monkeypatch, caplog, [Resp(404)], "requests")
        assert len(calls) == 3 and sleeps == [1.0, 2.0]


@pytest.fixture(autouse=True)
def _logging_enabled():
    # test_e2e disables logging process-wide; without this the log assertions here go vacuous
    prev = logging.root.manager.disable
    logging.disable(logging.NOTSET)
    yield
    logging.disable(prev)

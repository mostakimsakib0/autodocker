"""HTTP fetching with retry and exponential backoff."""
import logging
import time
from typing import Optional

try:
    import requests
except ModuleNotFoundError:
    requests = None

try:
    import urllib.request
    import urllib.error
except ImportError:  # pragma: no cover
    urllib = None

logger = logging.getLogger(__name__)

# Retried: these statuses and any OSError/RuntimeError. requests' and urllib's HTTPError
# are OSErrors, so a 404 is retried too (3 attempts, 1s + 2s of backoff).
DEFAULT_RETRIES = 3
DEFAULT_BACKOFF = 1.0  # seconds; doubled per attempt
RETRYABLE_STATUS = {429, 500, 502, 503, 504}


class _RetryableHTTPError(Exception):
    pass


def _http_get_once(url: str, timeout: int = 30) -> bytes:
    if requests is not None:
        resp = requests.get(url, timeout=timeout)
        if resp.status_code in RETRYABLE_STATUS:
            raise _RetryableHTTPError(f"HTTP {resp.status_code} from {url}")
        resp.raise_for_status()
        return resp.content
    if urllib is None:
        raise RuntimeError("No HTTP library available (requests/urllib)")
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            return resp.read()
    except urllib.error.HTTPError as e:
        if e.code in RETRYABLE_STATUS:
            raise _RetryableHTTPError(f"HTTP {e.code} from {url}") from e
        raise


def _http_get_bytes(url: str, timeout: int = 30,
                    retries: Optional[int] = None,
                    backoff: float = DEFAULT_BACKOFF) -> bytes:
    attempts = DEFAULT_RETRIES if retries is None else max(1, retries)
    for attempt in range(1, attempts + 1):
        try:
            return _http_get_once(url, timeout=timeout)
        # requests and urllib errors are OSError subclasses
        except (_RetryableHTTPError, OSError, RuntimeError) as e:
            if attempt == attempts:
                raise
            sleep_for = backoff * (2 ** (attempt - 1))
            logger.debug(
                f"HTTP attempt {attempt}/{attempts} failed for {url}: {e}; "
                f"retrying in {sleep_for:.1f}s")
            time.sleep(sleep_for)

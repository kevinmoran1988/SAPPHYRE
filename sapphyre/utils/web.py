from time import sleep

import requests

from .core import logerr, logv


def fetch_url(url, attempts=3, backoff=1.0, timeout=30):
    """GET ``url``, retrying transient network failures.

    Network calls are the one genuinely transient failure class in the pipeline
    (timeouts, dropped connections, rate limits), so this is the only place a
    retry is warranted.  Returns the ``requests.Response`` on success (any HTTP
    status -- the caller inspects/parses it as before), or ``None`` after
    exhausting ``attempts``, logging the final failure via ``logerr``.
    """
    for attempt in range(1, attempts + 1):
        try:
            return requests.get(url, timeout=timeout)
        except requests.RequestException:
            if attempt < attempts:
                logv(
                    f"Network fetch failed ({url}); retrying {attempt}/{attempts - 1}",
                    level=1,
                )
                sleep(backoff * attempt)
            else:
                logerr(f"Network fetch failed after {attempts} attempts: {url}")
    return None

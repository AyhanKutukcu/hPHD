"""Minimal client for the private OligoScout instance used by hPHD.

OligoScout (https://oligoscout.org) supplies nearest-neighbour thermodynamics,
dimer/hairpin checks and GRCh38-wide virtual PCR. hPHD talks to a private,
localhost-only instance configured by two environment variables (set in
/etc/hphd.env on the server):

    OLIGOSCOUT_URL    e.g. http://127.0.0.1:8767
    OLIGOSCOUT_TOKEN  bearer token of that instance

Every call degrades gracefully: if OligoScout is not configured or does not
answer, callers get an OligoScoutUnavailable error and report the check as
"not evaluated" instead of failing the page.
"""

import json
import os
import urllib.error
import urllib.request


class OligoScoutUnavailable(RuntimeError):
    pass


def configured():
    return bool(os.getenv("OLIGOSCOUT_URL", "").strip())


def call(tool, arguments, timeout=180):
    base = os.getenv("OLIGOSCOUT_URL", "").strip().rstrip("/")
    if not base:
        raise OligoScoutUnavailable("OligoScout is not configured (OLIGOSCOUT_URL).")
    request = urllib.request.Request(
        f"{base}/api/tools/{tool}",
        data=json.dumps(arguments).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {os.getenv('OLIGOSCOUT_TOKEN', '').strip()}",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:300]
        raise OligoScoutUnavailable(f"OligoScout {tool} failed ({exc.code}): {detail}") from exc
    except (urllib.error.URLError, TimeoutError, OSError, json.JSONDecodeError) as exc:
        raise OligoScoutUnavailable(f"OligoScout {tool} did not answer: {exc}") from exc
    result = payload.get("result") or {}
    if isinstance(result, dict) and result.get("error"):
        raise OligoScoutUnavailable(f"OligoScout {tool}: {result['error']}")
    return result


def unwrap_job(result):
    """(status, structured_result_or_None, job_id_or_None) for a job-capable tool."""
    if result.get("status") == "running":
        return "running", None, result.get("job_id")
    if result.get("status") == "done":
        return "done", result.get("result") or {}, None
    return "done", result, None


def job_status(job_id, timeout=30):
    return call("oligoscout_job_status", {"job_id": job_id}, timeout=timeout)

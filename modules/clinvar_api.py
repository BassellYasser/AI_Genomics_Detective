"""Data access layer: talks to NCBI E-utilities (ClinVar). No UI code here."""
from datetime import datetime, timezone

import requests

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TIMEOUT_SECONDS = 15
TOOL_NAME = "ai_genomics_detective"


class ClinVarError(Exception):
    """Base class for retrieval errors with a user-friendly message."""


class RecordNotFound(ClinVarError):
    pass


class NetworkProblem(ClinVarError):
    pass


class RateLimited(ClinVarError):
    pass


class ApiProblem(ClinVarError):
    pass


def fetch_clinvar_summary(variation_id: str, api_key: str | None = None,
                          email: str | None = None, session=None) -> dict:
    """Fetch the ESummary JSON for a ClinVar Variation ID.

    In ClinVar's Entrez database the UID equals the Variation ID.
    Returns {"raw": <json>, "retrieved_at": <ISO UTC>, "request_url": <str>}.
    """
    http = session or requests
    params = {"db": "clinvar", "id": variation_id, "retmode": "json", "tool": TOOL_NAME}
    if api_key:
        params["api_key"] = api_key
    if email:
        params["email"] = email

    try:
        resp = http.get(f"{EUTILS_BASE}/esummary.fcgi", params=params, timeout=TIMEOUT_SECONDS)
    except requests.exceptions.Timeout as exc:
        raise NetworkProblem("انتهت مهلة الاتصال بـ NCBI. جرّب مرة تانية بعد شوية.") from exc
    except requests.exceptions.RequestException as exc:
        raise NetworkProblem("تعذّر الاتصال بـ NCBI. اتأكد من الإنترنت وجرّب تاني.") from exc

    if resp.status_code == 429:
        raise RateLimited("NCBI رفض الطلب بسبب كثرة الطلبات (rate limit). استنى لحظات وجرّب تاني.")
    if resp.status_code != 200:
        raise ApiProblem(f"NCBI رجّع حالة غير ناجحة (HTTP {resp.status_code}).")

    try:
        raw = resp.json()
    except ValueError as exc:
        raise ApiProblem("رد NCBI مش بصيغة JSON متوقعة.") from exc

    return {
        "raw": raw,
        "retrieved_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "request_url": getattr(resp, "url", None) or f"{EUTILS_BASE}/esummary.fcgi",
    }

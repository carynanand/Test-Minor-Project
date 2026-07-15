"""
Simple file-based JSON cache for API results.
Avoids hammering upstream APIs on repeat queries.
TTL is configurable per key; default is 6 hours.
"""

import json
import hashlib
import logging
import time
from pathlib import Path

logger = logging.getLogger(__name__)

CACHE_DIR = Path(__file__).resolve().parent.parent / "cache_data"
CACHE_DIR.mkdir(exist_ok=True)

DEFAULT_TTL = 60 * 60 * 6  # 6 hours


def _key_path(key: str) -> Path:
    safe = hashlib.sha256(key.encode()).hexdigest()
    return CACHE_DIR / f"{safe}.json"


def cache_get(key: str) -> dict | None:
    """Return cached value if it exists and is not expired, else None."""
    path = _key_path(key)
    try:
        if not path.exists():
            return None
        with path.open() as f:
            entry = json.load(f)
        if time.time() > entry.get("expires_at", 0):
            path.unlink(missing_ok=True)
            return None
        return entry["data"]
    except Exception as e:
        logger.warning("Cache read error for %s: %s", key, e)
        return None


def cache_set(key: str, data: dict, ttl: int = DEFAULT_TTL) -> None:
    """Write data to cache with an expiry timestamp."""
    path = _key_path(key)
    try:
        with path.open("w") as f:
            json.dump({"expires_at": time.time() + ttl, "data": data}, f)
    except Exception as e:
        logger.warning("Cache write error for %s: %s", key, e)


def cache_delete(key: str) -> None:
    _key_path(key).unlink(missing_ok=True)


def cache_stats() -> dict:
    """Return count and total size of cached entries."""
    files = list(CACHE_DIR.glob("*.json"))
    total_bytes = sum(f.stat().st_size for f in files)
    valid = 0
    expired = 0
    now = time.time()
    for f in files:
        try:
            with f.open() as fh:
                entry = json.load(fh)
            if now < entry.get("expires_at", 0):
                valid += 1
            else:
                expired += 1
        except Exception:
            expired += 1
    return {"total": len(files), "valid": valid, "expired": expired, "size_kb": round(total_bytes / 1024, 1)}


def cache_clear_all() -> int:
    """Delete all cache files. Returns number deleted."""
    count = 0
    for f in CACHE_DIR.glob("*.json"):
        f.unlink(missing_ok=True)
        count += 1
    return count

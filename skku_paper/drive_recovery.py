"""Restore immutable SKKU backups via a read-only Drive transport.

No production writes. Credentials and file IDs are supplied at runtime.
"""
import hashlib
import json
import os
import re
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from verify_complete_source import SOURCES, CORE_SHA, verify as verify_source
from verify_recovery_archives import SPECS, verify as verify_core

CORE = "SKKU_core_recovery_20261130.zip"
INNER = {
    "15324472840": "skku-pubmed-scaleout-final-5000-15324472840.zip",
    "15324044743": "skku-staging-5004-15324044743.zip",
    "15336101111": "skku-staging-date-qc-15336101111.zip",
}
EXPECTED = {CORE: CORE_SHA, **{name: h for name, h in SOURCES.values() if name not in INNER.values()}}
SCOPE = "https://www.googleapis.com/auth/drive.readonly"

def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def validate_map(mapping, expected=EXPECTED):
    require(isinstance(mapping, dict) and set(mapping) == set(expected), "Drive map missing or unexpected names")
    require(all(isinstance(v, str) and re.fullmatch(r"[A-Za-z0-9_-]{10,200}", v) for v in mapping.values()), "Invalid Drive file ID")
    require(len(set(mapping.values())) == len(mapping), "Duplicate Drive file ID")

def fetch_verified(directory, mapping, transport, expected=EXPECTED):
    validate_map(mapping, expected)
    require(not directory.exists(), "Destination already exists")
    directory.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory.parent) as tmp:
        stage = Path(tmp) / "download"
        stage.mkdir()
        for name, expected_sha in expected.items():
            require(Path(name).name == name, "Unsafe filename")
            p = stage / name
            transport(mapping[name], p)
            require(file_hash(p) == expected_sha, "Archive hash mismatch: " + name)
            with zipfile.ZipFile(p) as z:
                require(z.testzip() is None, "Archive CRC failure: " + name)
        stage.rename(directory)

def restore_local(directory):
    source = verify_source(directory, drive=True)
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(directory / CORE) as z:
        target = Path(tmp)
        for aid, name in INNER.items():
            p = target / (aid + ".zip")
            with z.open(name) as src, p.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            require(file_hash(p) == SPECS[aid][0], "Inner archive hash mismatch")
        core = verify_core(target)
    return {"source_recovery": source, "core_recovery": core, "drive_verified": True, "production_promoted": False}

def drive_transport():
    from google.oauth2.service_account import Credentials
    from google.auth.transport.requests import Request
    secret = os.environ.get("SKKU_DRIVE_READ_SERVICE_ACCOUNT_JSON")
    require(bool(secret), "BLOCKED_AUTH: missing read-only Drive credentials")
    credentials = Credentials.from_service_account_info(json.loads(secret), scopes=[SCOPE])
    credentials.refresh(Request())
    def download(file_id, path):
        req = urllib.request.Request(
            "https://www.googleapis.com/drive/v3/files/" + file_id + "?alt=media&supportsAllDrives=true",
            headers={"Authorization": "Bearer " + credentials.token},
        )
        with urllib.request.urlopen(req, timeout=90) as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    return download

def main():
    mapping = os.environ.get("SKKU_DRIVE_RECOVERY_FILE_MAP")
    require(bool(mapping), "BLOCKED_CONFIG: missing Drive file map")
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "backup"
        fetch_verified(target, json.loads(mapping), drive_transport())
        report = restore_local(target)
        report["transport"] = "authenticated_drive_api"
        print(json.dumps(report, indent=2))

if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        # Do not leak secret values, file IDs, or authenticated URLs in CI logs.
        print("RECOVERY_FAILED: " + type(exc).__name__, file=__import__("sys").stderr)
        raise SystemExit(1) from None

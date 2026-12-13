"""Security: users & roles, password hashing, lockout, audit log, encrypted project files, upload checks.

Users live in Streamlit secrets (never in the code or the repository). Create them with make_user.py.

secrets.toml layout
-------------------
[security]
project_key = "<Fernet key from make_user.py>"   # encrypts saved/exported project settings & methods
session_timeout_min = 30
max_attempts = 5
lockout_min = 15
confidential_mode = false                        # true = no outside database lookups for anyone

[users.alice]
name = "Dr Alice"
role = "admin"                                   # admin | member | viewer
password_hash = "pbkdf2_sha256$600000$<salt>$<hash>"
"""
from __future__ import annotations

import base64
import datetime as _dt
import hashlib
import hmac
import io
import json
import os
import secrets as _secrets
import threading
import time
import zipfile
from pathlib import Path

SEC_DIR = Path("security")
_LOCK = threading.Lock()
PBKDF2_ITER = 600_000

ROLES = {
    # permission                 admin  member viewer
    "run_analyses":             (True,  True,  False),
    "external_queries":         (True,  True,  False),
    "download_data":            (True,  True,  False),
    "save_projects":            (True,  True,  False),
    "view_methods":             (True,  False, False),   # METHODS.md, parameters, access log
    "download_methods":         (True,  False, False),
    "change_settings":          (True,  False, False),   # cache, rate limits, workers
    "view_all_projects":        (True,  False, False),
    "view_audit":               (True,  False, False),
    "error_details":            (True,  False, False),
}
_ROLE_INDEX = {"admin": 0, "member": 1, "viewer": 2}


def can(role: str, permission: str) -> bool:
    row = ROLES.get(permission)
    return bool(row and row[_ROLE_INDEX.get(role, 2)])


# ---------------------------------------------------------------------------
# Passwords
# ---------------------------------------------------------------------------
def hash_password(password: str, iterations: int = PBKDF2_ITER) -> str:
    salt = _secrets.token_bytes(16)
    dk = hashlib.pbkdf2_hmac("sha256", password.encode(), salt, iterations)
    return f"pbkdf2_sha256${iterations}${base64.b64encode(salt).decode()}${base64.b64encode(dk).decode()}"


def verify_password(password: str, stored: str) -> bool:
    try:
        algo, it, salt, dk = stored.split("$")
        if algo != "pbkdf2_sha256":
            return False
        test = hashlib.pbkdf2_hmac("sha256", password.encode(), base64.b64decode(salt), int(it))
        return hmac.compare_digest(test, base64.b64decode(dk))
    except Exception:  # noqa: BLE001
        return False


def password_problems(pw: str) -> list[str]:
    p = []
    if len(pw) < 10:
        p.append("at least 10 characters")
    if not any(c.isupper() for c in pw) or not any(c.islower() for c in pw):
        p.append("upper- and lower-case letters")
    if not any(c.isdigit() for c in pw):
        p.append("a number")
    if not any(not c.isalnum() for c in pw):
        p.append("a symbol")
    return p


# ---------------------------------------------------------------------------
# Lockout (server-side, survives page reloads)
# ---------------------------------------------------------------------------
def _lock_file() -> Path:
    SEC_DIR.mkdir(exist_ok=True)
    return SEC_DIR / "lockout.json"


def _read_locks() -> dict:
    f = _lock_file()
    try:
        return json.loads(f.read_text()) if f.exists() else {}
    except Exception:  # noqa: BLE001
        return {}


def locked_for(username: str) -> int:
    """Seconds remaining in a lockout (0 = not locked)."""
    rec = _read_locks().get(username.lower(), {})
    return max(0, int(rec.get("until", 0) - time.time()))


def register_attempt(username: str, ok: bool, max_attempts: int = 5, lockout_min: int = 15):
    with _LOCK:
        locks = _read_locks()
        key = username.lower()
        if ok:
            locks.pop(key, None)
        else:
            rec = locks.get(key, {"fails": 0, "until": 0})
            rec["fails"] = rec.get("fails", 0) + 1
            if rec["fails"] >= max_attempts:
                rec["until"] = time.time() + lockout_min * 60
                rec["fails"] = 0
            locks[key] = rec
        _lock_file().write_text(json.dumps(locks))


# ---------------------------------------------------------------------------
# Audit log (append-only JSON lines)
# ---------------------------------------------------------------------------
def audit(user: str, action: str, detail: str = ""):
    SEC_DIR.mkdir(exist_ok=True)
    line = json.dumps({"time_utc": _dt.datetime.utcnow().isoformat(timespec="seconds"), "user": user,
                       "action": action, "detail": str(detail)[:500]})
    with _LOCK, open(SEC_DIR / "audit.log", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def read_audit(limit: int = 5000) -> list[dict]:
    f = SEC_DIR / "audit.log"
    if not f.exists():
        return []
    lines = f.read_text(encoding="utf-8").splitlines()[-limit:]
    out = []
    for l in lines:
        try:
            out.append(json.loads(l))
        except json.JSONDecodeError:
            pass
    return out


# ---------------------------------------------------------------------------
# Encryption of methodology-bearing files (project settings, METHODS.md, access log)
# ---------------------------------------------------------------------------
def new_key() -> str:
    from cryptography.fernet import Fernet
    return Fernet.generate_key().decode()


def _fernet(key: str | None):
    if not key:
        return None
    from cryptography.fernet import Fernet
    return Fernet(key.encode() if isinstance(key, str) else key)


def encrypt(data: bytes, key: str | None) -> bytes:
    f = _fernet(key)
    return f.encrypt(data) if f else data


def decrypt(data: bytes, key: str | None) -> bytes:
    f = _fernet(key)
    if not f:
        return data
    from cryptography.fernet import InvalidToken
    try:
        return f.decrypt(data)
    except InvalidToken as e:
        raise ValueError("This project file was encrypted with a different key or has been altered.") from e


# ---------------------------------------------------------------------------
# Upload safety
# ---------------------------------------------------------------------------
MAX_UPLOAD_MB = 200
MAX_ZIP_UNCOMPRESSED_MB = 500
MAX_ZIP_FILES = 200


def check_upload(file, allowed: tuple[str, ...], max_mb: int = MAX_UPLOAD_MB):
    if file is None:
        return
    name = file.name.lower()
    if not name.endswith(allowed):
        raise ValueError(f"File type not allowed: {file.name}")
    if file.size > max_mb * 1024 * 1024:
        raise ValueError(f"File larger than {max_mb} MB")


def safe_zip(data: bytes, allowed_names: set[str]) -> zipfile.ZipFile:
    """Reject zip bombs, path tricks and unexpected files."""
    z = zipfile.ZipFile(io.BytesIO(data))
    infos = z.infolist()
    if len(infos) > MAX_ZIP_FILES:
        raise ValueError("ZIP has too many files")
    if sum(i.file_size for i in infos) > MAX_ZIP_UNCOMPRESSED_MB * 1024 * 1024:
        raise ValueError("ZIP is too large when unpacked")
    for i in infos:
        n = i.filename
        if n.startswith("/") or ".." in n or "\\" in n:
            raise ValueError(f"Unsafe path in ZIP: {n}")
        if n not in allowed_names:
            raise ValueError(f"Unexpected file in ZIP: {n}")
    return z


def env_open_mode() -> bool:
    """Only for a single-user local PC: PHYTOPROFILER_OPEN=1 disables login."""
    return os.environ.get("PHYTOPROFILER_OPEN") == "1"

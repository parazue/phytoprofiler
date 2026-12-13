"""Create users and the encryption key for PhytoProfiler.

    python make_user.py            # interactive: add a user (first run also creates the [security] block)

Paste the printed text into:
  * Streamlit Cloud → your app → Settings → Secrets, or
  * .streamlit/secrets.toml on your own PC/server (this script can write it for you).
Passwords are stored only as salted PBKDF2-SHA256 hashes (600,000 iterations).
"""
from __future__ import annotations

import getpass
import re
from pathlib import Path

from core import security

SECRETS = Path(".streamlit/secrets.toml")


def main():
    print("PhytoProfiler - add a user\n")
    existing = SECRETS.read_text(encoding="utf-8") if SECRETS.exists() else ""
    while True:
        user = input("Username (letters, numbers, _ or -): ").strip().lower()
        if re.fullmatch(r"[a-z0-9_-]{3,32}", user):
            break
        print("  3-32 characters: a-z, 0-9, _ or -")
    if f"[users.{user}]" in existing:
        print(f"  User '{user}' already exists in {SECRETS}; edit or remove that block first.")
        return
    name = input("Full name: ").strip() or user
    role = ""
    while role not in ("admin", "member", "viewer"):
        role = input("Role [admin / member / viewer]: ").strip().lower()
    while True:
        pw = getpass.getpass("Password: ")
        probs = security.password_problems(pw)
        if probs:
            print("  Password needs " + ", ".join(probs))
            continue
        if getpass.getpass("Repeat password: ") != pw:
            print("  Passwords do not match")
            continue
        break
    block = ""
    if "[security]" not in existing:
        block += ("[security]\n"
                  f'project_key = "{security.new_key()}"\n'
                  "session_timeout_min = 30\nmax_attempts = 5\nlockout_min = 15\nconfidential_mode = false\n\n")
    block += (f"[users.{user}]\n"
              f'name = "{name}"\n'
              f'role = "{role}"\n'
              f'password_hash = "{security.hash_password(pw)}"\n')
    print("\n----- copy below into your Secrets -----\n")
    print(block)
    print("----------------------------------------")
    if "[security]" not in existing:
        print("KEEP the project_key safe and never change it: project ZIPs encrypted with it cannot be opened "
              "without it.")
    if input(f"\nAlso append this to {SECRETS}? [y/N]: ").strip().lower() == "y":
        SECRETS.parent.mkdir(exist_ok=True)
        with open(SECRETS, "a", encoding="utf-8") as f:
            f.write(("\n" if existing and not existing.endswith("\n") else "") + block + "\n")
        print(f"Written to {SECRETS} (this file is in .gitignore - do not upload it to GitHub).")


if __name__ == "__main__":
    main()

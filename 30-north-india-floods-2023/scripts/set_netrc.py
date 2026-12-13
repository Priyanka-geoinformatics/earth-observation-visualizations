#!/usr/bin/env python3
"""Securely update the Earthdata (urs.earthdata.nasa.gov) password in ~/.netrc.

Prompts for the password with a hidden input (getpass) -- it is never echoed,
never stored in shell history, and never seen by Claude. Only the password field
of the urs.earthdata.nasa.gov machine block is replaced.
"""
import getpass, os, re, sys

nr = os.path.expanduser("~/.netrc")
if not os.path.exists(nr):
    sys.exit(f"ERROR: {nr} does not exist")

s = open(nr).read()
if "urs.earthdata.nasa.gov" not in s:
    sys.exit("ERROR: no urs.earthdata.nasa.gov block in ~/.netrc")

pw = getpass.getpass("New Earthdata password (typing is hidden): ")
if not pw:
    sys.exit("ERROR: empty password, nothing changed")
if " " in pw or "#" in pw:
    sys.exit("ERROR: password has a space or '#' -- .netrc cannot parse that; "
             "reset it to one without those characters and re-run")

pat = re.compile(r'(machine\s+urs\.earthdata\.nasa\.gov\s+login\s+\S+\s+password\s+)\S+')
s2, n = pat.subn(lambda m: m.group(1) + pw, s, count=1)
if n != 1:
    sys.exit("ERROR: could not locate the password field to replace")

open(nr, "w").write(s2)
os.chmod(nr, 0o600)
print(f"WROTE ~/.netrc  |  changed: {s2 != s}  |  new size: {len(s2.encode())} bytes")

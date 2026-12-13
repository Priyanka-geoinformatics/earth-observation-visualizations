#!/usr/bin/env python3
"""Update the Earthdata password in ~/.netrc via a native macOS password dialog.

Pops a hidden-answer dialog (osascript), so you type into a real popup box, not a
terminal prompt. The password is never echoed, never stored in history, never seen
by Claude. Only the urs.earthdata.nasa.gov password field is replaced.
"""
import os, re, subprocess, sys

nr = os.path.expanduser("~/.netrc")
if not os.path.exists(nr):
    sys.exit(f"ERROR: {nr} does not exist")
s = open(nr).read()
if "urs.earthdata.nasa.gov" not in s:
    sys.exit("ERROR: no urs.earthdata.nasa.gov block in ~/.netrc")

script = ('set r to display dialog "Enter your Earthdata (urs.earthdata.nasa.gov) '
          'password" default answer "" with hidden answer with title "Earthdata password"\n'
          'return text returned of r')
try:
    out = subprocess.run(["osascript", "-e", script], capture_output=True, text=True)
except Exception as e:
    sys.exit(f"ERROR: could not show dialog: {e}")
if out.returncode != 0:
    sys.exit("ERROR: dialog cancelled, nothing changed")
pw = out.stdout.rstrip("\n")
if not pw:
    sys.exit("ERROR: empty password, nothing changed")
if " " in pw or "#" in pw:
    sys.exit("ERROR: password has a space or '#' -- .netrc cannot parse that; "
             "reset it without those characters and re-run")

pat = re.compile(r'(machine\s+urs\.earthdata\.nasa\.gov\s+login\s+\S+\s+password\s+)\S+')
s2, n = pat.subn(lambda m: m.group(1) + pw, s, count=1)
if n != 1:
    sys.exit("ERROR: could not locate the password field to replace")
open(nr, "w").write(s2)
os.chmod(nr, 0o600)
print(f"WROTE ~/.netrc  |  changed: {s2 != s}  |  new size: {len(s2.encode())} bytes")

#!/bin/bash
# A credential bridge for LS6. You type; Claude never sees the values.
#
# HOW THE SECRET AVOIDS CLAUDE. ssh reads a password and an MFA token from the
# CONTROLLING TERMINAL (/dev/tty), not from stdin, and it disables echo while
# doing so. This script connects ssh straight to /dev/tty and prints nothing but
# status lines. So your keystrokes travel terminal -> ssh and never enter this
# script's stdout, which is the only channel Claude reads.
#
# What this script deliberately does NOT do, so there is nothing to audit:
#   * no `set -x`, no logging, no `tee`, no temp files
#   * never assigns your password or token to a variable
#   * never uses SSH_ASKPASS or sshpass, which would route the secret through a
#     file, an environment variable or a process argument -- all readable
#   * does not read, print or copy any private key
#
# WHAT IT ACHIEVES, in one authentication:
#   1. opens the ControlMaster socket, so every later connection is free for
#      ControlPersist's duration (24h, in ~/.ssh/config)
#   2. installs your public key in ls6's authorized_keys, so after this you
#      should not need the password or token again at all
#
# Run it as:   bash scripts/ls6_login.sh
# or in a Claude Code session:   ! bash scripts/ls6_login.sh
set -uo pipefail

HOSTALIAS="${1:-ls6}"
PUB="$HOME/.ssh/id_ed25519.pub"

say() { printf '%s\n' "$*"; }

say "=== LS6 login bridge ==="

# ---------------------------------------------------------------------------
# 0. We need a real terminal. Without one, ssh cannot prompt and would either
#    hang forever or fall back to a method that is not interactive.
# ---------------------------------------------------------------------------
if ! { [ -c /dev/tty ] && : < /dev/tty; } 2>/dev/null; then
    say "!! No controlling terminal is available here, so ssh cannot prompt you."
    say "!! This happens when the command runs in a non-interactive context."
    say "!!"
    say "!! Run it from a real shell on this Mac instead:"
    say "!!     bash $PWD/scripts/ls6_login.sh"
    say "!! If you are reaching this Mac over ssh, make sure you have a tty"
    say "!! (plain 'ssh user@mac' does; 'ssh user@mac <cmd>' does not)."
    exit 2
fi
say "  controlling terminal: OK"

# ---------------------------------------------------------------------------
# 1. Already connected? Then there is nothing to type.
# ---------------------------------------------------------------------------
if ssh -O check "$HOSTALIAS" 2>/dev/null; then
    say "  a master connection is ALREADY open -- no password needed."
else
    say "  no master connection; opening one now."
    say ""
    say "  ssh will prompt you twice, on this terminal:"
    say "    1) TACC password   (not echoed)"
    say "    2) TACC Token Code (6 digits)"
    say ""
    # -f backgrounds ssh AFTER authentication, so the master socket persists.
    # -N runs no remote command. Input and output are bound to the terminal so
    # the prompts reach you and your typing does not reach this script's stdout.
    ssh -fN "$HOSTALIAS" < /dev/tty > /dev/tty 2>&1
    rc=$?
    if [ $rc -ne 0 ]; then
        say ""
        say "!! authentication failed (rc=$rc). Nothing was changed."
        say "!! If you mistyped, just run this script again. Note that TACC"
        say "!! locks an account after repeated failures, so do not loop on it."
        exit 1
    fi
    if ! ssh -O check "$HOSTALIAS" 2>/dev/null; then
        say "!! ssh reported success but no master socket exists."
        say "!! Check that ~/.ssh/config still has ControlMaster/ControlPath for"
        say "!! '$HOSTALIAS', and that ~/.ssh/cm exists."
        exit 1
    fi
    say ""
    say "  master connection OPEN."
fi

# ---------------------------------------------------------------------------
# 2. Make it permanent: install the public key. Uses the socket opened above,
#    so this step needs no further typing.
# ---------------------------------------------------------------------------
if [ ! -f "$PUB" ]; then
    say "  !! $PUB not found; skipping key install (the 24h socket still works)."
else
    say "  installing the public key for passwordless access..."
    # Appends only if absent. Reads the .pub file, which is public by design.
    if ssh "$HOSTALIAS" "umask 077; mkdir -p ~/.ssh; \
         touch ~/.ssh/authorized_keys; \
         grep -qxF \"\$(cat)\" ~/.ssh/authorized_keys \
           || echo \"\$(cat)\" >> ~/.ssh/authorized_keys; \
         chmod 700 ~/.ssh; chmod 600 ~/.ssh/authorized_keys; \
         echo INSTALLED" < "$PUB" 2>/dev/null | grep -q INSTALLED; then
        say "  key installed in ls6:~/.ssh/authorized_keys"
    else
        say "  !! key install did not confirm. The 24h socket still works, so"
        say "  !! work can continue; this just means MFA may be needed again"
        say "  !! after it expires. Some TACC systems manage authorized_keys."
    fi
fi

# ---------------------------------------------------------------------------
# 3. Report what Claude needs in order to resume, and nothing more.
# ---------------------------------------------------------------------------
say ""
say "=== status ==="
ssh "$HOSTALIAS" 'echo "  host      : $(hostname)"; \
                  echo "  repo      : $(ls -d $WORK/mhc1-boltz 2>/dev/null || echo MISSING)"; \
                  echo "  queue     :"; squeue -u "$USER" -o "    %.10i %.14j %.8T %.10M %R" 2>/dev/null | tail -8' \
    2>/dev/null || say "  !! could not run a remote command despite an open socket"
say ""
say "Done. Tell Claude the bridge is up."
